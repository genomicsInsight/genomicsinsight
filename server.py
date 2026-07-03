"""
server.py
=========
GenomicsInsight FastAPI backend.

Wraps the entire pipeline as REST API endpoints so the browser
UI can drive everything without the user touching a terminal.

Endpoints
---------
  POST /api/upload          — upload .h5ad file, returns file_id
  POST /api/profile/{id}    — profile the uploaded file
  POST /api/qc/{id}         — run QC pipeline
  POST /api/cluster/{id}    — run clustering + UMAP + annotation
  GET  /api/status/{job_id} — check background job status
  GET  /api/results/{id}    — get all results for a file
  GET  /api/download/{id}/{file} — download output file
  GET  /api/health          — health check

Usage
-----
  pip install fastapi uvicorn python-multipart aiofiles

  # Start the server:
  python server.py

  # Then open: http://localhost:8000
  # API docs:  http://localhost:8000/docs

The server stores everything in ./genomicsinsight_data/ locally.
Nothing is sent to the cloud. Files are session-based.
"""

import asyncio
import json
import logging
import os
import shutil
import sys
import time
import threading
import traceback
import uuid
import webbrowser
from datetime import datetime
from pathlib import Path

# ── Configuration & middleware ────────────────────────────────────
from config import (
    ALLOWED_ORIGINS, APP_VERSION, BASE_DIR, DATA_DIR, DEMO_H5AD,
    ENABLE_LOCAL_PATH, IS_PRODUCTION, MAX_UPLOAD_BYTES, MAX_UPLOAD_MB,
    OFFLINE_MODE, FILE_RETENTION_HOURS,
)
from middleware import (
    RateLimitMiddleware, RequestLoggingMiddleware, SecurityHeadersMiddleware,
    require_admin,
)

logging.basicConfig(
    level=logging.INFO if IS_PRODUCTION else logging.DEBUG,
    format="%(asctime)s [%(levelname)s] %(name)s: %(message)s",
)
log = logging.getLogger("genomicsinsight")

# ── Auto-load .env ─────────────────────────────────────────────────
def _load_env():
    for p in [Path(__file__).parent / ".env", Path.cwd() / ".env"]:
        if p.exists():
            with open(p) as f:
                for line in f:
                    line = line.strip()
                    if not line or line.startswith("#") or "=" not in line:
                        continue
                    k, _, v = line.partition("=")
                    k = k.strip(); v = v.strip().strip('"').strip("'")
                    if k and k not in os.environ:
                        os.environ[k] = v
            return
_load_env()

from fastapi import FastAPI, UploadFile, File, HTTPException, BackgroundTasks, Request
from privacy import AuditLog, SessionCleaner, log_event, generate_privacy_report, purge_all_data
from fastapi.middleware.cors import CORSMiddleware
from fastapi.responses import FileResponse, JSONResponse
import uvicorn

# ── App setup ──────────────────────────────────────────────────────
app = FastAPI(
    title="GenomicsInsight API",
    description="scRNA-seq analysis pipeline — local, free, LLM-powered",
    version=APP_VERSION,
)

app.add_middleware(SecurityHeadersMiddleware)
app.add_middleware(RequestLoggingMiddleware)
app.add_middleware(RateLimitMiddleware)

app.add_middleware(
    CORSMiddleware,
    allow_origins=ALLOWED_ORIGINS if IS_PRODUCTION else ["*"],
    allow_methods=["*"],
    allow_headers=["*"],
)

# ── Storage ────────────────────────────────────────────────────────
DATA_DIR.mkdir(exist_ok=True)
JOBS_FILE = DATA_DIR / "_jobs.json"

# Start session cleaner background thread
_cleaner = SessionCleaner(DATA_DIR)
_cleaner.start()

def _deduplicate_uploads():
    """On startup, remove older duplicate uploads (same filename, keep newest)."""
    if not DATA_DIR.exists():
        return
    seen = {}
    entries = []
    for d in DATA_DIR.iterdir():
        if not d.is_dir():
            continue
        meta_path = d / "meta.json"
        if not meta_path.exists():
            continue
        try:
            meta = json.loads(meta_path.read_text())
            entries.append((meta.get("uploaded_at",""), d, meta.get("filename","")))
        except Exception:
            continue

    # Sort newest first
    entries.sort(key=lambda x: x[0], reverse=True)
    removed = 0
    for _, d, filename in entries:
        if filename in seen:
            import shutil
            shutil.rmtree(d)
            removed += 1
        else:
            seen[filename] = d

    if removed:
        log.info(f"Startup dedup: removed {removed} duplicate upload(s)")

_deduplicate_uploads()

# In-memory job tracker (persisted to disk for resilience across restarts)
# { job_id: { status, progress, message, result, error, started_at } }
JOBS: dict[str, dict] = {}


def _load_jobs():
    global JOBS
    if JOBS_FILE.exists():
        try:
            JOBS = json.loads(JOBS_FILE.read_text())
        except Exception as e:
            log.warning("Could not load jobs file: %s", e)


def _save_jobs():
    try:
        JOBS_FILE.write_text(json.dumps(JOBS, indent=2, default=str))
    except Exception as e:
        log.warning("Could not persist jobs: %s", e)


_load_jobs()


# ─────────────────────────────────────────────────────────────────────
# HELPERS
# ─────────────────────────────────────────────────────────────────────

def file_dir(file_id: str) -> Path:
    d = DATA_DIR / file_id
    d.mkdir(exist_ok=True)
    return d


def job_update(job_id: str, status: str, progress: int,
               message: str, result=None, error=None):
    JOBS[job_id] = {
        "job_id":     job_id,
        "status":     status,       # pending | running | done | error
        "progress":   progress,     # 0-100
        "message":    message,
        "result":     result,
        "error":      error,
        "updated_at": datetime.now().isoformat(),
    }
    _save_jobs()


def safe_json(path: Path):
    """Read JSON file safely, return None if missing."""
    if path.exists():
        try:
            return json.loads(path.read_text())
        except Exception:
            return None
    return None


# ─────────────────────────────────────────────────────────────────────
# BACKGROUND JOB RUNNERS
# ─────────────────────────────────────────────────────────────────────

def _run_profile(file_id: str, job_id: str):
    """Background: profile the uploaded h5ad file."""
    try:
        job_update(job_id, "running", 10, "Loading h5ad file...")
        fdir     = file_dir(file_id)
        h5ad_path = next(fdir.glob("*.h5ad"), None)
        if not h5ad_path:
            raise FileNotFoundError("No .h5ad file found for this upload")

        job_update(job_id, "running", 30, "Computing dataset profile...")
        from h5ad_profiler import profile_h5ad
        import anndata as ad
        adata = ad.read_h5ad(h5ad_path)

        job_update(job_id, "running", 70, "Building profile JSON...")
        profile = profile_h5ad(adata)

        out = fdir / "profile.json"
        out.write_text(json.dumps(profile, indent=2, default=str))

        job_update(job_id, "done", 100, "Profile complete", result={
            "profile_path": str(out),
            "n_cells": profile["shape"]["n_cells"],
            "n_genes": profile["shape"]["n_genes"],
            "sparsity": profile["matrix"]["sparsity"],
        })

    except Exception as e:
        job_update(job_id, "error", 0, str(e), error=traceback.format_exc())


def _run_qc(file_id: str, job_id: str, params: dict):
    """Background: run QC pipeline."""
    try:
        fdir      = file_dir(file_id)
        h5ad_path = next(fdir.glob("*.h5ad"), None)
        if not h5ad_path:
            raise FileNotFoundError("No .h5ad file found")

        job_update(job_id, "running", 10, "Loading dataset...")
        import anndata as ad
        adata = ad.read_h5ad(h5ad_path)

        job_update(job_id, "running", 30, "Running QC filters...")
        from qc_pipeline import run_qc, generate_qc_plots

        adata_f, qc_summary, before = run_qc(
            adata,
            min_genes = params.get("min_genes", 200),
            max_genes = params.get("max_genes", 2500),
            min_umi   = params.get("min_umi",   500),
            max_umi   = params.get("max_umi",   12000),
            max_mito  = params.get("max_mito",  20),
        )

        job_update(job_id, "running", 60, "Generating QC plots...")
        after = {
            "n_genes":   adata_f.obs["n_genes_by_counts"].values,
            "total_umi": adata_f.obs["total_counts"].values,
            "mito_pct":  adata_f.obs["pct_counts_mt"].values,
        }
        plot_path = generate_qc_plots(before, after, qc_summary["thresholds"], fdir)

        job_update(job_id, "running", 80, "Saving filtered dataset...")
        filtered_path = fdir / f"{h5ad_path.stem}_filtered.h5ad"
        adata_f.write_h5ad(filtered_path)

        (fdir / "qc_summary.json").write_text(json.dumps(qc_summary, indent=2))

        job_update(job_id, "done", 100, "QC complete", result={
            "n_cells_before": qc_summary["n_cells_before"],
            "n_cells_after":  qc_summary["n_cells_after"],
            "n_removed":      qc_summary["n_removed"],
            "pct_removed":    qc_summary["pct_removed"],
            "mean_mito_pct":  qc_summary["after_filter"]["mean_mito_pct"],
            "qc_plot":        "qc_plots.png",
            "filtered_h5ad":  filtered_path.name,
        })

    except Exception as e:
        job_update(job_id, "error", 0, str(e), error=traceback.format_exc())


def _run_cluster(file_id: str, job_id: str, params: dict):
    """Background: run full Phase 2 pipeline."""
    try:
        fdir = file_dir(file_id)

        # Find filtered h5ad
        filtered = next(fdir.glob("*_filtered.h5ad"), None)
        if not filtered:
            # Fall back to original
            filtered = next(fdir.glob("*.h5ad"), None)
        if not filtered:
            raise FileNotFoundError("No h5ad file found. Run QC first.")

        job_update(job_id, "running", 10, "Starting clustering pipeline...")
        import anndata as ad
        adata = ad.read_h5ad(filtered)

        job_update(job_id, "running", 20, "Normalizing + finding HVGs...")
        from clustering_pipeline import run_clustering
        adata, c_summary = run_clustering(
            adata,
            resolution   = params.get("resolution", None),
            n_top_genes  = params.get("n_top_genes", 2000),
            n_pcs        = params.get("n_pcs", 40),
            n_neighbors  = params.get("n_neighbors", 15),
        )

        job_update(job_id, "running", 45, "Generating UMAP plots...")
        from umap_generator import generate_umap_plots, extract_marker_genes
        plot_paths = generate_umap_plots(adata, fdir)

        job_update(job_id, "running", 60, "Extracting marker genes...")
        markers = extract_marker_genes(adata, n_genes=params.get("n_markers", 10))
        (fdir / "marker_genes.json").write_text(json.dumps(markers, indent=2))

        job_update(job_id, "running", 75, "Annotating cell types with LLM...")
        from cell_type_annotator import annotate_cell_types, apply_annotations_to_adata
        annotations = annotate_cell_types(
            markers,
            tissue   = params.get("tissue", "unknown"),
            organism = params.get("organism", "human"),
        )
        (fdir / "annotations.json").write_text(json.dumps(annotations, indent=2))

        job_update(job_id, "running", 85, "Applying annotations + final UMAP...")
        apply_annotations_to_adata(adata, annotations)

        clustered_path = fdir / f"{filtered.stem}_clustered.h5ad"
        adata.write_h5ad(clustered_path)

        # Re-generate UMAP with cell type labels
        plot_paths = generate_umap_plots(adata, fdir, cell_type_col="cell_type")

        (fdir / "clustering_summary.json").write_text(json.dumps(c_summary, indent=2))

        job_update(job_id, "running", 95, "Generating PDF report...")
        try:
            _generate_report(fdir, file_id, annotations, c_summary, plot_paths)
        except Exception as e:
            print(f"PDF generation warning: {e}")

        cell_types = {
            cl: info.get("cell_type", "?")
            for cl, info in annotations.get("annotations", {}).items()
        }

        job_update(job_id, "done", 100, "Analysis complete!", result={
            "n_clusters":    c_summary["n_clusters"],
            "resolution":    c_summary["resolution"],
            "cell_types":    cell_types,
            "umap_4panel":   "umap_4panel.png",
            "umap_clusters": "umap_clusters.png",
            "report":        "genomicsinsight_report.pdf",
            "summary":       annotations.get("summary", ""),
        })

    except Exception as e:
        job_update(job_id, "error", 0, str(e), error=traceback.format_exc())


def _generate_report(fdir, file_id, annotations, c_summary, plot_paths):
    """Generate PDF report from all available data."""
    from report_generator import build_report

    profile  = safe_json(fdir / "profile.json") or {
        "shape": {"n_cells": c_summary["n_cells"], "n_genes": c_summary["n_genes"]},
        "matrix": {}, "obs_columns": {}, "layers": [], "reductions": {},
        "gene_names_sample": [],
    }
    qc = safe_json(fdir / "qc_summary.json") or {
        "n_cells_before": c_summary["n_cells"], "n_cells_after": c_summary["n_cells"],
        "n_removed": 0, "pct_removed": 0.0, "n_mito_genes": 0,
        "thresholds": {}, "after_filter": {},
    }

    # Build analysis dict in report schema
    ann  = annotations.get("annotations", {})
    analysis = {
        "dataset_summary": annotations.get("summary", ""),
        "estimated_context": {
            "organism": annotations.get("_meta", {}).get("organism", "human"),
            "tissue_guess": annotations.get("_meta", {}).get("tissue", "unknown"),
            "disease_context": annotations.get("tissue_consistency", ""),
            "confidence": annotations.get("annotation_confidence", "high"),
        },
        "quality_assessment": {
            "overall": "good",
            "cell_count_verdict": f"{c_summary['n_cells']:,} cells, {c_summary['n_clusters']} clusters",
            "gene_coverage_verdict": f"{c_summary['n_hvg']:,} HVGs",
            "mito_verdict": "QC passed",
            "sparsity_verdict": f"Resolution {c_summary['resolution']}, variance {c_summary['variance_explained_pct']}%",
            "flags": [],
        },
        "cell_type_hints": [
            {"cluster_or_column": f"Cluster {cl}",
             "hint": f"{info.get('cell_type','?')} — {info.get('reasoning','')[:100]}",
             "confidence": info.get("confidence","?")}
            for cl, info in sorted(ann.items(),
                key=lambda x: int(x[0]) if x[0].isdigit() else 999)
        ],
        "recommended_steps": [],
        "parameter_suggestions": {
            "leiden_resolution": str(c_summary["resolution"]),
            "n_clusters": str(c_summary["n_clusters"]),
            "n_hvg": str(c_summary["n_hvg"]),
        },
        "questions_for_researcher": [],
        "_meta": {
            "model_used": annotations.get("_meta", {}).get("model_used", "gemini-2.5-flash"),
            "label": "Gemini 2.5 Flash",
        },
    }

    qc_plot  = fdir / "qc_plots.png"
    umap_plot = plot_paths.get("umap_4panel", plot_paths.get("umap_clusters"))
    plot      = qc_plot if qc_plot.exists() else umap_plot

    build_report(
        profile=profile, qc=qc, plot_path=plot,
        analysis=analysis,
        out_path=fdir / "genomicsinsight_report.pdf",
        filename=file_id,
    )


# ─────────────────────────────────────────────────────────────────────
# API ENDPOINTS
# ─────────────────────────────────────────────────────────────────────

@app.get("/api/health")
def health():
    """Health check — confirms server is running."""
    return {
        "status":  "ok",
        "version": APP_VERSION,
        "environment": "production" if IS_PRODUCTION else "development",
        "models": {
            "gemini":     bool(os.environ.get("GEMINI_API_KEY")),
            "groq":       bool(os.environ.get("GROQ_API_KEY")),
            "openrouter": bool(os.environ.get("OPENROUTER_API_KEY")),
            "offline_mode": OFFLINE_MODE,
        },
        "data_dir": str(DATA_DIR),
        "max_upload_mb": MAX_UPLOAD_MB,
        "demo_available": DEMO_H5AD.exists(),
        "timestamp": datetime.now().isoformat(),
    }


@app.get("/api/config")
def public_config():
    """Public configuration for the frontend (no secrets)."""
    return {
        "version": APP_VERSION,
        "max_upload_mb": MAX_UPLOAD_MB,
        "enable_local_path": ENABLE_LOCAL_PATH,
        "offline_mode": OFFLINE_MODE,
        "retention_hours": FILE_RETENTION_HOURS,
        "demo_available": DEMO_H5AD.exists(),
        "models_configured": {
            "gemini": bool(os.environ.get("GEMINI_API_KEY")),
            "groq": bool(os.environ.get("GROQ_API_KEY")),
            "openrouter": bool(os.environ.get("OPENROUTER_API_KEY")),
        },
    }


@app.post("/api/upload")
async def upload_file(file: UploadFile = File(...)):
    """
    Upload an .h5ad file. Returns a file_id to use in subsequent calls.
    The file is stored locally — nothing goes to the cloud.
    """
    if not file.filename or not file.filename.lower().endswith(".h5ad"):
        raise HTTPException(400, "Only .h5ad files are supported")

    file_id   = str(uuid.uuid4())[:8]
    fdir      = file_dir(file_id)
    dest      = fdir / file.filename

    # Stream to disk (handles large files without loading into RAM)
    file_size = 0
    with open(dest, "wb") as f:
        while chunk := await file.read(1024 * 1024):  # 1MB chunks
            file_size += len(chunk)
            if file_size > MAX_UPLOAD_BYTES:
                dest.unlink(missing_ok=True)
                shutil.rmtree(fdir, ignore_errors=True)
                raise HTTPException(
                    413,
                    f"File exceeds maximum upload size of {MAX_UPLOAD_MB} MB",
                )
            f.write(chunk)

    # Save metadata
    meta = {
        "file_id":   file_id,
        "filename":  file.filename,
        "size_bytes": file_size,
        "uploaded_at": datetime.now().isoformat(),
    }
    (fdir / "meta.json").write_text(json.dumps(meta, indent=2))

    log_event("file.upload", file_id=file_id,
              details={"filename": file.filename, "size_mb": round(file_size/1024/1024,2), "source": "upload"})
    return {
        "file_id":  file_id,
        "filename": file.filename,
        "size_mb":  round(file_size / 1024 / 1024, 2),
        "message":  "Upload complete. Run /api/profile/{file_id} next.",
    }


@app.post("/api/profile/{file_id}")
def run_profile(file_id: str, background_tasks: BackgroundTasks):
    """Profile the uploaded h5ad file. Returns job_id to poll for status."""
    fdir = file_dir(file_id)
    if not fdir.exists():
        raise HTTPException(404, f"File ID not found: {file_id}")

    job_id = f"{file_id}_profile"
    job_update(job_id, "pending", 0, "Queued")
    background_tasks.add_task(_run_profile, file_id, job_id)

    return {"job_id": job_id, "message": "Profile job started"}


@app.post("/api/qc/{file_id}")
def run_qc_endpoint(file_id: str, background_tasks: BackgroundTasks,
                    min_genes: int = 200, max_genes: int = 2500,
                    min_umi: int = 500, max_umi: int = 12000,
                    max_mito: float = 20.0):
    """Run QC pipeline with optional custom thresholds."""
    fdir = file_dir(file_id)
    if not fdir.exists():
        raise HTTPException(404, f"File ID not found: {file_id}")

    params = dict(min_genes=min_genes, max_genes=max_genes,
                  min_umi=min_umi, max_umi=max_umi, max_mito=max_mito)
    job_id = f"{file_id}_qc"
    job_update(job_id, "pending", 0, "Queued")
    background_tasks.add_task(_run_qc, file_id, job_id, params)

    return {"job_id": job_id, "params": params, "message": "QC job started"}


@app.post("/api/cluster/{file_id}")
def run_cluster_endpoint(file_id: str, background_tasks: BackgroundTasks,
                          tissue: str = "unknown", organism: str = "human",
                          resolution: float = None, n_top_genes: int = 2000,
                          n_markers: int = 10):
    """Run clustering + UMAP + LLM cell type annotation."""
    fdir = file_dir(file_id)
    if not fdir.exists():
        raise HTTPException(404, f"File ID not found: {file_id}")

    params = dict(tissue=tissue, organism=organism, n_top_genes=n_top_genes,
                  n_markers=n_markers)
    if resolution is not None:
        params["resolution"] = resolution

    job_id = f"{file_id}_cluster"
    job_update(job_id, "pending", 0, "Queued")
    background_tasks.add_task(_run_cluster, file_id, job_id, params)

    return {"job_id": job_id, "params": params, "message": "Clustering job started"}


@app.get("/api/status/{job_id}")
def get_status(job_id: str):
    """Poll job status. Frontend polls this every 2 seconds."""
    if job_id not in JOBS:
        raise HTTPException(404, f"Job not found: {job_id}")
    return JOBS[job_id]


@app.get("/api/results/{file_id}")
def get_results(file_id: str):
    """Get all available results for a file."""
    fdir = file_dir(file_id)
    if not fdir.exists():
        raise HTTPException(404, f"File ID not found: {file_id}")

    return {
        "file_id":    file_id,
        "meta":       safe_json(fdir / "meta.json"),
        "profile":    safe_json(fdir / "profile.json"),
        "qc_summary": safe_json(fdir / "qc_summary.json"),
        "clustering": safe_json(fdir / "clustering_summary.json"),
        "annotations":safe_json(fdir / "annotations.json"),
        "markers":    safe_json(fdir / "marker_genes.json"),
        "files": {
            "qc_plot":       (fdir / "qc_plots.png").exists(),
            "umap_4panel":   (fdir / "umap_4panel.png").exists(),
            "umap_clusters": (fdir / "umap_clusters.png").exists(),
            "report_pdf":    (fdir / "genomicsinsight_report.pdf").exists(),
        },
    }


@app.get("/api/download/{file_id}/{filename}")
def download_file(file_id: str, filename: str):
    """Download any output file by name."""
    # Security: only allow specific extensions, no path traversal
    allowed = {".png", ".pdf", ".json", ".h5ad", ".txt", ".csv"}
    path = file_dir(file_id) / filename
    if ".." in filename or not path.exists():
        raise HTTPException(404, "File not found")
    if path.suffix not in allowed:
        raise HTTPException(403, "File type not allowed")
    return FileResponse(path, filename=filename)


@app.get("/api/files")
def list_files():
    """List all uploaded files and their analysis status."""
    results = []
    for d in sorted(DATA_DIR.iterdir()):
        if d.is_dir():
            meta = safe_json(d / "meta.json")
            if meta:
                results.append({
                    "file_id":   meta["file_id"],
                    "filename":  meta["filename"],
                    "size_mb":   round(meta["size_bytes"] / 1024 / 1024, 2),
                    "uploaded_at": meta["uploaded_at"],
                    "has_profile":    (d / "profile.json").exists(),
                    "has_qc":         (d / "qc_summary.json").exists(),
                    "has_clustering": (d / "clustering_summary.json").exists(),
                    "has_report":     (d / "genomicsinsight_report.pdf").exists(),
                })
    return {"files": results, "count": len(results)}


@app.post("/api/demo")
def load_demo_dataset():
    """
    Register the bundled PBMC3k demo dataset for instant product evaluation.
    No upload required — symlinks the sample file into a new session.
    """
    if not DEMO_H5AD.exists():
        raise HTTPException(
            404,
            f"Demo dataset not found at {DEMO_H5AD}. "
            "Place pbmc3k_raw.h5ad in ./data/ or set GI_DEMO_H5AD.",
        )
    p = DEMO_H5AD.resolve()
    file_id = str(uuid.uuid4())[:8]
    fdir = file_dir(file_id)
    link = fdir / p.name
    link.symlink_to(p)
    file_size = p.stat().st_size
    meta = {
        "file_id": file_id,
        "filename": p.name,
        "size_bytes": file_size,
        "source": "demo",
        "path": str(p),
        "uploaded_at": datetime.now().isoformat(),
    }
    (fdir / "meta.json").write_text(json.dumps(meta, indent=2))
    log_event("file.upload", file_id=file_id,
              details={"filename": p.name, "size_mb": round(file_size/1024/1024, 2), "source": "demo"})
    return {
        "file_id": file_id,
        "filename": p.name,
        "size_mb": round(file_size / 1024 / 1024, 2),
        "message": "Demo dataset loaded. Click Run full analysis to explore.",
    }


@app.post("/api/open")
def open_local_path(path: str):
    """
    Register a local file by path — no upload needed.
    Perfect for large files (50GB-500GB) that live on the same machine.
    The server creates a symlink so analysis works identically to uploads.
    """
    if not ENABLE_LOCAL_PATH:
        raise HTTPException(403, "Local path registration is disabled on this server")
    import stat
    p = Path(path)
    if not p.exists():
        raise HTTPException(404, f"File not found: {path}")
    if not path.lower().endswith(".h5ad"):
        raise HTTPException(400, "Only .h5ad files are supported")

    file_id = str(uuid.uuid4())[:8]
    fdir    = file_dir(file_id)

    # Symlink — zero disk usage, server reads the original file
    link = fdir / p.name
    link.symlink_to(p.resolve())

    file_size = p.stat().st_size
    meta = {
        "file_id":    file_id,
        "filename":   p.name,
        "size_bytes": file_size,
        "source":     "local_path",
        "path":       str(p.resolve()),
        "uploaded_at": datetime.now().isoformat(),
    }
    (fdir / "meta.json").write_text(json.dumps(meta, indent=2))

    log_event("file.upload", file_id=file_id,
              details={"filename": p.name, "size_mb": round(file_size/1024/1024,2), "source": "local_path"})

    return {
        "file_id":  file_id,
        "filename": p.name,
        "size_gb":  round(file_size / 1e9, 2),
        "message":  "File registered via local path. Run /api/profile/{file_id} next.",
    }


@app.post("/api/chat/{file_id}")
async def chat_about_dataset(file_id: str, payload: dict):
    """
    Answer a question about the dataset using the LLM router.
    Accepts conversation history for multi-turn memory.
    Payload: { question: str, history: [{role, text}], filename: str }
    """
    fdir = file_dir(file_id)
    if not fdir.exists():
        raise HTTPException(404, f"File not found: {file_id}")

    question = (payload.get("question") or "").strip()
    history  = payload.get("history", [])
    if not question:
        raise HTTPException(400, "No question provided")

    profile     = safe_json(fdir / "profile.json")            or {}
    annotations = safe_json(fdir / "annotations.json")        or {}
    clustering  = safe_json(fdir / "clustering_summary.json") or {}
    qc          = safe_json(fdir / "qc_summary.json")         or {}

    shape   = profile.get("shape", {})
    ann     = annotations.get("annotations", {})
    summary = annotations.get("summary", "")

    cell_types_str = "\n".join([
        f"  Cluster {cl}: {info.get('cell_type','?')} "
        f"(markers: {', '.join(info.get('key_markers',[])[:3])})"
        for cl, info in ann.items()
    ]) if ann else "Not yet annotated"

    qc_str = (
        f"Passed — {qc.get('n_cells_after','?'):,} cells, "
        f"mean mito {qc.get('after_filter',{}).get('mean_mito_pct',0):.1f}%"
    ) if qc else "Not run"

    dataset_context = f"""You are a senior computational biologist and expert in single-cell RNA sequencing analysis. You are acting as a dedicated research assistant for this specific dataset.

=== DATASET PROFILE ===
Cells: {shape.get('n_cells','?'):,} | Genes: {shape.get('n_genes','?'):,}
Clusters: {clustering.get('n_clusters','?')} | Leiden resolution: {clustering.get('resolution','?')}
HVGs used: {clustering.get('n_hvg','?'):,} | Variance explained: {clustering.get('variance_explained_pct','?')}%
QC: {qc_str}

=== CELL TYPE COMPOSITION ===
{cell_types_str}

=== BIOLOGICAL CONTEXT ===
{summary}
Tissue consistency: {annotations.get('tissue_consistency', '')}
Annotation confidence: {annotations.get('annotation_confidence', '')}

=== HOW TO RESPOND ===
- You are a RESEARCH ASSISTANT, not a search engine. Give deep, specific answers.
- Always cite actual numbers from this dataset (cell counts, percentages, gene names).
- For biological questions: explain the underlying biology, not just the statistics.
- For methods questions: give complete, runnable code with parameter justification.
- For publication requests: write formal academic prose, past tense, ready to paste.
- For interpretation: go beyond describing results — explain what they mean biologically.
- Remember and build on all prior conversation context.
- If you mention a marker gene, explain why it is significant for that cell type.
- Minimum response depth: always more than 3 sentences unless explicitly asked for brief."""

    long_kw = ["methodology","methods","publication","paper","entire","complete",
                "full","detailed","section","write","paragraph","findings","results"]
    task = "deep_analysis" if any(k in question.lower() for k in long_kw) else "fast_chat"

    try:
        from llm_router import LLMRouter
        router = LLMRouter()

        # Include last 8 conversation turns for memory
        history_str = ""
        if history:
            history_str = "\nCONVERSATION HISTORY:\n"
            for msg in history[-8:]:
                role = "Researcher" if msg.get("role") == "u" else "Assistant"
                history_str += f"{role}: {msg.get('text','')[:500]}\n"

        user_msg = f"{history_str}\nResearcher: {question}"

        result = router.call(task=task, system=dataset_context, user=user_msg)

        log_event("analysis.chat", file_id=file_id,
                  details={"q": question[:80], "model": result["model_id"],
                           "history_len": len(history)})
        return {"answer": result["text"], "model_used": result["model_id"]}

    except Exception as e:
        log.error(f"Chat error: {e}")
        raise HTTPException(500, f"LLM error: {str(e)}")

@app.post("/api/interpret/{file_id}")
async def interpret_dataset(file_id: str):
    """
    Generate a biological narrative interpretation of the full analysis.
    Reads like a paragraph a research scientist would write — not bullet points.
    Returns: { narrative: str, key_findings: [str], next_steps: [str], model_used: str }
    """
    fdir = file_dir(file_id)
    if not fdir.exists():
        raise HTTPException(404, f"File not found: {file_id}")

    profile     = safe_json(fdir / "profile.json")            or {}
    annotations = safe_json(fdir / "annotations.json")        or {}
    clustering  = safe_json(fdir / "clustering_summary.json") or {}
    qc          = safe_json(fdir / "qc_summary.json")         or {}
    markers     = safe_json(fdir / "marker_genes.json")       or {}

    shape  = profile.get("shape", {})
    ann    = annotations.get("annotations", {})
    csizes = clustering.get("cluster_sizes", {})

    # Build rich context for interpretation
    total_cells = shape.get("n_cells", 0)
    cell_type_details = []
    for cl, info in sorted(ann.items(), key=lambda x: int(x[0]) if x[0].isdigit() else 99):
        n     = csizes.get(cl, csizes.get(str(cl), "?"))
        pct   = round(int(n) / total_cells * 100, 1) if isinstance(n, int) and total_cells else "?"
        genes = ", ".join(info.get("key_markers", [])[:4])
        cell_type_details.append(
            f"Cluster {cl}: {info.get('cell_type','?')} "
            f"(n={n}, {pct}% of cells, markers: {genes})"
        )

    system = """You are a senior computational biologist writing a Results section for a
scientific paper. Your writing is precise, scientific, and reads naturally.

Write in past tense. Use proper scientific terminology.
Do NOT use bullet points anywhere — write flowing prose paragraphs.
Reference specific numbers, percentages, and marker genes.
Interpret what the data means biologically, not just what the numbers are.

Respond ONLY with valid JSON (no markdown fences):
{
  "narrative": "3-4 paragraph biological interpretation written like a Results section",
  "key_findings": ["3-5 specific, numbered scientific findings from this data"],
  "biological_implications": "1 paragraph on what these findings suggest biologically",
  "next_steps": ["3-5 concrete recommended next analyses with scientific rationale"],
  "quality_assessment_narrative": "1 sentence on data quality"
}"""

    user = f"""Interpret this scRNA-seq dataset:

Organism: {annotations.get('_meta',{}).get('organism','human')}
Tissue: {annotations.get('_meta',{}).get('tissue','unknown')}
Total cells: {total_cells:,} | Genes: {shape.get('n_genes','?'):,}
Clusters: {clustering.get('n_clusters','?')} | Resolution: {clustering.get('resolution','?')}
QC: {qc.get('n_cells_before','?')} → {qc.get('n_cells_after','?')} cells ({qc.get('pct_removed',0):.1f}% removed)
Mean mito%: {qc.get('after_filter',{}).get('mean_mito_pct',0):.1f}%

Cell type composition:
{chr(10).join(cell_type_details)}

Biological summary from annotation: {annotations.get('summary','')}
Tissue consistency: {annotations.get('tissue_consistency','')}
Overall annotation confidence: {annotations.get('annotation_confidence','')}

Write a thorough biological interpretation of these findings."""

    try:
        import re as _re
        from llm_router import LLMRouter
        router = LLMRouter()
        result = router.call(task="deep_analysis", system=system, user=user)
        raw = result["text"].strip()
        raw = _re.sub(r"^```json\s*","",raw); raw = _re.sub(r"\s*```$","",raw)
        parsed = json.loads(raw)
        parsed["model_used"] = result["model_id"]
        # Cache it
        (fdir / "interpretation.json").write_text(json.dumps(parsed, indent=2))
        log_event("analysis.interpret", file_id=file_id,
                  details={"model": result["model_id"]})
        return parsed
    except Exception as e:
        log.error(f"Interpret error: {e}")
        raise HTTPException(500, f"Interpretation failed: {str(e)}")


@app.get("/api/interpret/{file_id}")
def get_interpretation(file_id: str):
    """Return cached interpretation if available."""
    fdir = file_dir(file_id)
    cached = safe_json(fdir / "interpretation.json")
    if cached:
        return cached
    raise HTTPException(404, "No interpretation yet — POST to generate one")


@app.post("/api/stats-advisor/{file_id}")
async def stats_advisor(file_id: str, payload: dict):
    """
    Statistical test recommender.
    Given a research question about the dataset, recommends the right
    statistical test with reasoning, assumptions, and Scanpy/R code.
    Payload: { question: str }
    """
    fdir = file_dir(file_id)
    if not fdir.exists():
        raise HTTPException(404, f"File not found: {file_id}")

    question    = (payload.get("question") or "").strip()
    profile     = safe_json(fdir / "profile.json")            or {}
    annotations = safe_json(fdir / "annotations.json")        or {}
    clustering  = safe_json(fdir / "clustering_summary.json") or {}
    qc          = safe_json(fdir / "qc_summary.json")         or {}

    if not question:
        question = "What statistical tests should I use to compare cell types?"

    shape = profile.get("shape", {})
    ann   = annotations.get("annotations", {})
    cell_types = [info.get("cell_type","?") for info in ann.values()]

    system = """You are a biostatistics expert specialising in single-cell RNA-seq.
A researcher is asking which statistical test to use for their specific dataset.

Give a thorough, educational answer. Explain:
1. Which test is most appropriate and exactly why
2. What assumptions it makes and whether this data meets them
3. What alternatives exist and when to use them instead
4. The actual code to run it in Scanpy or R

Respond ONLY with valid JSON (no markdown fences):
{
  "recommended_test": "name of the primary recommended test",
  "why": "detailed explanation of why this test suits this specific dataset",
  "assumptions": ["list of assumptions this test makes"],
  "meets_assumptions": "does this dataset meet them? explain specifically",
  "alternatives": [
    {"test": "name", "when_to_use": "when this is better", "tradeoff": "what you lose"}
  ],
  "scanpy_code": "complete runnable Scanpy/Python code",
  "r_equivalent": "equivalent R code if relevant",
  "interpretation_guide": "how to interpret the results"
}"""

    user = f"""Dataset context:
- {shape.get('n_cells','?'):,} cells | {shape.get('n_genes','?'):,} genes
- {clustering.get('n_clusters','?')} cell type clusters: {', '.join(cell_types[:6])}
- Tissue: {annotations.get('_meta',{}).get('tissue','unknown')}
- QC passed: {qc.get('n_cells_after','?')} cells retained

Research question: {question}

Recommend the most appropriate statistical test for this specific dataset and question."""

    try:
        import re as _re
        from llm_router import LLMRouter
        router = LLMRouter()
        result = router.call(task="reasoning", system=system, user=user)
        raw = result["text"].strip()
        raw = _re.sub(r"^```json\s*","",raw); raw = _re.sub(r"\s*```$","",raw)
        parsed = json.loads(raw)
        parsed["model_used"] = result["model_id"]
        log_event("analysis.stats_advisor", file_id=file_id,
                  details={"question": question[:80], "model": result["model_id"]})
        return parsed
    except Exception as e:
        log.error(f"Stats advisor error: {e}")
        raise HTTPException(500, f"Stats advisor failed: {str(e)}")


@app.get("/api/privacy")
def privacy_report():
    """Privacy status report — data stored, retention policy, audit log summary."""
    return generate_privacy_report()


@app.get("/api/privacy/audit")
def audit_log(limit: int = 50):
    """Read the audit log — every analysis action with timestamp."""
    return {"entries": AuditLog.read(limit=limit)}


@app.post("/api/privacy/purge")
def purge_data(request: Request):
    """Emergency purge — delete ALL stored data immediately."""
    require_admin(request)
    return purge_all_data()


@app.post("/api/privacy/cleanup")
def run_cleanup():
    """Manually trigger session cleanup (normally runs automatically)."""
    deleted = _cleaner.run_now()
    return {"deleted": deleted, "message": f"Removed {deleted} expired session(s)"}


@app.delete("/api/files/{file_id}")
def delete_file(file_id: str):
    """Delete all data for a file (privacy — user can wipe their data)."""
    fdir = file_dir(file_id)
    if not fdir.exists():
        raise HTTPException(404, "File not found")
    shutil.rmtree(fdir)
    log_event("file.delete", file_id=file_id)
    return {"message": f"All data for {file_id} deleted"}


# ─────────────────────────────────────────────────────────────────────
# SERVE STATIC UI (Phase 4 — Next.js build goes here)
# For now serves a minimal status page
# ─────────────────────────────────────────────────────────────────────

# Serve index.html if it exists next to server.py
INDEX_HTML = BASE_DIR / "index.html"
LANDING_HTML = BASE_DIR / "landing.html"


@app.get("/")
def index():
    if INDEX_HTML.exists():
        return FileResponse(INDEX_HTML)
    return JSONResponse({
        "name":    "GenomicsInsight API",
        "version": APP_VERSION,
        "docs":    "/docs",
        "ui":      "Place index.html next to server.py to enable the UI",
    })


@app.get("/welcome")
def landing_page():
    """Marketing / onboarding page for new customers."""
    if LANDING_HTML.exists():
        return FileResponse(LANDING_HTML)
    raise HTTPException(404, "landing.html not found")


# ─────────────────────────────────────────────────────────────────────
# MAIN — one command launches everything
# ─────────────────────────────────────────────────────────────────────

if __name__ == "__main__":
    import argparse
    from config import HOST, PORT
    parser = argparse.ArgumentParser(description="GenomicsInsight local server")
    parser.add_argument("--host",    default=HOST)
    parser.add_argument("--port",    type=int, default=PORT)
    parser.add_argument("--no-browser", action="store_true")
    args = parser.parse_args()

    print(f"""
╔══════════════════════════════════════════════════════╗
║           GenomicsInsight — Local Server                    ║
╠══════════════════════════════════════════════════════╣
║  API:   http://{args.host}:{args.port}                      ║
║  Docs:  http://{args.host}:{args.port}/docs                 ║
║  Data:  ./genomicsinsight_data/                             ║
╠══════════════════════════════════════════════════════╣
║  Models loaded:                                      ║
║  {'✓' if os.environ.get('GEMINI_API_KEY')     else '✗'}  Gemini 2.5 Flash                              ║
║  {'✓' if os.environ.get('GROQ_API_KEY')       else '✗'}  Groq Llama 3.3 70B                           ║
║  {'✓' if os.environ.get('OPENROUTER_API_KEY') else '✗'}  OpenRouter (DeepSeek R1 + Qwen3)             ║
╚══════════════════════════════════════════════════════╝
""")

    if not args.no_browser:
        # Open browser after 1.5s to let server start
        def open_browser():
            time.sleep(1.5)
            webbrowser.open(f"http://{args.host}:{args.port}/docs")
        threading.Thread(target=open_browser, daemon=True).start()

    uvicorn.run(app, host=args.host, port=args.port, log_level="info")