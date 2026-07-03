"""
h5ad_profiler.py
================
Reads a real .h5ad file (or runs on synthetic data for testing)
and produces a structured JSON profile ready to send to Claude API.

Usage
-----
  # Profile a real file:
  python h5ad_profiler.py path/to/your/file.h5ad

  # Run on built-in synthetic data (no file needed):
  python h5ad_profiler.py --demo

Install dependencies (run once):
  pip install anndata scanpy numpy pandas scipy

Author: your-name
"""

import argparse
import json
import math
import os
import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd

warnings.filterwarnings("ignore")


# ── Auto-load .env ─────────────────────────────────────────────────
def _load_env():
    for env_path in [Path(__file__).parent / ".env", Path.cwd() / ".env"]:
        if env_path.exists():
            with open(env_path) as f:
                for line in f:
                    line = line.strip()
                    if not line or line.startswith("#") or "=" not in line:
                        continue
                    k, _, v = line.partition("=")
                    k = k.strip()
                    v = v.strip().strip('"').strip("'")
                    if k and k not in os.environ:
                        os.environ[k] = v
            return
_load_env()


# ─────────────────────────────────────────────
# 1. HELPERS
# ─────────────────────────────────────────────

def safe_float(v):
    """Convert to float, return None for NaN/Inf so JSON stays clean."""
    try:
        f = float(v)
        return None if (math.isnan(f) or math.isinf(f)) else round(f, 4)
    except Exception:
        return None


def percentiles(arr, qs=(5, 25, 50, 75, 95)):
    """Return a dict of percentile labels → values."""
    arr = np.asarray(arr, dtype=float)
    arr = arr[~np.isnan(arr)]
    if len(arr) == 0:
        return {}
    return {f"p{q}": safe_float(np.percentile(arr, q)) for q in qs}


def profile_series(series: pd.Series) -> dict:
    """
    Profile a single pandas Series.
    Returns different summaries for numeric vs categorical columns.
    """
    s = series.dropna()
    n_missing = int(series.isna().sum())

    if len(s) == 0:
        return {"type": "empty", "n_missing": n_missing}

    if pd.api.types.is_numeric_dtype(s):
        return {
            "type": "numeric",
            "n_missing": n_missing,
            "mean": safe_float(s.mean()),
            "std": safe_float(s.std()),
            "min": safe_float(s.min()),
            "max": safe_float(s.max()),
            **percentiles(s),
        }
    else:
        vc = s.astype(str).value_counts()
        return {
            "type": "categorical",
            "n_missing": n_missing,
            "n_unique": int(s.nunique()),
            "top_values": {k: int(v) for k, v in vc.head(10).items()},
        }


# ─────────────────────────────────────────────
# 2. CORE PROFILER
# ─────────────────────────────────────────────

def profile_h5ad(adata) -> dict:
    """
    Given an AnnData object, return a structured profile dict.

    The profile is intentionally small — it summarises the dataset
    without sending raw expression values to Claude.
    Typical output: 3–8 KB of JSON regardless of file size.
    """
    import scipy.sparse as sp

    X = adata.X
    n_cells, n_genes = X.shape

    # ── Matrix statistics ──────────────────────────────────────────
    if sp.issparse(X):
        nnz = X.nnz
        counts_per_cell = np.asarray(X.sum(axis=1)).flatten()
        genes_per_cell  = np.diff(X.tocsr().indptr)          # fast nnz per row
        counts_per_gene = np.asarray(X.sum(axis=0)).flatten()
        cells_per_gene  = np.diff(X.tocsc().indptr)          # fast nnz per col
    else:
        # Dense matrix (less common, smaller files)
        nnz = int(np.count_nonzero(X))
        counts_per_cell = X.sum(axis=1)
        genes_per_cell  = (X > 0).sum(axis=1)
        counts_per_gene = X.sum(axis=0)
        cells_per_gene  = (X > 0).sum(axis=0)

    sparsity = 1.0 - nnz / (n_cells * n_genes)

    matrix_stats = {
        "sparsity": round(sparsity, 4),
        "nnz": nnz,
        "counts_per_cell": {
            "mean":   safe_float(counts_per_cell.mean()),
            "median": safe_float(np.median(counts_per_cell)),
            "std":    safe_float(counts_per_cell.std()),
            **percentiles(counts_per_cell),
        },
        "genes_per_cell": {
            "mean":   safe_float(genes_per_cell.mean()),
            "median": safe_float(np.median(genes_per_cell)),
            **percentiles(genes_per_cell),
        },
        "counts_per_gene": {
            "mean": safe_float(counts_per_gene.mean()),
            "max":  safe_float(counts_per_gene.max()),
            **percentiles(counts_per_gene),
        },
        "cells_expressing_gene": {
            "mean":   safe_float(cells_per_gene.mean()),
            "median": safe_float(np.median(cells_per_gene)),
        },
    }

    # ── Mitochondrial quality ──────────────────────────────────────
    mito_col = None
    for candidate in ["pct_counts_mt", "percent_mito", "pct_mito", "mito_frac"]:
        if candidate in adata.obs.columns:
            mito_col = adata.obs[candidate]
            break

    if mito_col is not None:
        mito_arr = mito_col.dropna().values.astype(float)
        mito_stats = {
            "available": True,
            "column_used": mito_col.name,
            "mean_pct": safe_float(mito_arr.mean()),
            "median_pct": safe_float(np.median(mito_arr)),
            "pct_cells_high_mito_gt20": safe_float((mito_arr > 20).mean() * 100),
            **percentiles(mito_arr),
        }
    else:
        # Try to detect mito genes from var index
        mito_genes = 0
        if hasattr(adata, "var"):
            idx = adata.var_names if hasattr(adata, "var_names") else adata.var.index
            mito_genes = int(sum(str(g).upper().startswith("MT-") for g in idx))
        mito_stats = {
            "available": False,
            "mito_genes_detected_in_var": mito_genes,
            "note": "Run sc.pp.calculate_qc_metrics(qc_vars=['mt']) to compute mito %",
        }

    # ── Cell metadata (obs) ────────────────────────────────────────
    obs_profiles = {}
    for col in adata.obs.columns:
        obs_profiles[col] = profile_series(adata.obs[col])

    # ── Gene metadata (var) ────────────────────────────────────────
    var_columns = list(adata.var.columns) if hasattr(adata.var, "columns") else []
    var_sample = {}
    if hasattr(adata, "var") and len(adata.var) > 0:
        sample_df = adata.var.head(5)
        var_sample = sample_df.to_dict(orient="index")
        # Convert any numpy types for JSON
        var_sample = json.loads(json.dumps(var_sample, default=str))

    # ── Pre-computed reductions ────────────────────────────────────
    obsm_keys = list(adata.obsm.keys()) if hasattr(adata, "obsm") else []
    reductions = {
        "umap": any("umap" in k.lower() for k in obsm_keys),
        "pca":  any("pca"  in k.lower() for k in obsm_keys),
        "tsne": any("tsne" in k.lower() for k in obsm_keys),
        "all_keys": obsm_keys,
    }

    # ── Layers ─────────────────────────────────────────────────────
    layers = list(adata.layers.keys()) if hasattr(adata, "layers") else []

    # ── Sample rows ────────────────────────────────────────────────
    sample_obs = []
    if len(adata.obs) > 0:
        sample_df = adata.obs.head(5).copy()
        # Ensure JSON-safe types
        for col in sample_df.columns:
            sample_df[col] = sample_df[col].astype(str)
        sample_obs = sample_df.to_dict(orient="records")

    # ── Gene name sample ───────────────────────────────────────────
    gene_names_sample = []
    if hasattr(adata, "var_names"):
        gene_names_sample = list(adata.var_names[:20])
    elif hasattr(adata, "var"):
        gene_names_sample = list(adata.var.index[:20])

    # ── Assemble profile ───────────────────────────────────────────
    profile = {
        "shape":           {"n_cells": n_cells, "n_genes": n_genes},
        "matrix":          matrix_stats,
        "mitochondrial":   mito_stats,
        "obs_columns":     obs_profiles,
        "var_columns":     var_columns,
        "var_sample":      var_sample,
        "gene_names_sample": [str(g) for g in gene_names_sample],
        "reductions":      reductions,
        "layers":          layers,
        "sample_obs":      sample_obs,
    }

    return profile


# ─────────────────────────────────────────────
# 3. CLAUDE PROMPT BUILDER
# ─────────────────────────────────────────────

SYSTEM_PROMPT = """You are an expert bioinformatician and data scientist specialising in
single-cell RNA sequencing (scRNA-seq) analysis. You help researchers understand
their h5ad datasets and decide what analyses to run next.

When given a dataset profile, you will:
1. Describe what the dataset likely contains in plain English
2. Assess data quality (cell counts, gene coverage, mitochondrial %, sparsity)
3. Identify what cell types or biological context might be present
4. Recommend the next 3–5 analysis steps, with reasoning
5. Flag any quality concerns the researcher should address first
6. Suggest appropriate Scanpy parameters for their dataset size

Be specific, be honest about uncertainty, and explain your reasoning.
Avoid jargon where possible. If something looks unusual, say so clearly."""


def build_claude_prompt(profile: dict, user_question: str = "") -> dict:
    """
    Build the messages list to send to the Claude API.
    Returns a dict with 'system' and 'messages' keys.

    Usage:
        payload = build_claude_prompt(profile, "What cell types might be in this data?")
        # Then POST to https://api.anthropic.com/v1/messages
    """
    profile_json = json.dumps(profile, indent=2)

    user_content = f"""Here is the profile of my h5ad dataset:

<dataset_profile>
{profile_json}
</dataset_profile>

{f'My specific question: {user_question}' if user_question else 'Please give me a full analysis of this dataset.'}"""

    return {
        "system": SYSTEM_PROMPT,
        "messages": [
            {"role": "user", "content": user_content}
        ],
    }


# ─────────────────────────────────────────────
# 4. CLAUDE API CALL
# ─────────────────────────────────────────────

def call_claude(profile: dict, user_question: str = "", api_key: str = "") -> str:
    """
    Send the profile to Claude and return the response text.
    Requires: pip install anthropic
    Or set ANTHROPIC_API_KEY environment variable.
    """
    try:
        import anthropic
    except ImportError:
        return "[anthropic package not installed — run: pip install anthropic]"

    import os
    key = api_key or os.environ.get("ANTHROPIC_API_KEY", "")
    if not key:
        return "[No API key found — set ANTHROPIC_API_KEY environment variable]"

    client = anthropic.Anthropic(api_key=key)
    payload = build_claude_prompt(profile, user_question)

    message = client.messages.create(
        model="claude-sonnet-4-20250514",
        max_tokens=2048,
        system=payload["system"],
        messages=payload["messages"],
    )
    return message.content[0].text


# ─────────────────────────────────────────────
# 5. SYNTHETIC DATA (for testing without a file)
# ─────────────────────────────────────────────

def make_demo_adata():
    """
    Create a realistic synthetic AnnData object.
    Mimics a human lung scRNA-seq dataset with 5 cell types.
    No real data needed — perfect for testing the profiler.
    """
    try:
        import anndata as ad
    except ImportError:
        raise ImportError("pip install anndata  (needed to run --demo)")

    import scipy.sparse as sp

    np.random.seed(42)
    n_cells, n_genes = 4000, 2000

    # Sparse expression matrix — 95% zeros, realistic for scRNA-seq
    density = 0.05
    size = int(n_cells * n_genes * density)
    data = np.random.poisson(2, size=size).astype(np.float32)
    row  = np.random.randint(0, n_cells, size=size)
    col  = np.random.randint(0, n_genes, size=size)
    X    = sp.csr_matrix((data, (row, col)), shape=(n_cells, n_genes))

    # Cell metadata
    cell_types = np.random.choice(
        ["T cell", "B cell", "Macrophage", "NK cell", "Dendritic cell"],
        n_cells, p=[0.35, 0.25, 0.20, 0.12, 0.08]
    )
    obs = pd.DataFrame({
        "cell_type":         cell_types,
        "donor":             np.random.choice(["donor_1", "donor_2", "donor_3"], n_cells),
        "tissue":            np.random.choice(["lung", "blood"], n_cells, p=[0.6, 0.4]),
        "pct_counts_mt":     np.random.beta(2, 10, n_cells) * 30,
        "n_genes_by_counts": X.getnnz(axis=1),
        "total_counts":      np.array(X.sum(axis=1)).flatten(),
        "leiden":            np.random.choice([str(i) for i in range(8)], n_cells),
    })

    # Gene metadata — first 10 are mitochondrial
    gene_names = [f"MT-GENE{i:02d}" if i < 10 else f"GENE_{i:04d}" for i in range(n_genes)]
    var = pd.DataFrame({"gene_ids": gene_names, "mt": [i < 10 for i in range(n_genes)]},
                       index=gene_names)

    adata = ad.AnnData(X=X, obs=obs, var=var)

    # Add fake UMAP and PCA coordinates
    adata.obsm["X_umap"] = np.random.randn(n_cells, 2)
    adata.obsm["X_pca"]  = np.random.randn(n_cells, 50)

    # Add layers
    adata.layers["raw_counts"]  = X.copy()
    adata.layers["log1p_norm"]  = X.copy()  # pretend it's normalised

    return adata


# ─────────────────────────────────────────────
# 6. MAIN — CLI ENTRY POINT
# ─────────────────────────────────────────────

def main():
    parser = argparse.ArgumentParser(
        description="Profile an h5ad file and optionally send to Claude."
    )
    parser.add_argument("file",        nargs="?",      help="Path to .h5ad file")
    parser.add_argument("--demo",      action="store_true", help="Run on synthetic demo data")
    parser.add_argument("--out",       default=None,   help="Save JSON profile to this path")
    parser.add_argument("--ask",       default="",     help="Question to ask Claude about the data")
    parser.add_argument("--api-key",   default="",     help="Anthropic API key (or set ANTHROPIC_API_KEY)")
    parser.add_argument("--call-claude", action="store_true", help="Send profile to Claude API")
    args = parser.parse_args()

    # ── Load data ──────────────────────────────────────────────────
    if args.demo:
        print("Running on synthetic demo data (4,000 cells × 2,000 genes)...")
        adata = make_demo_adata()
    elif args.file:
        path = Path(args.file)
        if not path.exists():
            print(f"Error: file not found: {path}", file=sys.stderr)
            sys.exit(1)
        print(f"Loading {path} ...")
        import anndata as ad
        adata = ad.read_h5ad(path)
        print(f"Loaded: {adata.n_obs} cells × {adata.n_vars} genes")
    else:
        parser.print_help()
        sys.exit(0)

    # ── Profile ────────────────────────────────────────────────────
    print("Profiling dataset...")
    profile = profile_h5ad(adata)

    # ── Output ─────────────────────────────────────────────────────
    json_str = json.dumps(profile, indent=2, default=str)
    print("\n── Dataset Profile ──────────────────────────────────────")
    print(json_str)
    print("─────────────────────────────────────────────────────────\n")

    if args.out:
        Path(args.out).write_text(json_str)
        print(f"Profile saved to: {args.out}")

    # ── Quick human-readable summary ───────────────────────────────
    s = profile["shape"]
    m = profile["matrix"]
    mito = profile["mitochondrial"]
    print(f"Summary")
    print(f"  Cells:       {s['n_cells']:,}")
    print(f"  Genes:       {s['n_genes']:,}")
    print(f"  Sparsity:    {m['sparsity']:.1%} zeros")
    print(f"  Median UMIs/cell: {m['counts_per_cell']['median']:,}")
    print(f"  Median genes/cell: {m['genes_per_cell']['median']:,}")
    if mito.get("available"):
        print(f"  Mean mito %: {mito['mean_pct']:.1f}%")
        print(f"  High-mito cells (>20%): {mito['pct_cells_high_mito_gt20']:.1f}%")
    print(f"  UMAP ready:  {profile['reductions']['umap']}")
    print(f"  Layers:      {profile['layers']}")

    obs_cats = {k: v for k, v in profile["obs_columns"].items() if v.get("type") == "categorical"}
    if obs_cats:
        print(f"  Categorical obs columns:")
        for col, info in obs_cats.items():
            top = list(info.get("top_values", {}).keys())[:3]
            print(f"    {col}: {info['n_unique']} unique — e.g. {top}")

    # ── Optionally call Claude ─────────────────────────────────────
    if args.call_claude:
        print("\nSending profile to Claude...")
        response = call_claude(profile, args.ask, args.api_key)
        print("\n── Claude's Analysis ─────────────────────────────────────")
        print(response)
        print("─────────────────────────────────────────────────────────")


if __name__ == "__main__":
    main()