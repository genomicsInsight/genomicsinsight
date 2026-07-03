"""
qc_pipeline.py
==============
Runs the full QC pipeline on an h5ad file:
  1. Calculates mitochondrial gene percentage (the missing step Gemini flagged)
  2. Applies sensible default filters (or custom thresholds)
  3. Generates 6 QC plots saved as PNG
  4. Returns a QC summary dict for the PDF report

Usage
-----
  python qc_pipeline.py pbmc3k.h5ad
  python qc_pipeline.py pbmc3k.h5ad --min-genes 300 --max-mito 15 --out qc_results/

Install
-------
  pip install anndata scanpy matplotlib
"""

import argparse
import io
import json
import os
import warnings
from pathlib import Path

import matplotlib
matplotlib.use("Agg")          # non-interactive — works on all OS, no display needed
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
import numpy as np

warnings.filterwarnings("ignore")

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


# ── Colour palette (dark theme) ────────────────────────────────────
BG      = "#09090F"
BG2     = "#111118"
ACCENT  = "#6C63FF"
GREEN   = "#22C55E"
AMBER   = "#F59E0B"
RED     = "#EF4444"
BLUE    = "#3B82F6"
TEXT2   = "#8888A8"
SPINE   = "#222230"


# ─────────────────────────────────────────────────────────────────────
# 1. QC COMPUTATION
# ─────────────────────────────────────────────────────────────────────

def run_qc(adata, min_genes=200, max_genes=2500,
           min_umi=500, max_umi=12000, max_mito=20):
    """
    Compute QC metrics and apply filters.

    Parameters
    ----------
    adata      : AnnData object
    min_genes  : minimum genes per cell (removes empty droplets)
    max_genes  : maximum genes per cell (removes doublets)
    min_umi    : minimum total UMI per cell
    max_umi    : maximum total UMI per cell
    max_mito   : maximum mitochondrial percentage

    Returns
    -------
    (adata_filtered, qc_summary dict)
    """
    import scanpy as sc

    n_before = adata.n_obs
    print(f"\n── QC Pipeline ──────────────────────────────────────────")
    print(f"  Input:  {n_before:,} cells × {adata.n_vars:,} genes")

    # Step 1 — mark mitochondrial genes
    # Human: MT- prefix | Mouse: mt- prefix
    adata.var["mt"] = (
        adata.var_names.str.startswith("MT-") |
        adata.var_names.str.startswith("mt-")
    )
    n_mito = adata.var["mt"].sum()
    print(f"  Mito genes detected: {n_mito}")

    # Step 2 — calculate QC metrics (fills obs with n_genes_by_counts,
    #           total_counts, pct_counts_mt etc.)
    sc.pp.calculate_qc_metrics(
        adata, qc_vars=["mt"],
        percent_top=None, log1p=False, inplace=True
    )

    # Step 3 — snapshot before filtering for plots
    before = {
        "n_genes":    adata.obs["n_genes_by_counts"].values.copy(),
        "total_umi":  adata.obs["total_counts"].values.copy(),
        "mito_pct":   adata.obs["pct_counts_mt"].values.copy(),
    }

    # Step 4 — apply filters
    print(f"\n  Applying filters:")
    print(f"    min_genes={min_genes}, max_genes={max_genes}")
    print(f"    min_umi={min_umi}, max_umi={max_umi}")
    print(f"    max_mito={max_mito}%")

    sc.pp.filter_cells(adata, min_genes=min_genes)
    sc.pp.filter_cells(adata, max_genes=max_genes)
    sc.pp.filter_genes(adata, min_cells=3)

    adata = adata[adata.obs["total_counts"] >= min_umi].copy()
    adata = adata[adata.obs["total_counts"] <= max_umi].copy()
    adata = adata[adata.obs["pct_counts_mt"]  <= max_mito].copy()

    n_after   = adata.n_obs
    n_removed = n_before - n_after

    print(f"\n  After filtering:")
    print(f"    {n_after:,} cells remain ({n_removed:,} removed, {n_removed/n_before*100:.1f}%)")

    after = {
        "n_genes":   adata.obs["n_genes_by_counts"].values,
        "total_umi": adata.obs["total_counts"].values,
        "mito_pct":  adata.obs["pct_counts_mt"].values,
    }

    # Summary dict (goes into the PDF report and profile update)
    qc_summary = {
        "n_cells_before":  int(n_before),
        "n_cells_after":   int(n_after),
        "n_removed":       int(n_removed),
        "pct_removed":     round(n_removed / n_before * 100, 2),
        "n_mito_genes":    int(n_mito),
        "thresholds": {
            "min_genes": min_genes, "max_genes": max_genes,
            "min_umi":   min_umi,   "max_umi":   max_umi,
            "max_mito":  max_mito,
        },
        "after_filter": {
            "median_genes":     float(np.median(after["n_genes"])),
            "median_umi":       float(np.median(after["total_umi"])),
            "mean_mito_pct":    float(np.mean(after["mito_pct"])),
            "median_mito_pct":  float(np.median(after["mito_pct"])),
            "pct_high_mito":    float((after["mito_pct"] > 10).mean() * 100),
        },
    }

    print(f"\n  QC summary:")
    print(f"    Median genes/cell:  {qc_summary['after_filter']['median_genes']:.0f}")
    print(f"    Median UMI/cell:    {qc_summary['after_filter']['median_umi']:.0f}")
    print(f"    Mean mito %:        {qc_summary['after_filter']['mean_mito_pct']:.2f}%")
    print(f"─────────────────────────────────────────────────────────\n")

    return adata, qc_summary, before


# ─────────────────────────────────────────────────────────────────────
# 2. PLOT GENERATION
# ─────────────────────────────────────────────────────────────────────

def _style_ax(ax, xlabel="", ylabel="Cells"):
    """Apply dark theme to a single axes."""
    ax.set_facecolor(BG2)
    ax.set_xlabel(xlabel, color=TEXT2, fontsize=9)
    ax.set_ylabel(ylabel, color=TEXT2, fontsize=9)
    ax.tick_params(colors=TEXT2, labelsize=8)
    for spine in ax.spines.values():
        spine.set_edgecolor(SPINE)


def _hist(ax, data, color, xlabel, lo=None, hi=None, bins=50):
    """Dark-themed histogram with optional threshold lines."""
    _style_ax(ax, xlabel)
    ax.hist(data, bins=bins, color=color, alpha=0.85, edgecolor="none")
    if lo is not None:
        ax.axvline(lo, color=RED,   lw=1.5, ls="--", label=f"min={lo:,}")
    if hi is not None:
        ax.axvline(hi, color=AMBER, lw=1.5, ls="--", label=f"max={hi:,}")
    if lo or hi:
        ax.legend(fontsize=8, facecolor=BG2, labelcolor=TEXT2,
                  framealpha=0.8, edgecolor=SPINE)


def _violin(ax, data, color, ylabel):
    """Simple violin plot."""
    _style_ax(ax, ylabel=ylabel)
    parts = ax.violinplot(data, showmedians=True, showextrema=False)
    for pc in parts["bodies"]:
        pc.set_facecolor(color)
        pc.set_alpha(0.7)
    parts["cmedians"].set_color(GREEN)
    parts["cmedians"].set_linewidth(1.5)
    ax.set_xticks([])


def generate_qc_plots(before: dict, after: dict,
                      thresholds: dict, out_dir: Path) -> Path:
    """
    Generate a 2-row, 3-column QC figure.
    Row 1: distributions BEFORE filtering
    Row 2: distributions AFTER filtering + UMI vs genes scatter

    Returns path to saved PNG.
    """
    fig = plt.figure(figsize=(16, 10))
    fig.patch.set_facecolor(BG)
    fig.suptitle("GenomicsInsight — QC Report", color="#EDEDF5",
                 fontsize=15, fontweight="bold", y=0.98)

    gs = gridspec.GridSpec(2, 3, figure=fig, hspace=0.5, wspace=0.38)

    t = thresholds

    # ── Row 1: Before filtering ────────────────────────────────────
    ax_g1  = fig.add_subplot(gs[0, 0])
    ax_u1  = fig.add_subplot(gs[0, 1])
    ax_m1  = fig.add_subplot(gs[0, 2])

    _hist(ax_g1, before["n_genes"],   ACCENT, "Genes/cell (before)",
          lo=t["min_genes"], hi=t["max_genes"])
    _hist(ax_u1, before["total_umi"], GREEN,  "UMI/cell (before)",
          lo=t["min_umi"],   hi=t["max_umi"])
    _hist(ax_m1, before["mito_pct"],  RED,    "Mito % (before)",
          hi=t["max_mito"])

    for ax, label in [(ax_g1,"BEFORE"), (ax_u1,"BEFORE"), (ax_m1,"BEFORE")]:
        ax.set_title(label, color=TEXT2, fontsize=8, pad=4)

    # ── Row 2: After filtering + scatter ──────────────────────────
    ax_g2  = fig.add_subplot(gs[1, 0])
    ax_u2  = fig.add_subplot(gs[1, 1])
    ax_sc  = fig.add_subplot(gs[1, 2])

    _hist(ax_g2, after["n_genes"],   ACCENT, "Genes/cell (after)")
    _hist(ax_u2, after["total_umi"], GREEN,  "UMI/cell (after)")

    ax_g2.set_title("AFTER", color=GREEN, fontsize=8, pad=4)
    ax_u2.set_title("AFTER", color=GREEN, fontsize=8, pad=4)

    # UMI vs genes scatter coloured by mito %
    _style_ax(ax_sc, "Total UMI", "Genes detected")
    ax_sc.set_title("UMI vs Genes (after, colour=mito%)",
                    color=TEXT2, fontsize=8, pad=4)
    sample = min(len(after["total_umi"]), 2000)
    idx = np.random.choice(len(after["total_umi"]), sample, replace=False)
    sc = ax_sc.scatter(
        after["total_umi"][idx], after["n_genes"][idx],
        c=after["mito_pct"][idx],
        cmap="RdYlGn_r", s=5, alpha=0.55, vmin=0, vmax=20
    )
    cb = plt.colorbar(sc, ax=ax_sc)
    cb.set_label("Mito %", color=TEXT2, fontsize=8)
    cb.ax.tick_params(colors=TEXT2, labelsize=7)

    # Stats text box
    stats_text = (
        f"Before: {len(before['n_genes']):,} cells\n"
        f"After:  {len(after['n_genes']):,} cells\n"
        f"Removed: {len(before['n_genes'])-len(after['n_genes']):,}"
    )
    fig.text(0.5, 0.01, stats_text, ha="center", va="bottom",
             color=TEXT2, fontsize=8,
             bbox=dict(facecolor=BG2, edgecolor=SPINE, boxstyle="round,pad=0.4"))

    out_path = out_dir / "qc_plots.png"
    plt.savefig(out_path, dpi=150, bbox_inches="tight", facecolor=BG)
    plt.close()
    print(f"  QC plots saved: {out_path}")
    return out_path


# ─────────────────────────────────────────────────────────────────────
# 3. NEXT-STEPS CODE GENERATOR
#    Uses the LLM router to generate a tailored Scanpy pipeline
# ─────────────────────────────────────────────────────────────────────

def generate_scanpy_script(qc_summary: dict, profile: dict,
                            out_dir: Path) -> Path:
    """
    Ask the code_generation model to produce a complete Scanpy pipeline
    tailored to this specific dataset's QC results.
    """
    try:
        from llm_router import LLMRouter, _PROMPTS
        router = LLMRouter()

        prompt = f"""Generate a complete, runnable Scanpy Python script for this dataset:

Dataset after QC:
- {qc_summary['n_cells_after']:,} cells × {profile.get('shape',{}).get('n_genes','?'):,} genes
- Median genes/cell: {qc_summary['after_filter']['median_genes']:.0f}
- Median UMI/cell: {qc_summary['after_filter']['median_umi']:.0f}
- Mean mito %: {qc_summary['after_filter']['mean_mito_pct']:.1f}%
- QC already done, data is filtered and ready

Generate the FULL pipeline from normalization to UMAP and clustering.
Include: normalize → log1p → highly_variable_genes → scale → PCA → neighbors → UMAP → leiden
Use appropriate parameters for this dataset size.
Add brief comments on each step. Make it copy-paste runnable."""

        result = router.call(
            task="code_generation",
            system=_PROMPTS["code_generation"],
            user=prompt,
        )
        code = result["text"]
        model_used = result["model_id"]

    except Exception as e:
        print(f"  LLM code gen skipped ({e}) — using default template")
        n_cells = qc_summary["n_cells_after"]
        res = 0.3 if n_cells < 2000 else 0.5 if n_cells < 10000 else 0.8
        code = f"""import scanpy as sc

# Load your QC-filtered h5ad
adata = sc.read_h5ad("filtered.h5ad")

# Normalise and log-transform
sc.pp.normalize_total(adata, target_sum=1e4)
sc.pp.log1p(adata)

# Identify highly variable genes
sc.pp.highly_variable_genes(adata, n_top_genes=2000, subset=True)

# Scale
sc.pp.scale(adata, max_value=10)

# PCA
sc.tl.pca(adata, svd_solver="arpack")

# Nearest neighbours
sc.pp.neighbors(adata, n_neighbors=10, n_pcs=40)

# UMAP
sc.tl.umap(adata)

# Clustering — resolution {res} suggested for {n_cells:,} cells
sc.tl.leiden(adata, resolution={res})

# Plot
sc.pl.umap(adata, color=["leiden"], save="_clusters.pdf")
"""
        model_used = "template"

    out_path = out_dir / "next_steps_pipeline.py"
    out_path.write_text(code)
    print(f"  Scanpy pipeline saved: {out_path} (via {model_used})")
    return out_path


# ─────────────────────────────────────────────────────────────────────
# 4. MAIN
# ─────────────────────────────────────────────────────────────────────

def main():
    parser = argparse.ArgumentParser(
        description="GenomicsInsight QC pipeline — compute mito %, filter cells, generate plots"
    )
    parser.add_argument("file",          help="Path to .h5ad file")
    parser.add_argument("--min-genes",   type=int,   default=200,   help="Min genes/cell (default: 200)")
    parser.add_argument("--max-genes",   type=int,   default=2500,  help="Max genes/cell (default: 2500)")
    parser.add_argument("--min-umi",     type=int,   default=500,   help="Min total UMI/cell (default: 500)")
    parser.add_argument("--max-umi",     type=int,   default=12000, help="Max total UMI/cell (default: 12000)")
    parser.add_argument("--max-mito",    type=float, default=20,    help="Max mito %% (default: 20)")
    parser.add_argument("--out",         default="qc_results",      help="Output directory (default: qc_results/)")
    parser.add_argument("--save-filtered", action="store_true",     help="Save filtered h5ad file")
    parser.add_argument("--gen-code",    action="store_true",       help="Generate Scanpy pipeline via LLM")
    args = parser.parse_args()

    # ── Setup ──────────────────────────────────────────────────────
    import anndata as ad
    h5ad_path = Path(args.file)
    out_dir   = Path(args.out)
    out_dir.mkdir(parents=True, exist_ok=True)

    if not h5ad_path.exists():
        print(f"Error: file not found: {h5ad_path}")
        return

    # ── Load ───────────────────────────────────────────────────────
    print(f"\nLoading {h5ad_path.name}...")
    adata = ad.read_h5ad(h5ad_path)
    print(f"Loaded: {adata.n_obs:,} cells × {adata.n_vars:,} genes")

    # ── Run QC ─────────────────────────────────────────────────────
    thresholds = {
        "min_genes": args.min_genes, "max_genes": args.max_genes,
        "min_umi":   args.min_umi,   "max_umi":   args.max_umi,
        "max_mito":  args.max_mito,
    }
    adata_filtered, qc_summary, before = run_qc(adata, **thresholds)

    after = {
        "n_genes":   adata_filtered.obs["n_genes_by_counts"].values,
        "total_umi": adata_filtered.obs["total_counts"].values,
        "mito_pct":  adata_filtered.obs["pct_counts_mt"].values,
    }

    # ── Plots ──────────────────────────────────────────────────────
    print("Generating QC plots...")
    plot_path = generate_qc_plots(before, after, thresholds, out_dir)

    # ── Save filtered h5ad ─────────────────────────────────────────
    filtered_path = None
    if args.save_filtered:
        filtered_path = out_dir / f"{h5ad_path.stem}_filtered.h5ad"
        adata_filtered.write_h5ad(filtered_path)
        print(f"  Filtered h5ad saved: {filtered_path}")

    # ── Generate Scanpy pipeline ───────────────────────────────────
    profile = {"shape": {"n_cells": adata.n_obs, "n_genes": adata.n_vars}}
    if args.gen_code:
        print("Generating Scanpy pipeline via LLM...")
        generate_scanpy_script(qc_summary, profile, out_dir)

    # ── Save QC summary JSON ───────────────────────────────────────
    summary_path = out_dir / "qc_summary.json"
    summary_path.write_text(json.dumps(qc_summary, indent=2))
    print(f"  QC summary JSON: {summary_path}")

    # ── Done ───────────────────────────────────────────────────────
    print(f"\n✅  QC complete. All outputs in: {out_dir}/")
    print(f"    qc_plots.png     — 6-panel QC figure")
    print(f"    qc_summary.json  — machine-readable QC stats")
    if args.save_filtered:
        print(f"    {h5ad_path.stem}_filtered.h5ad — filtered dataset")
    if args.gen_code:
        print(f"    next_steps_pipeline.py — LLM-generated Scanpy code")
    print(f"\nNext: python report_generator.py --profile profile.json --qc {out_dir}/qc_summary.json --plot {out_dir}/qc_plots.png\n")


if __name__ == "__main__":
    main()