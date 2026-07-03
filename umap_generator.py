"""
umap_generator.py
=================
Generates publication-quality UMAP plots from a clustered h5ad file.

Produces 4 panels:
  1. Coloured by leiden cluster (categorical, labelled)
  2. Coloured by mitochondrial %
  3. Coloured by total UMI counts
  4. Coloured by cell type annotation (if available from annotator)

Also generates individual cluster-labelled UMAP for the PDF report.

Usage
-----
  python umap_generator.py clustering_results/pbmc3k_filtered_clustered.h5ad
  python umap_generator.py clustered.h5ad --out umap_results/ --label cell_type

Install
-------
  pip install anndata scanpy matplotlib
"""

import argparse
import os
import warnings
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
import matplotlib.patches as mpatches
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


# ── Design constants ───────────────────────────────────────────────
BG      = "#09090F"
BG2     = "#0F1019"
TEXT2   = "#8888A8"
SPINE   = "#222230"

# 16-colour palette — works for up to 16 clusters
# Chosen for maximal distinguishability on dark background
PALETTE = [
    "#6C63FF", "#22C55E", "#EF4444", "#F59E0B",
    "#3B82F6", "#EC4899", "#14B8A6", "#F97316",
    "#8B5CF6", "#84CC16", "#06B6D4", "#E11D48",
    "#0EA5E9", "#A3E635", "#FB923C", "#C026D3",
]


# ─────────────────────────────────────────────────────────────────────
# 1. HELPERS
# ─────────────────────────────────────────────────────────────────────

def _style_umap_ax(ax, title):
    ax.set_facecolor(BG2)
    ax.set_title(title, color=TEXT2, fontsize=10, pad=6)
    ax.set_xlabel("UMAP 1", color=TEXT2, fontsize=8)
    ax.set_ylabel("UMAP 2", color=TEXT2, fontsize=8)
    ax.tick_params(colors=TEXT2, labelsize=7)
    for sp in ax.spines.values():
        sp.set_edgecolor(SPINE)


def _scatter_continuous(ax, umap_coords, values, cmap, label):
    """Scatter plot coloured by a continuous variable."""
    sc = ax.scatter(
        umap_coords[:, 0], umap_coords[:, 1],
        c=values, cmap=cmap, s=2.5, alpha=0.7,
        linewidths=0, rasterized=True,
    )
    cb = plt.colorbar(sc, ax=ax, shrink=0.75, pad=0.02)
    cb.set_label(label, color=TEXT2, fontsize=8)
    cb.ax.tick_params(colors=TEXT2, labelsize=7)
    return sc


def _scatter_categorical(ax, umap_coords, labels, palette, add_legend=True):
    """Scatter plot coloured by categorical variable (clusters / cell types)."""
    unique = sorted(labels.unique(), key=lambda x: str(x))
    color_map = {cat: palette[i % len(palette)] for i, cat in enumerate(unique)}

    for cat in unique:
        mask = labels == cat
        ax.scatter(
            umap_coords[mask, 0], umap_coords[mask, 1],
            c=color_map[cat], s=2.5, alpha=0.8,
            linewidths=0, rasterized=True,
            label=str(cat),
        )

    # Cluster number labels at centroid
    for cat in unique:
        mask = labels == cat
        cx = umap_coords[mask, 0].mean()
        cy = umap_coords[mask, 1].mean()
        ax.text(cx, cy, str(cat),
                fontsize=7, fontweight="bold",
                color="white", ha="center", va="center",
                bbox=dict(boxstyle="round,pad=0.15",
                          facecolor=color_map[cat],
                          edgecolor="none", alpha=0.85))

    if add_legend and len(unique) <= 16:
        patches = [mpatches.Patch(color=color_map[c], label=str(c))
                   for c in unique]
        ax.legend(handles=patches, fontsize=6,
                  facecolor=BG2, labelcolor=TEXT2,
                  edgecolor=SPINE, framealpha=0.9,
                  ncol=2 if len(unique) > 8 else 1,
                  loc="upper right", markerscale=1.5)

    return color_map


# ─────────────────────────────────────────────────────────────────────
# 2. MAIN PLOT — 4-panel UMAP grid
# ─────────────────────────────────────────────────────────────────────

def generate_umap_plots(adata, out_dir: Path,
                        cell_type_col: str = None) -> dict:
    """
    Generate the 4-panel UMAP figure.

    Parameters
    ----------
    adata         : clustered AnnData with X_umap in obsm
    out_dir       : output directory
    cell_type_col : obs column for cell type annotations (optional)

    Returns
    -------
    dict of {plot_name: path}
    """
    import pandas as pd

    umap_coords = adata.obsm["X_umap"]
    leiden      = adata.obs["leiden"]

    fig = plt.figure(figsize=(16, 12))
    fig.patch.set_facecolor(BG)
    fig.suptitle("GenomicsInsight — UMAP Analysis",
                 color="#EDEDF5", fontsize=14, fontweight="bold", y=0.98)

    # Decide layout based on whether cell types are available
    has_celltype = cell_type_col and cell_type_col in adata.obs.columns
    ncols = 2
    nrows = 2 if has_celltype else 2
    gs = gridspec.GridSpec(nrows, ncols, figure=fig,
                           hspace=0.35, wspace=0.3)

    out_paths = {}

    # ── Panel 1: Leiden clusters ───────────────────────────────────
    ax1 = fig.add_subplot(gs[0, 0])
    _style_umap_ax(ax1, "Leiden clusters")
    color_map = _scatter_categorical(ax1, umap_coords, leiden, PALETTE)

    # ── Panel 2: Mitochondrial % ───────────────────────────────────
    ax2 = fig.add_subplot(gs[0, 1])
    _style_umap_ax(ax2, "Mitochondrial %")
    if "pct_counts_mt" in adata.obs.columns:
        _scatter_continuous(ax2, umap_coords,
                           adata.obs["pct_counts_mt"].values,
                           "RdYlGn_r", "Mito %")
    else:
        ax2.text(0.5, 0.5, "Mito % not available",
                transform=ax2.transAxes, ha="center", va="center",
                color=TEXT2, fontsize=10)

    # ── Panel 3: Total UMI ─────────────────────────────────────────
    ax3 = fig.add_subplot(gs[1, 0])
    _style_umap_ax(ax3, "Total UMI counts")
    umi_col = "total_counts" if "total_counts" in adata.obs.columns else None
    if umi_col:
        _scatter_continuous(ax3, umap_coords,
                           np.log1p(adata.obs[umi_col].values),
                           "viridis", "log(UMI+1)")
    else:
        ax3.text(0.5, 0.5, "UMI counts not available",
                transform=ax3.transAxes, ha="center", va="center",
                color=TEXT2, fontsize=10)

    # ── Panel 4: Cell types or genes/cell ─────────────────────────
    ax4 = fig.add_subplot(gs[1, 1])
    if has_celltype:
        _style_umap_ax(ax4, "Cell type annotation")
        _scatter_categorical(ax4, umap_coords,
                            adata.obs[cell_type_col], PALETTE)
    else:
        _style_umap_ax(ax4, "Genes per cell")
        g_col = "n_genes_by_counts" if "n_genes_by_counts" in adata.obs.columns else None
        if g_col:
            _scatter_continuous(ax4, umap_coords,
                               adata.obs[g_col].values,
                               "plasma", "Genes detected")
        else:
            ax4.text(0.5, 0.5, "Run annotator to see\ncell type labels here",
                    transform=ax4.transAxes, ha="center", va="center",
                    color=TEXT2, fontsize=10)

    # Save main 4-panel figure
    main_path = out_dir / "umap_4panel.png"
    plt.savefig(main_path, dpi=150, bbox_inches="tight", facecolor=BG)
    plt.close()
    out_paths["umap_4panel"] = main_path
    print(f"  4-panel UMAP saved: {main_path}")

    # ── Standalone cluster UMAP (for PDF report) ───────────────────
    fig2, ax = plt.subplots(figsize=(8, 6))
    fig2.patch.set_facecolor(BG)
    _style_umap_ax(ax, "Leiden clusters")
    _scatter_categorical(ax, umap_coords, leiden, PALETTE)
    plt.tight_layout(pad=1.5)
    cluster_path = out_dir / "umap_clusters.png"
    plt.savefig(cluster_path, dpi=150, bbox_inches="tight", facecolor=BG)
    plt.close()
    out_paths["umap_clusters"] = cluster_path
    print(f"  Cluster UMAP saved:  {cluster_path}")

    # ── Save colour map (for annotator to use) ─────────────────────
    color_map_path = out_dir / "cluster_colors.json"
    color_map_path.write_text(
        __import__("json").dumps(
            {str(k): v for k, v in color_map.items()}, indent=2
        )
    )

    return out_paths


# ─────────────────────────────────────────────────────────────────────
# 3. MARKER GENE EXTRACTOR
#    Extracts top N marker genes per cluster using rank_genes_groups
# ─────────────────────────────────────────────────────────────────────

def extract_marker_genes(adata, n_genes: int = 10,
                         method: str = "wilcoxon") -> dict:
    """
    Run differential expression to find marker genes per cluster.

    Parameters
    ----------
    adata    : AnnData with leiden column and log-normalized counts
    n_genes  : number of top marker genes per cluster
    method   : 'wilcoxon' (default, non-parametric, fast) or 't-test'

    Returns
    -------
    dict: {cluster_id: {genes, scores, log2fc, pvals_adj}}
    """
    import scanpy as sc

    print(f"  Extracting top {n_genes} marker genes per cluster ({method})...")

    # Make sure we're working on log-normalized data
    if "log1p_norm" in adata.layers:
        adata.X = adata.layers["log1p_norm"]

    sc.tl.rank_genes_groups(
        adata,
        groupby="leiden",
        method=method,
        n_genes=n_genes,
        use_raw=False,
        key_added="rank_genes_groups",
    )

    result = adata.uns["rank_genes_groups"]
    cluster_ids = result["names"].dtype.names

    markers = {}
    for cl in cluster_ids:
        markers[cl] = {
            "genes":    list(result["names"][cl]),
            "scores":   [round(float(s), 3) for s in result["scores"][cl]],
            "log2fc":   [round(float(f), 3) for f in result["logfoldchanges"][cl]],
            "pvals_adj":[float(p) for p in result["pvals_adj"][cl]],
        }

    n_clusters = len(markers)
    print(f"  Marker genes extracted: {n_clusters} clusters")
    for cl, data in markers.items():
        print(f"    Cluster {cl}: {', '.join(data['genes'][:5])}...")

    return markers


# ─────────────────────────────────────────────────────────────────────
# 4. MAIN
# ─────────────────────────────────────────────────────────────────────

def main():
    parser = argparse.ArgumentParser(
        description="GenomicsInsight UMAP generator + marker gene extractor"
    )
    parser.add_argument("file",     help="Path to clustered .h5ad file")
    parser.add_argument("--out",    default="clustering_results",
                        help="Output directory (default: clustering_results/)")
    parser.add_argument("--label",  default=None,
                        help="obs column for cell type labels (optional)")
    parser.add_argument("--n-markers", type=int, default=10,
                        help="Top marker genes per cluster (default: 10)")
    args = parser.parse_args()

    import anndata as ad
    import json

    h5ad_path = Path(args.file)
    out_dir   = Path(args.out)
    out_dir.mkdir(parents=True, exist_ok=True)

    if not h5ad_path.exists():
        print(f"Error: file not found: {h5ad_path}")
        return

    print(f"\nLoading {h5ad_path.name}...")
    adata = ad.read_h5ad(h5ad_path)
    print(f"Loaded: {adata.n_obs:,} cells x {adata.n_vars:,} genes")

    if "X_umap" not in adata.obsm:
        print("Error: no UMAP coordinates found.")
        print("Run clustering_pipeline.py first.")
        return

    n_clusters = adata.obs["leiden"].nunique()
    print(f"Clusters: {n_clusters}")

    # Generate UMAP plots
    print("\nGenerating UMAP plots...")
    plot_paths = generate_umap_plots(adata, out_dir, args.label)

    # Extract marker genes
    print("\nExtracting marker genes...")
    markers = extract_marker_genes(adata, n_genes=args.n_markers)

    markers_path = out_dir / "marker_genes.json"
    markers_path.write_text(json.dumps(markers, indent=2))
    print(f"  Marker genes saved: {markers_path}")

    print(f"\n✅  UMAP + markers complete.")
    print(f"    umap_4panel.png    — 4-panel UMAP figure")
    print(f"    umap_clusters.png  — standalone cluster UMAP for PDF")
    print(f"    marker_genes.json  — top markers per cluster")
    print(f"\n    Next: python cell_type_annotator.py {markers_path}")
    print()


if __name__ == "__main__":
    main()