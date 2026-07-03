"""
clustering_pipeline.py
======================
Runs the full post-QC Scanpy pipeline:
  normalize → log1p → highly variable genes → scale → PCA
  → neighbors → UMAP → leiden clustering

Auto-tunes leiden resolution based on cell count.
Saves the clustered h5ad and a clustering_summary.json.

Usage
-----
  python clustering_pipeline.py qc_results/pbmc3k_filtered.h5ad
  python clustering_pipeline.py qc_results/pbmc3k_filtered.h5ad --resolution 0.5
  python clustering_pipeline.py qc_results/pbmc3k_filtered.h5ad --out clustering_results/

Install
-------
  pip install anndata scanpy leidenalg
"""

import argparse
import json
import os
import time
import warnings
from pathlib import Path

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


# ─────────────────────────────────────────────────────────────────────
# 1. AUTO-TUNE RESOLUTION
# ─────────────────────────────────────────────────────────────────────

def suggest_resolution(n_cells: int) -> float:
    """
    Suggest a leiden resolution based on cell count.

    Research basis:
    - <2k cells: 0.3 → 5-8 clusters, avoids over-splitting small datasets
    - 2k-5k:    0.5 → 8-12 clusters, standard PBMC-like datasets
    - 5k-20k:   0.6 → 12-18 clusters, larger heterogeneous datasets
    - 20k-50k:  0.8 → 18-25 clusters, atlas-scale datasets
    - >50k:     1.0 → 25+ clusters, full atlas datasets
    """
    if n_cells < 2000:   return 0.3
    elif n_cells < 5000: return 0.5
    elif n_cells < 20000:return 0.6
    elif n_cells < 50000:return 0.8
    else:                return 1.0


# ─────────────────────────────────────────────────────────────────────
# 2. CORE PIPELINE
# ─────────────────────────────────────────────────────────────────────

def run_clustering(adata, resolution=None, n_top_genes=2000,
                   n_pcs=40, n_neighbors=15, random_state=42):
    """
    Run the full clustering pipeline on a QC-filtered AnnData object.

    Parameters
    ----------
    adata        : AnnData — QC-filtered, raw counts
    resolution   : float  — leiden resolution (None = auto-tune)
    n_top_genes  : int    — number of highly variable genes
    n_pcs        : int    — number of PCA components
    n_neighbors  : int    — number of neighbors for graph construction
    random_state : int    — random seed for reproducibility

    Returns
    -------
    (adata_clustered, clustering_summary dict)
    """
    import scanpy as sc
    import numpy as np

    t0 = time.time()
    n_cells = adata.n_obs

    if resolution is None:
        resolution = suggest_resolution(n_cells)

    print(f"\n── Clustering Pipeline ──────────────────────────────────")
    print(f"  Cells:      {n_cells:,}")
    print(f"  Genes:      {adata.n_vars:,}")
    print(f"  Resolution: {resolution} (auto-tuned for {n_cells:,} cells)")
    print(f"  HVGs:       {n_top_genes}")
    print(f"  PCs:        {n_pcs}")

    # ── Step 1: Normalize ──────────────────────────────────────────
    print("\n  [1/7] Normalizing counts...")
    # Save raw counts before normalizing
    adata.layers["raw_counts"] = adata.X.copy()
    sc.pp.normalize_total(adata, target_sum=1e4)

    # ── Step 2: Log transform ──────────────────────────────────────
    print("  [2/7] Log-transforming...")
    sc.pp.log1p(adata)
    adata.layers["log1p_norm"] = adata.X.copy()

    # ── Step 3: Highly variable genes ─────────────────────────────
    print(f"  [3/7] Finding {n_top_genes} highly variable genes...")
    sc.pp.highly_variable_genes(
        adata,
        n_top_genes=n_top_genes,
        subset=False,          # keep all genes, just flag HVGs
        flavor="seurat_v3",
        layer="raw_counts",
    )
    n_hvg = adata.var["highly_variable"].sum()
    print(f"         {n_hvg:,} HVGs identified")

    # Work on HVG subset for PCA/neighbors/clustering
    adata_hvg = adata[:, adata.var["highly_variable"]].copy()

    # ── Step 4: Scale ──────────────────────────────────────────────
    print("  [4/7] Scaling...")
    sc.pp.scale(adata_hvg, max_value=10)

    # ── Step 5: PCA ────────────────────────────────────────────────
    print(f"  [5/7] PCA ({n_pcs} components)...")
    sc.tl.pca(adata_hvg, n_comps=n_pcs, svd_solver="arpack",
              random_state=random_state)

    # Copy PCA back to full adata
    adata.obsm["X_pca"] = adata_hvg.obsm["X_pca"]
    adata.varm["PCs"] = np.zeros((adata.n_vars, n_pcs))
    adata.uns["pca"] = adata_hvg.uns["pca"]

    # Variance explained
    var_ratio = adata.uns["pca"]["variance_ratio"]
    var_cumsum = float(var_ratio[:n_pcs].cumsum()[-1])
    print(f"         Variance explained by {n_pcs} PCs: {var_cumsum:.1%}")

    # ── Step 6: Neighbors + UMAP ───────────────────────────────────
    print(f"  [6/7] Building neighbor graph (k={n_neighbors}) + UMAP...")
    sc.pp.neighbors(adata, n_neighbors=n_neighbors,
                    n_pcs=n_pcs, random_state=random_state)
    sc.tl.umap(adata, random_state=random_state)

    # ── Step 7: Leiden clustering ──────────────────────────────────
    print(f"  [7/7] Leiden clustering (resolution={resolution})...")
    sc.tl.leiden(adata, resolution=resolution,
                 random_state=random_state, key_added="leiden")

    n_clusters = adata.obs["leiden"].nunique()
    cluster_sizes = adata.obs["leiden"].value_counts().sort_index()

    t_elapsed = time.time() - t0
    print(f"\n  Done in {t_elapsed:.1f}s")
    print(f"  Clusters found: {n_clusters}")
    print(f"  Cluster sizes:  {cluster_sizes.min()}–{cluster_sizes.max()} cells")
    print(f"──────────────────────────────────────────────────────────\n")

    # ── Summary dict ───────────────────────────────────────────────
    summary = {
        "n_cells":      int(n_cells),
        "n_genes":      int(adata.n_vars),
        "n_hvg":        int(n_hvg),
        "n_clusters":   int(n_clusters),
        "resolution":   float(resolution),
        "n_pcs":        int(n_pcs),
        "n_neighbors":  int(n_neighbors),
        "variance_explained_pct": round(var_cumsum * 100, 2),
        "cluster_sizes": {
            str(k): int(v)
            for k, v in cluster_sizes.items()
        },
        "pipeline_time_sec": round(t_elapsed, 1),
        "params": {
            "normalize_target": 10000,
            "n_top_genes":      n_top_genes,
            "hvg_flavor":       "seurat_v3",
            "scale_max":        10,
            "n_pcs":            n_pcs,
            "n_neighbors":      n_neighbors,
            "leiden_resolution":resolution,
            "random_state":     random_state,
        }
    }

    return adata, summary


# ─────────────────────────────────────────────────────────────────────
# 3. MAIN
# ─────────────────────────────────────────────────────────────────────

def main():
    parser = argparse.ArgumentParser(
        description="GenomicsInsight clustering pipeline — normalize, cluster, UMAP"
    )
    parser.add_argument("file",
                        help="Path to QC-filtered .h5ad file")
    parser.add_argument("--resolution", type=float, default=None,
                        help="Leiden resolution (default: auto-tuned by cell count)")
    parser.add_argument("--n-top-genes", type=int, default=2000,
                        help="Highly variable genes to use (default: 2000)")
    parser.add_argument("--n-pcs", type=int, default=40,
                        help="PCA components (default: 40)")
    parser.add_argument("--n-neighbors", type=int, default=15,
                        help="Neighbors for graph (default: 15)")
    parser.add_argument("--out", default="clustering_results",
                        help="Output directory (default: clustering_results/)")
    args = parser.parse_args()

    import anndata as ad

    h5ad_path = Path(args.file)
    out_dir   = Path(args.out)
    out_dir.mkdir(parents=True, exist_ok=True)

    if not h5ad_path.exists():
        print(f"Error: file not found: {h5ad_path}")
        return

    print(f"\nLoading {h5ad_path.name}...")
    adata = ad.read_h5ad(h5ad_path)
    print(f"Loaded: {adata.n_obs:,} cells x {adata.n_vars:,} genes")

    adata, summary = run_clustering(
        adata,
        resolution=args.resolution,
        n_top_genes=args.n_top_genes,
        n_pcs=args.n_pcs,
        n_neighbors=args.n_neighbors,
    )

    # Save clustered h5ad
    clustered_path = out_dir / f"{h5ad_path.stem}_clustered.h5ad"
    adata.write_h5ad(clustered_path)
    print(f"  Clustered h5ad saved: {clustered_path}")

    # Save summary JSON
    summary_path = out_dir / "clustering_summary.json"
    summary_path.write_text(json.dumps(summary, indent=2))
    print(f"  Summary JSON saved:   {summary_path}")

    print(f"\n✅  Clustering complete.")
    print(f"    Clusters:  {summary['n_clusters']}")
    print(f"    Next: python umap_generator.py {clustered_path}")
    print()


if __name__ == "__main__":
    main()