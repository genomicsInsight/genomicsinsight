# Run this Python script once — it downloads and saves as h5ad automatically
import scanpy as sc
adata = sc.datasets.pbmc3k()          # downloads ~20MB automatically
adata.write_h5ad("pbmc3k.h5ad")
print(f"Saved: {adata.n_obs} cells x {adata.n_vars} genes")