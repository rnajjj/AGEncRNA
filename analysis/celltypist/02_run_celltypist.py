"""
Purpose: read the raw counts matrix exported from R (restricted to the genes needed by the CellTypist models),
apply the standard CellTypist preprocessing (normalize_total=1e4 + log1p), run the three models L1/L2/L3,
and cross-compare the predictions with this project's existing marker+SingleR calls (Cell_Type_L1) (confusion matrix).
"""
import os

# Data root is set by the AGENCRNA_ROOT environment variable; see configs/paths.example.env
PROJECT_ROOT = os.environ["AGENCRNA_ROOT"]

import scanpy as sc
import anndata as ad
import scipy.io
import scipy.sparse
import pandas as pd
import numpy as np
import celltypist
import time

data_dir = os.path.join(PROJECT_ROOT, "rerun/celltypist_test/data")
model_dir = os.path.join(PROJECT_ROOT, "pbmc_refer")
out_dir = os.path.join(PROJECT_ROOT, "rerun/celltypist_test/results")
import os
os.makedirs(out_dir, exist_ok=True)

t0 = time.time()
print("Reading counts matrix...", flush=True)
counts = scipy.io.mmread(f"{data_dir}/counts.mtx").tocsr().T  # mtx is genes x cells; transpose to cells x genes
genes = pd.read_csv(f"{data_dir}/genes.txt", header=None)[0].values
barcodes = pd.read_csv(f"{data_dir}/barcodes.txt", header=None)[0].values
meta = pd.read_csv(f"{data_dir}/metadata.csv")
meta.index = meta["barcode"]

print(f"counts matrix dimensions: {counts.shape}, elapsed: {time.time()-t0:.1f}s", flush=True)

adata = ad.AnnData(X=counts, obs=pd.DataFrame(index=barcodes), var=pd.DataFrame(index=genes))
adata.obs = adata.obs.join(meta.drop(columns=["barcode"]))

# CellTypist standard preprocessing: normalize_total(1e4) + log1p
sc.pp.normalize_total(adata, target_sum=1e4)
sc.pp.log1p(adata)
print(f"Preprocessing complete, elapsed: {time.time()-t0:.1f}s", flush=True)

results_summary = {}
for lvl in ["L1", "L2", "L3"]:
    import glob
    model_path = glob.glob(f"{model_dir}/*_AIFI_{lvl}_*.pkl")[0]
    print(f"\n=== Running {lvl} model: {model_path} ===", flush=True)
    t1 = time.time()
    model = celltypist.models.Model.load(model_path)
    pred = celltypist.annotate(adata, model=model, majority_voting=False)
    print(f"{lvl} prediction complete, elapsed: {time.time()-t1:.1f}s", flush=True)
    adata.obs[f"celltypist_{lvl}"] = pred.predicted_labels["predicted_labels"].values
    adata.obs[f"celltypist_{lvl}_conf"] = pred.probability_matrix.max(axis=1).values

# Save the complete per-cell predictions
adata.obs.to_csv(f"{out_dir}/celltypist_predictions_per_cell.csv")
print(f"\nPer-cell predictions saved: {out_dir}/celltypist_predictions_per_cell.csv", flush=True)

# L1 confusion matrix: celltypist L1 vs this project's Cell_Type_L1
print("\n=== L1 confusion matrix: project Cell_Type_L1 (rows) vs CellTypist L1 prediction (columns) ===", flush=True)
confusion = pd.crosstab(adata.obs["Cell_Type_L1"], adata.obs["celltypist_L1"])
confusion.to_csv(f"{out_dir}/confusion_matrix_L1.csv")
print(confusion, flush=True)

# For each project major class, the most common CellTypist L1 label and the agreement rate
print("\n=== Main CellTypist L1 call for each project major class ===", flush=True)
for ct in adata.obs["Cell_Type_L1"].unique():
    sub = adata.obs[adata.obs["Cell_Type_L1"] == ct]
    top = sub["celltypist_L1"].value_counts(normalize=True).head(3)
    print(f"{ct} (n={len(sub)}):")
    for label, frac in top.items():
        print(f"    {label}: {frac*100:.1f}%")

print(f"\nAll done, total elapsed: {time.time()-t0:.1f}s", flush=True)
