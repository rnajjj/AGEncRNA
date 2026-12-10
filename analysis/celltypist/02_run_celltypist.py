"""
目的：读取R端导出的raw counts矩阵(限制在CellTypist模型需要的基因内)，
按CellTypist标准预处理(normalize_total=1e4 + log1p)，跑L1/L2/L3三个模型，
把预测结果跟本项目已有的marker+SingleR判断(Cell_Type_L1)做交叉对比(混淆矩阵)。
"""
import os

# 数据根目录由环境变量 AGENCRNA_ROOT 指定，见 configs/paths.example.env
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
print("读取counts矩阵...", flush=True)
counts = scipy.io.mmread(f"{data_dir}/counts.mtx").tocsr().T  # mtx是genes x cells，转置成cells x genes
genes = pd.read_csv(f"{data_dir}/genes.txt", header=None)[0].values
barcodes = pd.read_csv(f"{data_dir}/barcodes.txt", header=None)[0].values
meta = pd.read_csv(f"{data_dir}/metadata.csv")
meta.index = meta["barcode"]

print(f"counts矩阵维度: {counts.shape}, 用时: {time.time()-t0:.1f}s", flush=True)

adata = ad.AnnData(X=counts, obs=pd.DataFrame(index=barcodes), var=pd.DataFrame(index=genes))
adata.obs = adata.obs.join(meta.drop(columns=["barcode"]))

# CellTypist标准预处理: normalize_total(1e4) + log1p
sc.pp.normalize_total(adata, target_sum=1e4)
sc.pp.log1p(adata)
print(f"预处理完成，用时: {time.time()-t0:.1f}s", flush=True)

results_summary = {}
for lvl in ["L1", "L2", "L3"]:
    import glob
    model_path = glob.glob(f"{model_dir}/*_AIFI_{lvl}_*.pkl")[0]
    print(f"\n=== 跑{lvl}模型: {model_path} ===", flush=True)
    t1 = time.time()
    model = celltypist.models.Model.load(model_path)
    pred = celltypist.annotate(adata, model=model, majority_voting=False)
    print(f"{lvl}预测完成，用时: {time.time()-t1:.1f}s", flush=True)
    adata.obs[f"celltypist_{lvl}"] = pred.predicted_labels["predicted_labels"].values
    adata.obs[f"celltypist_{lvl}_conf"] = pred.probability_matrix.max(axis=1).values

# 保存完整逐细胞预测结果
adata.obs.to_csv(f"{out_dir}/celltypist_predictions_per_cell.csv")
print(f"\n逐细胞预测结果已保存: {out_dir}/celltypist_predictions_per_cell.csv", flush=True)

# L1混淆矩阵：celltypist L1 vs 本项目Cell_Type_L1
print("\n=== L1混淆矩阵: 本项目Cell_Type_L1 (行) vs CellTypist L1预测 (列) ===", flush=True)
confusion = pd.crosstab(adata.obs["Cell_Type_L1"], adata.obs["celltypist_L1"])
confusion.to_csv(f"{out_dir}/confusion_matrix_L1.csv")
print(confusion, flush=True)

# 每个本项目大类，CellTypist L1给出的最常见标签和一致率
print("\n=== 每个本项目大类的CellTypist L1主要判断 ===", flush=True)
for ct in adata.obs["Cell_Type_L1"].unique():
    sub = adata.obs[adata.obs["Cell_Type_L1"] == ct]
    top = sub["celltypist_L1"].value_counts(normalize=True).head(3)
    print(f"{ct} (n={len(sub)}):")
    for label, frac in top.items():
        print(f"    {label}: {frac*100:.1f}%")

print(f"\n全部完成，总用时: {time.time()-t0:.1f}s", flush=True)
