"""
目的：深入分析CellTypist L2/L3预测结果，重点回答：
1. NK桶(本项目Cell_Type_L1="NK cell")里被CellTypist L1判成"T cell"的那73.8%细胞，
   在L3层面具体是什么标签？是明确的T细胞亚型(支持"真污染/doublet")，
   还是NK相关/过渡态标签(支持"NKT样细胞")？
2. T桶里被判成NK的14.3%，L3细分是什么？
3. Unclassified_technical桶在L2/L3的具体去向，是否有可识别的真实细胞类型被误归类？
"""
import os

# 数据根目录由环境变量 AGENCRNA_ROOT 指定，见 configs/paths.example.env
PROJECT_ROOT = os.environ["AGENCRNA_ROOT"]

import pandas as pd

out_dir = os.path.join(PROJECT_ROOT, "rerun/celltypist_test/results")
df = pd.read_csv(f"{out_dir}/celltypist_predictions_per_cell.csv", index_col=0)

pd.set_option("display.width", 160)
pd.set_option("display.max_rows", 100)

def report(sub, title, n_top=15):
    print(f"\n=== {title} (n={len(sub)}) ===")
    print("-- L2 top --")
    print((sub["celltypist_L2"].value_counts(normalize=True).head(n_top) * 100).round(1))
    print("-- L3 top --")
    print((sub["celltypist_L3"].value_counts(normalize=True).head(n_top) * 100).round(1))

# 1. NK桶里被L1判成T cell的细胞
nk_bucket = df[df["Cell_Type_L1"] == "NK cell"]
nk_as_t = nk_bucket[nk_bucket["celltypist_L1"] == "T cell"]
report(nk_as_t, "NK桶 且 CellTypist L1判为T cell")

nk_as_nk = nk_bucket[nk_bucket["celltypist_L1"] == "NK cell"]
report(nk_as_nk, "NK桶 且 CellTypist L1判为NK cell（对照组）")

# 2. T桶里被L1判成NK的细胞
t_bucket = df[df["Cell_Type_L1"] == "T cell"]
t_as_nk = t_bucket[t_bucket["celltypist_L1"] == "NK cell"]
report(t_as_nk, "T桶 且 CellTypist L1判为NK cell")

# 3. Unclassified_technical桶的L2/L3去向
unclass = df[df["Cell_Type_L1"] == "Unclassified_technical"]
report(unclass, "Unclassified_technical桶 整体L2/L3去向", n_top=20)

# 置信度分布，判断预测把握程度
print("\n=== 各组CellTypist_L1置信度中位数 ===")
for name, sub in [("NK桶->判T", nk_as_t), ("NK桶->判NK", nk_as_nk),
                   ("T桶->判NK", t_as_nk), ("Unclassified整体", unclass)]:
    print(f"{name}: L1_conf median={sub['celltypist_L1_conf'].median():.3f}, "
          f"L3_conf median={sub['celltypist_L3_conf'].median():.3f}")

print("\n全部完成")
