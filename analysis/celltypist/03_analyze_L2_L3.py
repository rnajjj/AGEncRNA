"""
Purpose: analyze the CellTypist L2/L3 predictions in depth, focusing on:
1. Of the 73.8% of cells in the NK bucket (project Cell_Type_L1="NK cell") that CellTypist L1 called "T cell",
   what are the specific labels at the L3 level? Are they clear T cell subtypes (supporting "true contamination/doublet"),
   or NK-related/transitional labels (supporting "NKT-like cells")?
2. Of the 14.3% of the T bucket called NK, what is the L3 breakdown?
3. Where do the Unclassified_technical bucket cells go at L2/L3, and are any identifiable real cell types misclassified?
"""
import os

# Data root is set by the AGENCRNA_ROOT environment variable; see configs/paths.example.env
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

# 1. Cells in the NK bucket that L1 called T cell
nk_bucket = df[df["Cell_Type_L1"] == "NK cell"]
nk_as_t = nk_bucket[nk_bucket["celltypist_L1"] == "T cell"]
report(nk_as_t, "NK bucket and CellTypist L1 = T cell")

nk_as_nk = nk_bucket[nk_bucket["celltypist_L1"] == "NK cell"]
report(nk_as_nk, "NK bucket and CellTypist L1 = NK cell (control group)")

# 2. Cells in the T bucket that L1 called NK
t_bucket = df[df["Cell_Type_L1"] == "T cell"]
t_as_nk = t_bucket[t_bucket["celltypist_L1"] == "NK cell"]
report(t_as_nk, "T bucket and CellTypist L1 = NK cell")

# 3. Where the Unclassified_technical bucket goes at L2/L3
unclass = df[df["Cell_Type_L1"] == "Unclassified_technical"]
report(unclass, "Unclassified_technical bucket overall L2/L3 destinations", n_top=20)

# Confidence distribution, to judge how certain the predictions are
print("\n=== Median CellTypist_L1 confidence per group ===")
for name, sub in [("NK bucket->called T", nk_as_t), ("NK bucket->called NK", nk_as_nk),
                   ("T bucket->called NK", t_as_nk), ("Unclassified overall", unclass)]:
    print(f"{name}: L1_conf median={sub['celltypist_L1_conf'].median():.3f}, "
          f"L3_conf median={sub['celltypist_L3_conf'].median():.3f}")

print("\nAll done")
