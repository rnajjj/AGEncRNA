# Stage 6 extension: cDC check (2026-08-20; an expert pointed out that the final 8 L1 lineages lack conventional dendritic cells cDC1/cDC2).
# Reuses the existing per-cell CellTypist L1/L2/L3 predictions (rerun/celltypist_test/), cross-checks them against the current final Cell_Type_L1 (v2,
# rerun/08_reassembly/results/final_annotated_obj.rds) to answer:
# 1. Does the pDC bucket (2,804 cells) contain cDC1 (CLEC9A is a cDC1 marker, not a pDC marker; the earlier call used the wrong marker)
# 2. Is cDC2 hidden in the Monocyte bucket (CD1C/FCER1A/CLEC10A signature; transcriptionally close to monocytes and easily missed)
# 3. Among all 630,979 cells, in which Cell_Type_L1 buckets are the cells called "DC" by CellTypist L1 currently scattered

# Data root (original workspace with the rds files and results/) is set by the AGENCRNA_ROOT environment variable; see configs/paths.example.env
PROJECT_ROOT <- Sys.getenv("AGENCRNA_ROOT")
if (!nzchar(PROJECT_ROOT)) stop("Please set the AGENCRNA_ROOT environment variable first")

library(Seurat)
library(dplyr)

t0 <- Sys.time()

cat("Reading current final annotation object (v2) meta.data...\n")
obj <- readRDS(file.path(PROJECT_ROOT, "rerun/08_reassembly/results/final_annotated_obj.rds"))
current_meta <- data.frame(barcode = rownames(obj@meta.data), Cell_Type_L1_v2 = obj$Cell_Type_L1)
rm(obj); gc()
cat("Read complete, elapsed:", format(Sys.time() - t0), "\n")

ct_pred <- read.csv(file.path(PROJECT_ROOT, "rerun/celltypist_test/results/celltypist_predictions_per_cell.csv"), row.names = 1)
ct_pred$barcode <- rownames(ct_pred)

merged <- merge(current_meta, ct_pred[, c("barcode", "celltypist_L1", "celltypist_L2", "celltypist_L3")], by = "barcode")
cat("Cell count after merging:", nrow(merged), "\n\n")

cat("============================================================\n")
cat("Q1: In which Cell_Type_L1 buckets are cells called 'DC' by CellTypist L1 currently scattered?\n")
dc_l1 <- merged[merged$celltypist_L1 == "DC", ]
cat("Total:", nrow(dc_l1), "\n")
print(table(dc_l1$Cell_Type_L1_v2))

cat("\nSpecific L2/L3 label distribution of these DC cells:\n")
cat("-- L2 --\n")
print(sort(table(dc_l1$celltypist_L2), decreasing = TRUE))
cat("-- L3 (top 10) --\n")
print(head(sort(table(dc_l1$celltypist_L3), decreasing = TRUE), 10))

cat("\n============================================================\n")
cat("Q2: CellTypist L2/L3 composition within the pDC bucket (2,804 cells) (does it contain cDC1)\n")
pdc_bucket <- merged[merged$Cell_Type_L1_v2 == "pDC", ]
cat("pDC bucket total:", nrow(pdc_bucket), "\n")
cat("-- L2 distribution --\n")
print(round(100 * sort(table(pdc_bucket$celltypist_L2), decreasing = TRUE) / nrow(pdc_bucket), 1))
cat("-- L3 distribution (top 10) --\n")
l3_dist <- round(100 * sort(table(pdc_bucket$celltypist_L3), decreasing = TRUE) / nrow(pdc_bucket), 1)
print(head(l3_dist, 10))

cat("\n============================================================\n")
cat("Q3: Is cDC2/cDC1 hidden in the Monocyte bucket (168,992 cells)\n")
mono_bucket <- merged[merged$Cell_Type_L1_v2 == "Monocyte", ]
cat("Monocyte bucket total:", nrow(mono_bucket), "\n")
cat("-- L2 distribution (DC keywords only) --\n")
l2_tab <- table(mono_bucket$celltypist_L2)
print(l2_tab[grepl("DC|cDC", names(l2_tab), ignore.case = TRUE)])
cat("-- Full L2 distribution (top 10) --\n")
print(head(sort(l2_tab, decreasing = TRUE), 10))
cat("-- L3 distribution (DC keywords only) --\n")
l3_tab <- table(mono_bucket$celltypist_L3)
print(l3_tab[grepl("DC|cDC", names(l3_tab), ignore.case = TRUE)])

cat("\nAll done, total elapsed:", format(Sys.time() - t0), "\n")
