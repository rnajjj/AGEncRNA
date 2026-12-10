# Purpose: adjudicate the identity of cluster 16 (1173 cells; markers suggested Basophil/Mast, CellTypist L1 majority vote says Progenitor cell),
# inspect the specific L2/L3 labels CellTypist gives this cluster to see whether the AIFI model has finer-grained Basophil/Mast-related labels.

# Data root (original workspace with the rds files and results/) is set by the AGENCRNA_ROOT environment variable; see configs/paths.example.env
PROJECT_ROOT <- Sys.getenv("AGENCRNA_ROOT")
if (!nzchar(PROJECT_ROOT)) stop("Please set the AGENCRNA_ROOT environment variable first")

library(Seurat)
library(dplyr)

t0 <- Sys.time()

obj <- readRDS(file.path(PROJECT_ROOT, "rerun/02_clisi_theta_select/results/baseline_theta0_coarse_annotated.rds"))
cluster_meta <- data.frame(
  barcode = rownames(obj@meta.data),
  cluster = obj@meta.data[["RNA_snn_res.0.05"]]
)
rm(obj); gc()

ct_pred <- read.csv(file.path(PROJECT_ROOT, "rerun/celltypist_test/results/celltypist_predictions_per_cell.csv"),
                     row.names = 1)
ct_pred$barcode <- rownames(ct_pred)

merged <- merge(cluster_meta, ct_pred, by = "barcode")
sub16 <- merged[merged$cluster == "16", ]
cat("Cluster 16 cell count:", nrow(sub16), "\n\n")

cat("=== L1 label distribution ===\n")
print(round(prop.table(table(sub16$celltypist_L1)) * 100, 1))

cat("\n=== L2 label distribution ===\n")
print(round(prop.table(table(sub16$celltypist_L2)) * 100, 1))

cat("\n=== L3 label distribution ===\n")
print(round(prop.table(table(sub16$celltypist_L3)) * 100, 1))

cat("\n=== Median confidence ===\n")
cat("L1_conf:", median(sub16$celltypist_L1_conf), "\n")
cat("L2_conf:", median(sub16$celltypist_L2_conf), "\n")
cat("L3_conf:", median(sub16$celltypist_L3_conf), "\n")

# Check whether the AIFI model contains Basophil/Mast-related labels
cat("\n=== Does the AIFI model label scheme contain Basophil/Mast-related labels? ===\n")
model_dir <- file.path(PROJECT_ROOT, "pbmc_refer")
cat("(Checked via the range of L2/L3 label values across all cells; if the model scheme has no such label, this cluster cannot be assigned to it)\n")
all_l2 <- unique(merged$celltypist_L2)
all_l3 <- unique(merged$celltypist_L3)
cat("L2 labels containing Baso/Mast-related keywords:", paste(grep("Baso|Mast", all_l2, value=TRUE, ignore.case=TRUE), collapse=", "), "\n")
cat("L3 labels containing Baso/Mast-related keywords:", paste(grep("Baso|Mast", all_l3, value=TRUE, ignore.case=TRUE), collapse=", "), "\n")
cat("L2 labels containing Progenitor-related keywords:", paste(grep("Progenitor|HSC|CD34", all_l2, value=TRUE, ignore.case=TRUE), collapse=", "), "\n")
cat("L3 labels containing Progenitor-related keywords:", paste(grep("Progenitor|HSC|CD34", all_l3, value=TRUE, ignore.case=TRUE), collapse=", "), "\n")

write.csv(sub16, file.path(PROJECT_ROOT, "rerun/03_coarse_clustering/results/cluster16_celltypist_detail.csv"), row.names = FALSE)

cat("\nAll done, elapsed:", format(Sys.time() - t0), "\n")
