# Purpose: bridge Stage 2/3. selected_theta=0; the 18-cluster (res=0.05) clustering result from the Stage 1.5 rehearsal is carried over as the formal Stage 2 output
# (clustering parameters already match the Stage 2 plan: theta0+dims1:30+k.param50+resolution 0.05; clustering is not rerun, see the change.log
# entry of 2026-08-19). This script runs the first step of the new Stage 3 workflow: take the CellTypist per-cell L1 predictions already computed (rerun/celltypist_test/)
# and take a per-cluster (RNA_snn_res.0.05) majority vote, cross-compare with the marker+SingleR calls already made in Stage 1.5 (coarse_L1_marker_vs_singleR_comparison.csv)
# to produce the formal Stage 3 cluster-level evidence table.

# Data root (original workspace with the rds files and results/) is set by the AGENCRNA_ROOT environment variable; see configs/paths.example.env
PROJECT_ROOT <- Sys.getenv("AGENCRNA_ROOT")
if (!nzchar(PROJECT_ROOT)) stop("Please set the AGENCRNA_ROOT environment variable first")

library(Seurat)
library(dplyr)

t0 <- Sys.time()

cat("Reading clustering meta.data (taking the RNA_snn_res.0.05 cluster labels)...\n")
obj <- readRDS(file.path(PROJECT_ROOT, "rerun/02_clisi_theta_select/results/baseline_theta0_coarse_annotated.rds"))
cluster_meta <- data.frame(
  barcode = rownames(obj@meta.data),
  cluster = obj@meta.data[["RNA_snn_res.0.05"]],
  marker_singleR_L1 = obj@meta.data[["Cell_Type_L1"]]
)
rm(obj); gc()
cat("Clustering meta read finished, elapsed:", format(Sys.time() - t0), ", cells:", nrow(cluster_meta), "\n")

cat("Reading CellTypist per-cell predictions...\n")
ct_pred <- read.csv(file.path(PROJECT_ROOT, "rerun/celltypist_test/results/celltypist_predictions_per_cell.csv"),
                     row.names = 1)
ct_pred$barcode <- rownames(ct_pred)
cat("CellTypist predictions read, cells:", nrow(ct_pred), "\n")

merged <- merge(cluster_meta, ct_pred[, c("barcode", "celltypist_L1", "celltypist_L1_conf",
                                           "celltypist_L2", "celltypist_L3")],
                 by = "barcode")
cat("Cells after merging:", nrow(merged), "(should equal 630979; if not, the barcodes do not match completely)\n")

# Per cluster: CellTypist L1 majority label + fraction + mean confidence
cluster_summary <- merged %>%
  group_by(cluster) %>%
  summarise(
    n_cells = n(),
    celltypist_majority_L1 = names(sort(table(celltypist_L1), decreasing = TRUE))[1],
    celltypist_majority_frac = max(table(celltypist_L1)) / n(),
    celltypist_mean_conf = mean(celltypist_L1_conf),
    marker_singleR_L1 = unique(marker_singleR_L1)[1],
    .groups = "drop"
  ) %>%
  arrange(as.numeric(as.character(cluster)))

# Read the existing marker+SingleR cluster-level call table for comparison
old_comparison <- read.csv(file.path(PROJECT_ROOT, "rerun/02_clisi_theta_select/results/coarse_L1_marker_vs_singleR_comparison.csv"))
old_comparison$cluster <- as.character(old_comparison$cluster)
cluster_summary$cluster <- as.character(cluster_summary$cluster)

final_table <- merge(cluster_summary, old_comparison[, c("cluster", "singleR_label")], by = "cluster")
final_table <- final_table[order(as.numeric(final_table$cluster)), ]

# Three-way consistency check: whether the CellTypist majority fraction is >=70%, and whether CellTypist agrees with marker/SingleR
# (only a rough string-level hint; whether the actual classes agree requires manually checking differences between label systems, e.g.
#  CellTypist "Erythrocyte" vs this project's "RBC/Erythroid", CellTypist has no separate pDC/Basophil labels, etc.)
final_table$celltypist_confident <- final_table$celltypist_majority_frac >= 0.70

write.csv(final_table,
          file.path(PROJECT_ROOT, "rerun/03_coarse_clustering/results/cluster_annotation_3way_comparison.csv"),
          row.names = FALSE)

cat("\n=== Stage 3 cluster-level three-way comparison table (CellTypist majority / marker+SingleR / raw SingleR label) ===\n")
print(final_table, width = 200)

cat("\nLow-confidence clusters (CellTypist majority fraction <70%, need manual/marker review):\n")
print(final_table[!final_table$celltypist_confident, c("cluster", "n_cells", "celltypist_majority_L1",
                                                          "celltypist_majority_frac", "marker_singleR_L1")])

cat("\nAll done, total elapsed:", format(Sys.time() - t0), "\n")
