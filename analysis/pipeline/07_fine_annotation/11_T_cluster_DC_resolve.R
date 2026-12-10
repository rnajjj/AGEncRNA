# Check whether T bucket clusters 8/10/11/12 (the 22,065 cells already reassigned to Monocyte) are actually cDC1/cDC2/pDC
# rather than ordinary monocytes. AddModuleScore already found clusters 8/11 -> cDC2 top score, cluster 12 -> cDC1 top score, cluster 10 -> pDC top score,
# which contradicts CellTypist L2 (all called CD14 monocyte, 70.6%-99.5%); to be adjudicated jointly by CellTypist L3 (the paper's original 71-class
# expert standard) + independent marker DotPlot.

# Data root (original workspace with the rds files and results/) is set by the AGENCRNA_ROOT environment variable; see configs/paths.example.env
PROJECT_ROOT <- Sys.getenv("AGENCRNA_ROOT")
if (!nzchar(PROJECT_ROOT)) stop("Please set the AGENCRNA_ROOT environment variable first")

library(Seurat)
library(dplyr)

t0 <- Sys.time()

ct_pred <- read.csv(file.path(PROJECT_ROOT, "rerun/celltypist_test/results/celltypist_predictions_per_cell.csv"), row.names = 1)
ct_pred$barcode <- rownames(ct_pred)

cat("Reading T_cell_clustered.rds...\n")
t_obj <- readRDS(file.path(PROJECT_ROOT, "rerun/06_fine_clustering/results/T_cell/T_cell_clustered.rds"))
Idents(t_obj) <- "RNA_snn_res.0.05"
target_clusters <- c("8", "10", "11", "12")
sub_obj <- subset(t_obj, idents = target_clusters)
cat("Total cells in target clusters:", ncol(sub_obj), "\n")
rm(t_obj); gc()

meta <- data.frame(barcode = colnames(sub_obj), cluster = as.character(Idents(sub_obj)))
meta <- merge(meta, ct_pred[, c("barcode", "celltypist_L3")], by = "barcode")

cat("\n============================================================\n")
cat("=== CellTypist L3 (paper's original 71 classes) label distribution per cluster (top 8) ===\n")
for (cl in target_clusters) {
  sub <- meta[meta$cluster == cl, ]
  dist <- round(100 * sort(table(sub$celltypist_L3), decreasing = TRUE) / nrow(sub), 1)
  cat("\nCluster", cl, "(n=", nrow(sub), "):\n")
  print(head(dist, 8))
}

## Marker DotPlot verification
markers <- c("XCR1", "CLEC9A", "BATF3",           # cDC1
             "CD1C", "CLEC10A", "FCER1A",         # cDC2
             "CLEC4C", "LILRA4", "IL3RA", "TCF4", # pDC
             "CD14", "LYZ", "S100A8", "FCGR3A")   # monocyte controls

markers_present <- intersect(markers, rownames(sub_obj))
dp <- DotPlot(sub_obj, features = markers_present, group.by = "RNA_snn_res.0.05")
write.csv(dp$data, file.path(PROJECT_ROOT, "rerun/07_fine_annotation/results/T_cluster_8_10_11_12_DC_dotplot.csv"), row.names = FALSE)

cat("\n============================================================\n")
cat("=== Marker expression proportion per cluster (pct.exp%) ===\n")
wide <- reshape(dp$data[, c("id", "features.plot", "pct.exp")], idvar = "id", timevar = "features.plot", direction = "wide")
colnames(wide) <- gsub("^pct\\.exp\\.", "", colnames(wide))
print(wide, row.names = FALSE)

cat("\nAll done, total elapsed:", format(Sys.time() - t0), "\n")
