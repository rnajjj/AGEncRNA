# Stage 6 step 1: for the fine-clustering result selected for each of the 4 major lineages, take the cluster-level majority vote of
# per-cell CellTypist L3 (71 labels) predictions. Reuses the per-cell L1/L2/L3 predictions already produced under rerun/celltypist_test/ (same baseline
# object, barcodes fully identical), so the CellTypist model does not need to be re-run.
#
# Selected resolution (confirmed with the user, 2026-08-20):
#   T_cell: res=0.05 (14 clusters, keeping the granularity validated in the Stage 5 dry-run)
#   Monocyte: res=0.02 (6 clusters, matching the ~5-6 monocyte subtypes known in AIFI L3)
#   NK_cell: res=0.05 (7 clusters, subset unchanged, directly reusing the Stage 1.5 dry-run clustering result)
#   B_cell: res=0.05 (7 clusters, subset unchanged, directly reusing the Stage 1.5 dry-run clustering result)

# Data root (original workspace with the rds files and results/) is set by the AGENCRNA_ROOT environment variable; see configs/paths.example.env
PROJECT_ROOT <- Sys.getenv("AGENCRNA_ROOT")
if (!nzchar(PROJECT_ROOT)) stop("Please set the AGENCRNA_ROOT environment variable first")

library(Seurat)
library(dplyr)

t0 <- Sys.time()

lineages <- list(
  list(tag = "T_cell", path = file.path(PROJECT_ROOT, "rerun/06_fine_clustering/results/T_cell/T_cell_clustered.rds"), res = "0.05"),
  list(tag = "Monocyte", path = file.path(PROJECT_ROOT, "rerun/06_fine_clustering/results/Monocyte/Monocyte_clustered.rds"), res = "0.02"),
  list(tag = "NK_cell", path = file.path(PROJECT_ROOT, "rerun/02_clisi_theta_select/results/fine_clustering/NK_cell/NK_cell_clustered.rds"), res = "0.05"),
  list(tag = "B_cell", path = file.path(PROJECT_ROOT, "rerun/02_clisi_theta_select/results/fine_clustering/B_cell/B_cell_clustered.rds"), res = "0.05")
)

cat("Reading CellTypist per-cell predictions (reusing rerun/celltypist_test/ results)...\n")
ct_pred <- read.csv(file.path(PROJECT_ROOT, "rerun/celltypist_test/results/celltypist_predictions_per_cell.csv"), row.names = 1)
ct_pred$barcode <- rownames(ct_pred)
cat("CellTypist predicted cell count:", nrow(ct_pred), "\n\n")

out_dir <- file.path(PROJECT_ROOT, "rerun/07_fine_annotation/results")
all_summaries <- list()

for (lin in lineages) {
  t1 <- Sys.time()
  cat("============================================================\n")
  cat("Major lineage:", lin$tag, "\n")
  obj <- readRDS(lin$path)
  res_col <- paste0("RNA_snn_res.", lin$res)
  cluster_meta <- data.frame(
    barcode = rownames(obj@meta.data),
    cluster = obj@meta.data[[res_col]]
  )
  cat("Cell count:", nrow(cluster_meta), ", cluster count:", length(unique(cluster_meta$cluster)), "\n")
  rm(obj); gc()

  merged <- merge(cluster_meta, ct_pred[, c("barcode", "celltypist_L3", "celltypist_L3_conf",
                                             "celltypist_L2", "celltypist_L1")], by = "barcode")
  cat("Cell count after merging:", nrow(merged), "\n")

  cluster_summary <- merged %>%
    group_by(cluster) %>%
    summarise(
      n_cells = n(),
      celltypist_majority_L3 = names(sort(table(celltypist_L3), decreasing = TRUE))[1],
      celltypist_majority_L3_frac = max(table(celltypist_L3)) / n(),
      celltypist_majority_L2 = names(sort(table(celltypist_L2), decreasing = TRUE))[1],
      celltypist_majority_L2_frac = max(table(celltypist_L2)) / n(),
      celltypist_L3_mean_conf = mean(celltypist_L3_conf),
      .groups = "drop"
    ) %>%
    arrange(as.numeric(as.character(cluster)))
  cluster_summary$lineage <- lin$tag
  cluster_summary$confident <- cluster_summary$celltypist_majority_L3_frac >= 0.70

  write.csv(cluster_summary, file.path(out_dir, paste0(lin$tag, "_L3_majority_vote.csv")), row.names = FALSE)
  print(as.data.frame(cluster_summary), row.names = FALSE)
  all_summaries[[lin$tag]] <- cluster_summary

  cat("Elapsed for this lineage:", format(Sys.time() - t1), "\n\n")
}

combined <- do.call(rbind, all_summaries)
write.csv(combined, file.path(out_dir, "all_lineages_L3_majority_vote.csv"), row.names = FALSE)

cat("\nLow-confidence clusters (majority share <70%,", sum(!combined$confident), "in total, need marker/SingleR review):\n")
print(combined[!combined$confident, c("lineage", "cluster", "n_cells", "celltypist_majority_L3", "celltypist_majority_L3_frac", "celltypist_L3_mean_conf")])

cat("\nAll done, total elapsed:", format(Sys.time() - t0), "\n")
