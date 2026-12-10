# Purpose: verify whether the earlier reassign plan based on the CellTypist L2 majority vote (T bucket clusters 1/8/10/11/12, NK bucket clusters 0/3/5/6)
# ignored the biological possibility of "cytotoxic CD8 T cells/NKT cells" (a key challenge raised by the user on 2026-08-20).
#
# Issue: classic NK markers such as GNLY/NKG7/GZMB/KLRD1 overlap heavily with highly cytotoxic CD8 T cells/NKT cells,
# so CellTypist may misclassify such T cells as NK. The earlier reassign plan only looked at the CellTypist majority vote and did not check
# CD3D/CD3E/CD3G/TRBC1/TRBC2 (gold-standard T cell identity markers, not expressed by NK cells); it also treated "more than half" as a
# binary threshold without reporting the full proportion distribution, so truly existing NKT intermediate states may have been forced into a wrong either/or call.
#
# Method:
# 1. For the 9 "contaminated" clusters, take the expression proportion (pct.exp) of CD3D/CD3E/CD3G/TRBC1/TRBC2 (T identity) + NCAM1/KLRD1/NKG7/GNLY/FCGR3A (NK/
#    cytotoxicity) + CD8A (cytotoxic CD8 background), to decide whether each cluster is "true NK (CD3-)",
#    "cytotoxic CD8 T (CD3+, TRBC+)" or "NKT-like (CD3+ and NK marker+)".
# 2. Output the full CellTypist L2 label distribution of each cluster (not collapsed to a single threshold), to see whether it is a "55/45 mixture" or a "90/10 misclassification".

# Data root (original workspace with the rds files and results/) is set by the AGENCRNA_ROOT environment variable; see configs/paths.example.env
PROJECT_ROOT <- Sys.getenv("AGENCRNA_ROOT")
if (!nzchar(PROJECT_ROOT)) stop("Please set the AGENCRNA_ROOT environment variable first")

library(Seurat)
library(dplyr)

t0 <- Sys.time()

t_markers  <- c("CD3D", "CD3E", "CD3G", "TRBC1", "TRBC2", "CD8A")
nk_markers <- c("NCAM1", "KLRD1", "NKG7", "GNLY", "FCGR3A", "GZMB")

targets <- list(
  list(bucket = "T_cell",  path = file.path(PROJECT_ROOT, "rerun/06_fine_clustering/results/T_cell/T_cell_clustered.rds"),
       res_col = "RNA_snn_res.0.05", clusters = c("1", "8", "10", "11", "12")),
  list(bucket = "NK_cell", path = file.path(PROJECT_ROOT, "rerun/02_clisi_theta_select/results/fine_clustering/NK_cell/NK_cell_clustered.rds"),
       res_col = "RNA_snn_res.0.05", clusters = c("0", "3", "5", "6"))
)

ct_pred <- read.csv(file.path(PROJECT_ROOT, "rerun/celltypist_test/results/celltypist_predictions_per_cell.csv"), row.names = 1)
ct_pred$barcode <- rownames(ct_pred)

out_dir <- file.path(PROJECT_ROOT, "rerun/07_fine_annotation/results")
all_dotplot <- list()
all_labeldist <- list()

for (tg in targets) {
  cat("============================================================\n")
  cat("Major lineage:", tg$bucket, "\n")
  obj <- readRDS(tg$path)
  Idents(obj) <- tg$res_col
  obj_sub <- subset(obj, idents = tg$clusters)
  cat("Subset cell count:", ncol(obj_sub), "\n")

  # DotPlot: joint expression proportion of T markers + NK markers
  markers_present <- intersect(c(t_markers, nk_markers), rownames(obj_sub))
  dp <- DotPlot(obj_sub, features = markers_present, group.by = tg$res_col)
  dp$data$bucket <- tg$bucket
  write.csv(dp$data, file.path(out_dir, paste0(tg$bucket, "_NKT_marker_dotplot.csv")), row.names = FALSE)
  all_dotplot[[tg$bucket]] <- dp$data

  cat("\n--- T marker vs NK marker expression proportion per cluster (pct.exp%) ---\n")
  wide <- reshape(dp$data[, c("id", "features.plot", "pct.exp")],
                   idvar = "id", timevar = "features.plot", direction = "wide")
  colnames(wide) <- gsub("^pct\\.exp\\.", "", colnames(wide))
  print(wide, row.names = FALSE)

  # Full CellTypist L2 label distribution (not collapsed to a single threshold), grouped by cluster
  barcode_cluster <- data.frame(barcode = colnames(obj_sub), cluster = as.character(obj_sub@meta.data[[tg$res_col]]))
  merged <- merge(barcode_cluster, ct_pred[, c("barcode", "celltypist_L2")], by = "barcode")
  cat("\n--- Full CellTypist L2 label distribution per cluster (top 5) ---\n")
  for (cl in tg$clusters) {
    sub <- merged[merged$cluster == cl, ]
    dist <- round(100 * table(sub$celltypist_L2) / nrow(sub), 1)
    dist <- sort(dist, decreasing = TRUE)
    cat("Cluster", cl, "(n=", nrow(sub), "):", paste(paste0(names(dist)[1:min(5,length(dist))], "=", dist[1:min(5,length(dist))], "%"), collapse=", "), "\n")
    all_labeldist[[paste(tg$bucket, cl)]] <- data.frame(bucket = tg$bucket, cluster = cl, n_cells = nrow(sub),
                                                          label = names(dist), pct = as.numeric(dist))
  }
  rm(obj, obj_sub); gc()
  cat("\n")
}

labeldist_df <- do.call(rbind, all_labeldist)
write.csv(labeldist_df, file.path(out_dir, "NKT_clusters_full_L2_distribution.csv"), row.names = FALSE)

cat("\nAll done, total elapsed:", format(Sys.time() - t0), "\n")
