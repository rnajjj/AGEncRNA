# Purpose: use an expanded marker panel (the original 7 plus CD8A/KLRD1/HBM, per Gong et al. 2025
# Extended Data Fig 2d) to recheck every cluster in the fine clustering results of the 4 major classes, to determine:
# (1) whether the previously suspected contaminating clusters (CD4T-like clusters in the NK subset, erythrocyte-like clusters in the B/NK subsets) still hold up with stricter markers
#     (KLRD1 instead of NCAM1, HBM instead of HBB, CD8A added);
# (2) systematically check whether each cluster highly expresses several different lineage markers at once (the doublet rule of Gong et al. 2025).
#
# Method: use DotPlot directly to get mean expression + expressing fraction (pct.1), without rerunning clustering/differential expression,
# reusing the existing fine_clustering results, which is fast.

# Data root (original workspace with the rds files and results/) is set by the AGENCRNA_ROOT environment variable; see configs/paths.example.env
PROJECT_ROOT <- Sys.getenv("AGENCRNA_ROOT")
if (!nzchar(PROJECT_ROOT)) stop("Please set the AGENCRNA_ROOT environment variable first")

library(Seurat)
library(dplyr)

set.seed(42)

markers <- c("CD3D", "CD3E", "CD8A",           # T
             "CD19", "MS4A1", "CD79A",          # B
             "KLRD1", "NCAM1", "NKG7",          # NK
             "CD14", "FCGR3A", "ITGAX", "CST3", # Monocyte/DC
             "FCER1A",                           # DC
             "PPBP",                             # Platelet
             "HBB", "HBM",                       # RBC
             "CD34")                             # progenitor

lineages <- list(
  list(tag = "T_cell",  prefix = "Tcell",    res = "0.05"),
  list(tag = "Monocyte", prefix = "Monocyte", res = "0.02"),
  list(tag = "NK_cell",  prefix = "NK_cell",  res = "0.05"),
  list(tag = "B_cell",   prefix = "B_cell",   res = "0.05")
)

out_dir <- file.path(PROJECT_ROOT, "rerun/02_clisi_theta_select/results/marker_recheck")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

all_results <- list()

for (lin in lineages) {
  cat("\n============================================================\n")
  cat("Major class:", lin$tag, "\n")
  t0 <- Sys.time()
  in_path <- paste0(file.path(PROJECT_ROOT, "rerun/02_clisi_theta_select/results/fine_clustering/"), lin$tag, "/", lin$prefix, "_clustered.rds")
  seurat_obj <- readRDS(in_path)
  cat("Reading finished, elapsed:", format(Sys.time() - t0), "\n")

  res_col <- paste0("RNA_snn_res.", lin$res)
  Idents(seurat_obj) <- res_col
  cat("Using", res_col, ", number of clusters:", length(unique(Idents(seurat_obj))), "\n")

  markers_present <- intersect(markers, rownames(seurat_obj))
  markers_missing <- setdiff(markers, rownames(seurat_obj))
  if (length(markers_missing) > 0) cat("Missing genes:", paste(markers_missing, collapse=", "), "\n")

  dp <- DotPlot(seurat_obj, features = markers_present)
  dp_data <- dp$data
  dp_data$lineage <- lin$tag
  write.csv(dp_data, file.path(out_dir, paste0(lin$tag, "_expanded_marker_dotplot.csv")), row.names = FALSE)
  all_results[[lin$tag]] <- dp_data

  # For each cluster: which markers have pct.exp > 20% (called "positive"), for the systematic check of multi-lineage co-expression
  cluster_sizes <- table(Idents(seurat_obj))
  cat("\n=== Marker positivity per cluster (genes with pct.exp > 20%) ===\n")
  for (cl in levels(Idents(seurat_obj))) {
    sub <- dp_data[dp_data$id == cl, ]
    positive <- sub$features.plot[sub$pct.exp > 20]
    cat("cluster", cl, "(", cluster_sizes[cl], "cells): ", paste(positive, collapse=", "), "\n")
  }

  rm(seurat_obj)
  gc()
  cat("Elapsed for this major class:", format(Sys.time() - t0), "\n")
}

combined <- do.call(rbind, all_results)
write.csv(combined, file.path(out_dir, "all_lineages_expanded_marker_dotplot.csv"), row.names = FALSE)
cat("\nAll done, results saved to:", out_dir, "\n")
