# Purpose: Stage 1.5, step 2 - for the 18 clusters already computed (resolution=0.05, theta=0 baseline),
# check expression patterns with classic lineage marker genes (consistent with the Stage 3 plan in plan.log),
# so a human can decide how to merge the 18 clusters into ~6 coarse classes (temporary labels for later cLISI computation, not the final annotation).
#
# Design notes:
# - Reuse the RNA_snn_res.0.05 column (18 clusters) already computed in baseline_theta0_coarse_candidates.rds; no reclustering.
# - Only look at a DotPlot of classic marker genes; no transcriptome-wide FindAllMarkers (not needed for temporary labels, and genome-wide differential expression on 631k cells takes very long).
# - The marker gene list comes from Stage 3 of plan.log: T cells (CD3D/CD3E), B cells (CD19/MS4A1), NK cells (NCAM1/NKG7),
#   monocytes (CD14/FCGR3A), dendritic cells (FCER1A), platelets (PPBP), erythrocytes/hemoglobin (HBB).

# Data root (original workspace with the rds files and results/) is set by the AGENCRNA_ROOT environment variable; see configs/paths.example.env
PROJECT_ROOT <- Sys.getenv("AGENCRNA_ROOT")
if (!nzchar(PROJECT_ROOT)) stop("Please set the AGENCRNA_ROOT environment variable first")

library(Seurat)
library(dplyr)
library(ggplot2)

set.seed(42)

in_path  <- file.path(PROJECT_ROOT, "rerun/02_clisi_theta_select/results/baseline_theta0_coarse_candidates.rds")
out_dir  <- file.path(PROJECT_ROOT, "rerun/02_clisi_theta_select/results")

markers <- c("CD3D", "CD3E", "CD19", "MS4A1", "NCAM1", "NKG7",
             "CD14", "FCGR3A", "FCER1A", "PPBP", "HBB")

t0 <- Sys.time()
cat("Start reading saved object:", format(t0), "\n")
seurat_obj <- readRDS(in_path)
cat("Reading finished, elapsed:", format(Sys.time() - t0), "\n")

Idents(seurat_obj) <- "RNA_snn_res.0.05"
cat("Using RNA_snn_res.0.05 as the cluster labels, number of clusters:", length(unique(Idents(seurat_obj))), "\n")

markers_present <- intersect(markers, rownames(seurat_obj))
markers_missing  <- setdiff(markers, rownames(seurat_obj))
cat("Marker genes present in the object:", paste(markers_present, collapse = ", "), "\n")
if (length(markers_missing) > 0) {
  cat("Marker genes missing (not found in rownames):", paste(markers_missing, collapse = ", "), "\n")
}

# Number of cells per cluster
cluster_sizes <- table(Idents(seurat_obj))
write.csv(as.data.frame(cluster_sizes), file.path(out_dir, "coarse18_cluster_sizes.csv"), row.names = FALSE)
cat("\nCells per cluster saved: coarse18_cluster_sizes.csv\n")

# DotPlot data (mean expression + fraction expressing), exported as a table for manual checking
dp <- DotPlot(seurat_obj, features = markers_present)
dp_data <- dp$data
write.csv(dp_data, file.path(out_dir, "coarse18_marker_dotplot_data.csv"), row.names = FALSE)
cat("DotPlot underlying data saved: coarse18_marker_dotplot_data.csv\n")

p <- dp + RotatedAxis() + ggtitle("18 clusters (res=0.05, theta=0 baseline) x classic lineage markers")
ggsave(file.path(out_dir, "coarse18_marker_dotplot.png"), p, width = 10, height = 8, dpi = 150)
cat("DotPlot figure saved: coarse18_marker_dotplot.png\n")

cat("\nAll done, total elapsed:", format(Sys.time() - t0), "\n")
