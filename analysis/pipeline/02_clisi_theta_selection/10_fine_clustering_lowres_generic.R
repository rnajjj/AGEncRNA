# Purpose: the resolution candidates (0.2-1.0) in scripts 08/09 were set too high for B cell/NK cell/Monocyte;
# even the lowest, 0.2, gives 15+ clusters, far more than a biologically reasonable number of subtypes. Reuse the SNN graph in the saved object,
# and add lower resolution candidates (0.02/0.05/0.08/0.1/0.15), without rerunning PCA/Harmony/FindNeighbors.
# Usage: Rscript 10_fine_clustering_lowres_generic.R <lineage_tag> [file_prefix]
# file_prefix is optional and defaults to lineage_tag; the T cell file prefix is "Tcell" (historical naming in script 08, no underscore),
# while the directory name is "T_cell" (with underscore); the two are inconsistent, so this parameter is needed to override.

# Data root (original workspace with the rds files and results/) is set by the AGENCRNA_ROOT environment variable; see configs/paths.example.env
PROJECT_ROOT <- Sys.getenv("AGENCRNA_ROOT")
if (!nzchar(PROJECT_ROOT)) stop("Please set the AGENCRNA_ROOT environment variable first")

library(Seurat)
library(dplyr)

set.seed(42)
options(future.globals.maxSize = 4 * 1024^3)

args <- commandArgs(trailingOnly = TRUE)
lineage_tag <- args[1]
file_prefix <- ifelse(length(args) >= 2, args[2], lineage_tag)

in_path <- paste0(file.path(PROJECT_ROOT, "rerun/02_clisi_theta_select/results/fine_clustering/"), lineage_tag, "/", file_prefix, "_clustered.rds")
out_dir <- paste0(file.path(PROJECT_ROOT, "rerun/02_clisi_theta_select/results/fine_clustering/"), lineage_tag)

resolution_candidates <- c(0.02, 0.05, 0.08, 0.1, 0.15)

t0 <- Sys.time()
cat("=== Major class:", lineage_tag, "supplementary low-resolution sweep ===\n")
cat("Start reading clustered object:", in_path, format(t0), "\n")
seurat_obj <- readRDS(in_path)
cat("Reading finished, elapsed:", format(Sys.time() - t0), ", cells:", ncol(seurat_obj), "\n")

res_summary <- list()
for (res in resolution_candidates) {
  t_res <- Sys.time()
  seurat_obj <- FindClusters(seurat_obj, resolution = res, algorithm = 1)
  col_name <- paste0("RNA_snn_res.", res)
  n_clusters <- length(unique(seurat_obj@meta.data[[col_name]]))
  cat("resolution =", res, " -> ", n_clusters, "clusters, elapsed:", format(Sys.time() - t_res), "\n")
  res_summary[[as.character(res)]] <- data.frame(resolution = res, n_clusters = n_clusters)
}
summary_df <- do.call(rbind, res_summary)
rownames(summary_df) <- NULL
write.csv(summary_df, file.path(out_dir, "resolution_scan_lowres.csv"), row.names = FALSE)
cat("\n=== low-resolution sweep results ===\n")
print(summary_df)

out_rds <- file.path(out_dir, paste0(file_prefix, "_clustered.rds"))
saveRDS(seurat_obj, out_rds)
cat("\nUpdated:", out_rds, "\n")

cat("\nAll done, total elapsed:", format(Sys.time() - t0), "\n")
