# Purpose: resolution=0.05-0.4 tested in 01_baseline_coarse_clustering.R all gave 18-40 clusters,
# far above the target of ~6-8 coarse classes. Reuse the SNN graph in the saved object (no rerun of FindNeighbors, saving ~7.7 minutes),
# and continue the sweep with additional lower resolution candidates.

# Data root (original workspace with the rds files and results/) is set by the AGENCRNA_ROOT environment variable; see configs/paths.example.env
PROJECT_ROOT <- Sys.getenv("AGENCRNA_ROOT")
if (!nzchar(PROJECT_ROOT)) stop("Please set the AGENCRNA_ROOT environment variable first")

library(Seurat)
library(dplyr)

set.seed(42)
options(future.globals.maxSize = 4 * 1024^3)

in_path  <- file.path(PROJECT_ROOT, "rerun/02_clisi_theta_select/results/baseline_theta0_coarse_candidates.rds")
out_dir  <- file.path(PROJECT_ROOT, "rerun/02_clisi_theta_select/results")

resolution_candidates <- c(0.005, 0.01, 0.02, 0.03)

t0 <- Sys.time()
cat("Start reading saved object (with SNN graph):", format(t0), "\n")
seurat_obj <- readRDS(in_path)
cat("Reading finished, elapsed:", format(Sys.time() - t0), "\n")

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
write.csv(summary_df, file.path(out_dir, "coarse_resolution_scan_lowres.csv"), row.names = FALSE)

cat("\n=== low-resolution sweep results ===\n")
print(summary_df)

saveRDS(seurat_obj, file.path(out_dir, "baseline_theta0_coarse_candidates.rds"))
cat("\nUpdated:", file.path(out_dir, "baseline_theta0_coarse_candidates.rds"), "\n")

cat("\nAll done, total elapsed:", format(Sys.time() - t0), "\n")
