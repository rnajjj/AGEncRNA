# Purpose: Stage 1.5, step 2, part 1 - coarse-resolution clustering on the baseline space (theta=0),
# targeting ~6-8 clusters, to be labeled with marker genes later as coarse labels (also serving as the reference labels for a cLISI warm-up).
#
# Design notes:
# - Reuse the embedding_theta0_dims30.rds (30 dims) saved in the 01_theta_grid stage; do not rerun RunHarmony, saving ~7 minutes.
# - Run FindNeighbors once (the expensive step), then run FindClusters for several low-resolution candidates (cheap, reusing the same neighbor graph),
#   so one sweep finds the resolution giving a cluster count closest to 6-8, avoiding repeated FindNeighbors runs.
# - k.param=50 continues the parameter used when reproducing the original clustering in stage 01, keeping the method consistent.

# Data root (original workspace with the rds files and results/) is set by the AGENCRNA_ROOT environment variable; see configs/paths.example.env
PROJECT_ROOT <- Sys.getenv("AGENCRNA_ROOT")
if (!nzchar(PROJECT_ROOT)) stop("Please set the AGENCRNA_ROOT environment variable first")

library(Seurat)
library(dplyr)

set.seed(42)
options(future.globals.maxSize = 4 * 1024^3)  # 30-dim neighbor computation transfers objects above the default 500MB limit via future parallel; raised to 4GB

obj_path <- file.path(PROJECT_ROOT, "20250106harmony_decompressed.rds")
emb_path <- file.path(PROJECT_ROOT, "rerun/01_theta_grid/results/embedding_theta0_dims30.rds")
out_dir  <- file.path(PROJECT_ROOT, "rerun/02_clisi_theta_select/results")

resolution_candidates <- c(0.05, 0.1, 0.15, 0.2, 0.3, 0.4)

t0 <- Sys.time()
cat("Start reading Seurat object:", format(t0), "\n")
seurat_obj <- readRDS(obj_path)
cat("Reading finished, elapsed:", format(Sys.time() - t0), "\n")

cat("Reading theta0 (30 dims) embedding:", emb_path, "\n")
emb_theta0 <- readRDS(emb_path)
stopifnot(identical(rownames(emb_theta0), colnames(seurat_obj)))

seurat_obj[["harmony_theta0_baseline"]] <- CreateDimReducObject(
  embeddings = emb_theta0,
  key = "thetabase_",
  assay = DefaultAssay(seurat_obj)
)

cat("\nStart FindNeighbors(reduction=harmony_theta0_baseline, dims=1:30, k.param=50)\n")
t_nn <- Sys.time()
seurat_obj <- FindNeighbors(seurat_obj, reduction = "harmony_theta0_baseline", dims = 1:30, k.param = 50)
cat("FindNeighbors finished, elapsed:", format(Sys.time() - t_nn), "\n")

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
write.csv(summary_df, file.path(out_dir, "coarse_resolution_scan.csv"), row.names = FALSE)

cat("\n=== resolution sweep results ===\n")
print(summary_df)

saveRDS(seurat_obj, file.path(out_dir, "baseline_theta0_coarse_candidates.rds"))
cat("\nSaved:", file.path(out_dir, "baseline_theta0_coarse_candidates.rds"), "\n")

cat("\nAll done, total elapsed:", format(Sys.time() - t0), "\n")
