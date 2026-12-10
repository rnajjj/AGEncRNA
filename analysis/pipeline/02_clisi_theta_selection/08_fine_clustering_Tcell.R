# Purpose: recluster the T cell major-class subset (337341 cells) on its own, paving the way for fine annotation (CD4/CD8/naive/effector and other subtypes).
# Corresponds to Stage 5 of plan.log; these results are also the source of the Sub_cell_type labels still owed from Stage 1.5, step 2.
#
# Design notes:
# - Do not reuse the global PCA/Harmony embedding; within the major class, redo FindVariableFeatures→ScaleData→RunPCA→RunHarmony,
#   because the global HVGs were chosen to separate major-class differences such as T/B/NK/Mono, and may not capture fine-grained differences within T cells such as CD4/CD8/naive/effector.
# - RunHarmony uses group.by.vars="batch", theta=0, consistent with the baseline used for the Stage 1.5 coarse classification (see 01_theta_grid_test.R).
# - FindNeighbors k.param=50, continuing the parameter choice used throughout the pipeline.
# - Sweep a round of candidate resolutions first, as in scripts 03/04; after the sweep, manually pick a reasonable resolution for the subsequent marker/SingleR annotation.

# Data root (original workspace with the rds files and results/) is set by the AGENCRNA_ROOT environment variable; see configs/paths.example.env
PROJECT_ROOT <- Sys.getenv("AGENCRNA_ROOT")
if (!nzchar(PROJECT_ROOT)) stop("Please set the AGENCRNA_ROOT environment variable first")

library(Seurat)
library(harmony)
library(dplyr)

set.seed(42)
options(future.globals.maxSize = 4 * 1024^3)

in_path  <- file.path(PROJECT_ROOT, "rerun/02_clisi_theta_select/results/lineage_subsets/subset_T_cell.rds")
out_dir  <- file.path(PROJECT_ROOT, "rerun/02_clisi_theta_select/results/fine_clustering/T_cell")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

resolution_candidates <- c(0.2, 0.4, 0.6, 0.8, 1.0)

t0 <- Sys.time()
cat("Start reading T cell subset:", format(t0), "\n")
seurat_obj <- readRDS(in_path)
cat("Reading finished, elapsed:", format(Sys.time() - t0), ", cells:", ncol(seurat_obj), "\n")

cat("\nStart FindVariableFeatures...\n")
t_step <- Sys.time()
seurat_obj <- FindVariableFeatures(seurat_obj, selection.method = "vst", nfeatures = 2000)
cat("Done, elapsed:", format(Sys.time() - t_step), "\n")

cat("\nStart ScaleData...\n")
t_step <- Sys.time()
seurat_obj <- ScaleData(seurat_obj, features = VariableFeatures(seurat_obj))
cat("Done, elapsed:", format(Sys.time() - t_step), "\n")

cat("\nStart RunPCA(npcs=30)...\n")
t_step <- Sys.time()
seurat_obj <- RunPCA(seurat_obj, features = VariableFeatures(seurat_obj), npcs = 30)
cat("Done, elapsed:", format(Sys.time() - t_step), "\n")

cat("\nStart RunHarmony(group.by.vars=batch, theta=0)...\n")
t_step <- Sys.time()
seurat_obj <- RunHarmony(seurat_obj, group.by.vars = "batch", theta = 0, dims.use = 1:30)
cat("Done, elapsed:", format(Sys.time() - t_step), "\n")

cat("\nStart FindNeighbors(reduction=harmony, dims=1:30, k.param=50)...\n")
t_step <- Sys.time()
seurat_obj <- FindNeighbors(seurat_obj, reduction = "harmony", dims = 1:30, k.param = 50)
cat("Done, elapsed:", format(Sys.time() - t_step), "\n")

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
write.csv(summary_df, file.path(out_dir, "resolution_scan.csv"), row.names = FALSE)
cat("\n=== resolution sweep results ===\n")
print(summary_df)

cat("\nStart RunUMAP...\n")
t_step <- Sys.time()
seurat_obj <- RunUMAP(seurat_obj, reduction = "harmony", dims = 1:30)
cat("Done, elapsed:", format(Sys.time() - t_step), "\n")

saveRDS(seurat_obj, file.path(out_dir, "Tcell_clustered.rds"))
cat("\nSaved:", file.path(out_dir, "Tcell_clustered.rds"), "\n")

cat("\nAll done, total elapsed:", format(Sys.time() - t0), "\n")
