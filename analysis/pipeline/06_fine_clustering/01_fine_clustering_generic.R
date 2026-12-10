# Stage 5: within-lineage re-clustering. Re-run only for T cell/Monocyte (cell composition changed due to the Stage 3 reassignment),
# the NK cell/B cell subsets are identical to the Stage 1.5 dry-run (barcodes 100% the same, verified), so its results are reused directly, not re-run.
# The resolution candidate range merges the experience of the dry-run's two rounds ("scan 0.2-1.0 first, then add 0.02-0.15"), scanning the low+mid ranges in one pass,
# to avoid running a round with too-high defaults first and then going back to add scans, as before.
#
# Usage: Rscript 01_fine_clustering_generic.R <lineage_tag>
#   Example: Rscript 01_fine_clustering_generic.R T_cell
#      Rscript 01_fine_clustering_generic.R Monocyte

# Data root (original workspace with the rds files and results/) is set by the AGENCRNA_ROOT environment variable; see configs/paths.example.env
PROJECT_ROOT <- Sys.getenv("AGENCRNA_ROOT")
if (!nzchar(PROJECT_ROOT)) stop("Please set the AGENCRNA_ROOT environment variable first")

library(Seurat)
library(harmony)
library(dplyr)

set.seed(42)
options(future.globals.maxSize = 4 * 1024^3)

args <- commandArgs(trailingOnly = TRUE)
lineage_tag <- args[1]

in_path  <- paste0(file.path(PROJECT_ROOT, "rerun/05_lineage_subsetting/results/subset_"), lineage_tag, ".rds")
out_dir  <- paste0(file.path(PROJECT_ROOT, "rerun/06_fine_clustering/results/"), lineage_tag)
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

resolution_candidates <- c(0.02, 0.05, 0.08, 0.1, 0.15, 0.2, 0.4, 0.6, 0.8, 1.0)

t0 <- Sys.time()
cat("=== Major lineage:", lineage_tag, "===\n")
cat("Start reading subset:", in_path, format(t0), "\n")
seurat_obj <- readRDS(in_path)
cat("Read complete, elapsed:", format(Sys.time() - t0), ", cells:", ncol(seurat_obj), "\n")

cat("\nStarting FindVariableFeatures...\n")
t_step <- Sys.time()
seurat_obj <- FindVariableFeatures(seurat_obj, selection.method = "vst", nfeatures = 2000)
cat("Done, elapsed:", format(Sys.time() - t_step), "\n")

cat("\nStarting ScaleData...\n")
t_step <- Sys.time()
seurat_obj <- ScaleData(seurat_obj, features = VariableFeatures(seurat_obj))
cat("Done, elapsed:", format(Sys.time() - t_step), "\n")

cat("\nStarting RunPCA(npcs=30)...\n")
t_step <- Sys.time()
seurat_obj <- RunPCA(seurat_obj, features = VariableFeatures(seurat_obj), npcs = 30)
cat("Done, elapsed:", format(Sys.time() - t_step), "\n")

cat("\nStarting RunHarmony(group.by.vars=batch, theta=0)...\n")
t_step <- Sys.time()
seurat_obj <- RunHarmony(seurat_obj, group.by.vars = "batch", theta = 0, dims.use = 1:30)
cat("Done, elapsed:", format(Sys.time() - t_step), "\n")

cat("\nStarting FindNeighbors(reduction=harmony, dims=1:30, k.param=50)...\n")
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
cat("\n=== resolution scan results ===\n")
print(summary_df)

cat("\nStarting RunUMAP...\n")
t_step <- Sys.time()
seurat_obj <- RunUMAP(seurat_obj, reduction = "harmony", dims = 1:30)
cat("Done, elapsed:", format(Sys.time() - t_step), "\n")

out_rds <- file.path(out_dir, paste0(lineage_tag, "_clustered.rds"))
saveRDS(seurat_obj, out_rds)
cat("\nSaved:", out_rds, "\n")

cat("\nAll done, total elapsed:", format(Sys.time() - t0), "\n")
