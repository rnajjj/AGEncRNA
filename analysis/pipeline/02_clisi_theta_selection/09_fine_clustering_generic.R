# Generic fine-clustering script, with logic identical to 08_fine_clustering_Tcell.R;
# the major-class name is given as a command-line argument, so it can be reused for Monocyte/NK cell/B cell, avoiding three copy-pasted, nearly identical scripts.
# Usage: Rscript 09_fine_clustering_generic.R <lineage_tag> <subset_file_suffix>
#   Example: Rscript 09_fine_clustering_generic.R Monocyte Monocyte
#      Rscript 09_fine_clustering_generic.R NK_cell NK_cell
#      Rscript 09_fine_clustering_generic.R B_cell B_cell

# Data root (original workspace with the rds files and results/) is set by the AGENCRNA_ROOT environment variable; see configs/paths.example.env
PROJECT_ROOT <- Sys.getenv("AGENCRNA_ROOT")
if (!nzchar(PROJECT_ROOT)) stop("Please set the AGENCRNA_ROOT environment variable first")

library(Seurat)
library(harmony)
library(dplyr)

set.seed(42)
options(future.globals.maxSize = 4 * 1024^3)

args <- commandArgs(trailingOnly = TRUE)
lineage_tag <- args[1]        # used for output directory/file names, e.g. "Monocyte"
subset_suffix <- args[2]      # corresponds to the subset_<suffix>.rds file name

in_path  <- paste0(file.path(PROJECT_ROOT, "rerun/02_clisi_theta_select/results/lineage_subsets/subset_"), subset_suffix, ".rds")
out_dir  <- paste0(file.path(PROJECT_ROOT, "rerun/02_clisi_theta_select/results/fine_clustering/"), lineage_tag)
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

resolution_candidates <- c(0.2, 0.4, 0.6, 0.8, 1.0)

t0 <- Sys.time()
cat("=== Major class:", lineage_tag, "===\n")
cat("Start reading subset:", in_path, format(t0), "\n")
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

out_rds <- file.path(out_dir, paste0(lineage_tag, "_clustered.rds"))
saveRDS(seurat_obj, out_rds)
cat("\nSaved:", out_rds, "\n")

cat("\nAll done, total elapsed:", format(Sys.time() - t0), "\n")
