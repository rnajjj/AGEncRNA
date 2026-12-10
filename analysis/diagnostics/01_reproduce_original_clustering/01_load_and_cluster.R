# Purpose: on 20250106harmony.rds.gz (after Harmony integration, before clustering),
# reproduce the clustering once with exactly the parameters used in the paper, as the baseline for later diagnosis of "young-only clusters".
# Parameter source: lines 648-666 of the original high-stringency filtered-data Harmony integration script
#   FindNeighbors(reduction = "harmony", dims = 1:10, k.param = 50)
#   FindClusters(resolution = 1)
#   RunUMAP(reduction = "harmony", dims = 1:10)

# Data root (original workspace with the rds files and results/) is set by the AGENCRNA_ROOT environment variable; see configs/paths.example.env
PROJECT_ROOT <- Sys.getenv("AGENCRNA_ROOT")
if (!nzchar(PROJECT_ROOT)) stop("Please set the AGENCRNA_ROOT environment variable first")

library(Seurat)
library(dplyr)
library(ggplot2)

# Note: R on this machine errors when handling Chinese characters in paths (file connection garbled text),
# so R scripts always access files through <AGENCRNA_ROOT> (an ASCII-path junction pointing to this project folder)
# Note 2: the original .rds.gz file is double gzip-compressed (one layer from saveRDS + an outer gzip layer),
# readRDS only auto-decompresses one layer, so it was decompressed beforehand into a plain .rds file by running gzip -dc twice on the command line
src_path <- file.path(PROJECT_ROOT, "20250106harmony_decompressed.rds")
out_dir  <- file.path(PROJECT_ROOT, "test/01_reproduce_original_clustering/results")
log_dir  <- file.path(PROJECT_ROOT, "test/01_reproduce_original_clustering/logs")

t0 <- Sys.time()
cat("Start reading:", format(t0), "\n")

seurat_obj <- readRDS(src_path)

cat("Read complete, elapsed:", format(Sys.time() - t0), "\n")
cat("Object size (GB):", format(object.size(seurat_obj), units = "GB"), "\n")

# Confirm both the pca and harmony reductions are still present
cat("Existing reductions:", paste(names(seurat_obj@reductions), collapse = ", "), "\n")
if (!"pca" %in% names(seurat_obj@reductions)) {
  warning("pca reduction does not exist! The theta gradient test (stage 03) cannot directly reuse this file; the upstream step needs to be re-checked.")
}

cat("Number of cells:", ncol(seurat_obj), "\n")
cat("meta.data column names:", paste(colnames(seurat_obj@meta.data), collapse = ", "), "\n")

# Reproduce the clustering
seurat_obj <- FindNeighbors(seurat_obj, reduction = "harmony", dims = 1:10, k.param = 50)
seurat_obj <- FindClusters(seurat_obj, resolution = 1)
seurat_obj <- RunUMAP(seurat_obj, reduction = "harmony", dims = 1:10)

cat("Clustering complete, number of clusters:", length(unique(Idents(seurat_obj))), "\n")
print(table(Idents(seurat_obj)))

# Save the reproduced object for stages 02/03 to read directly, avoiding re-reading the 5.6GB original file
saveRDS(seurat_obj, file = file.path(out_dir, "reproduced_clustered_obj.rds"))

# Save basic UMAP plots (colored by cluster, batch, and age group) for quick visual inspection
p1 <- DimPlot(seurat_obj, reduction = "umap", label = TRUE, pt.size = 0.3) + ggtitle("Clusters")
ggsave(file.path(out_dir, "umap_by_cluster.png"), p1, width = 9, height = 7, dpi = 300)

if ("batch" %in% colnames(seurat_obj@meta.data)) {
  p2 <- DimPlot(seurat_obj, reduction = "umap", group.by = "batch", pt.size = 0.3) + ggtitle("Batch")
  ggsave(file.path(out_dir, "umap_by_batch.png"), p2, width = 9, height = 7, dpi = 300)
}

if ("age" %in% colnames(seurat_obj@meta.data)) {
  seurat_obj$age_numeric <- suppressWarnings(as.numeric(as.character(seurat_obj$age)))
  p3 <- FeaturePlot(seurat_obj, features = "age_numeric", pt.size = 0.3) + ggtitle("Age (numeric)")
  ggsave(file.path(out_dir, "umap_by_age.png"), p3, width = 9, height = 7, dpi = 300)
}

if ("agegroup" %in% colnames(seurat_obj@meta.data)) {
  p4 <- DimPlot(seurat_obj, reduction = "umap", group.by = "agegroup", pt.size = 0.3) + ggtitle("Age group")
  ggsave(file.path(out_dir, "umap_by_agegroup.png"), p4, width = 9, height = 7, dpi = 300)
}

# Composition of each cluster by agegroup, used to visually pick out "young-only cluster" candidates by hand
if ("agegroup" %in% colnames(seurat_obj@meta.data)) {
  comp_table <- seurat_obj@meta.data %>%
    count(seurat_clusters, agegroup) %>%
    group_by(seurat_clusters) %>%
    mutate(pct = n / sum(n) * 100) %>%
    ungroup()
  write.csv(comp_table, file.path(out_dir, "cluster_by_agegroup_composition.csv"), row.names = FALSE)
}

cat("All done, total elapsed:", format(Sys.time() - t0), "\n")
