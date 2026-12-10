# Supplement: re-run the same small-lineage clustering (parameters and seed identical to script 10, giving the same cluster partition),
# this time also saving the cell count of each sub-cluster, for weighting the actual impact of the contamination signals when interpreting.

# Data root (original workspace with the rds files and results/) is set by the AGENCRNA_ROOT environment variable; see configs/paths.example.env
PROJECT_ROOT <- Sys.getenv("AGENCRNA_ROOT")
if (!nzchar(PROJECT_ROOT)) stop("Please set the AGENCRNA_ROOT environment variable first")

library(Seurat)
library(harmony)
library(dplyr)

set.seed(42)
options(future.globals.maxSize = 4 * 1024^3)

lineages <- list(
  list(tag = "pDC", path = file.path(PROJECT_ROOT, "rerun/05_lineage_subsetting/results/subset_pDC.rds")),
  list(tag = "Platelet", path = file.path(PROJECT_ROOT, "rerun/05_lineage_subsetting/results/subset_Platelet.rds")),
  list(tag = "Progenitor_cell", path = file.path(PROJECT_ROOT, "rerun/05_lineage_subsetting/results/subset_Progenitor_cell.rds")),
  list(tag = "RBC_Erythroid", path = file.path(PROJECT_ROOT, "rerun/05_lineage_subsetting/results/subset_RBC_Erythroid.rds"))
)

all_sizes <- list()
for (lin in lineages) {
  obj <- readRDS(lin$path)
  obj <- FindVariableFeatures(obj, selection.method = "vst", nfeatures = 2000, verbose = FALSE)
  obj <- ScaleData(obj, features = VariableFeatures(obj), verbose = FALSE)
  obj <- RunPCA(obj, features = VariableFeatures(obj), npcs = min(30, ncol(obj) - 1), verbose = FALSE)
  obj <- RunHarmony(obj, group.by.vars = "batch", theta = 0, dims.use = 1:min(30, ncol(obj) - 1), verbose = FALSE)
  obj <- FindNeighbors(obj, reduction = "harmony", dims = 1:min(30, ncol(obj) - 1), k.param = min(30, floor(ncol(obj)/10)), verbose = FALSE)
  obj <- FindClusters(obj, resolution = 0.3, algorithm = 1, verbose = FALSE)
  sizes <- as.data.frame(table(Idents(obj)))
  colnames(sizes) <- c("id", "n_cells")
  sizes$lineage <- lin$tag
  all_sizes[[lin$tag]] <- sizes
  cat(lin$tag, ":\n")
  print(sizes)
}

combined <- do.call(rbind, all_sizes)
write.csv(combined, file.path(PROJECT_ROOT, "rerun/07_fine_annotation/results/small_lineage_cluster_sizes.csv"), row.names = FALSE)
cat("done\n")
