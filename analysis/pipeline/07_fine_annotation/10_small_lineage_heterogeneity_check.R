# Step 4 (part 2): strict internal heterogeneity/
# contamination check of the four small lineages pDC/Platelet/Progenitor cell/RBC-Erythroid (the user required a strict standard, leaving nothing for reviewers to pick at). These four lineages were never fine-clustered before,
# so the full cross-lineage marker panel is used directly to check for masked contamination/heterogeneous subpopulations.
#
# Method: for each small-lineage subset, run the standard clustering workflow on its own (FindVariableFeatures->ScaleData->RunPCA->
# RunHarmony theta=0->FindNeighbors->FindClusters->DotPlot of cross-lineage markers), without reusing the global embedding,
# because the global embedding is optimized to separate major lineages and may not resolve subtle heterogeneity within a small lineage.

# Data root (original workspace with the rds files and results/) is set by the AGENCRNA_ROOT environment variable; see configs/paths.example.env
PROJECT_ROOT <- Sys.getenv("AGENCRNA_ROOT")
if (!nzchar(PROJECT_ROOT)) stop("Please set the AGENCRNA_ROOT environment variable first")

library(Seurat)
library(harmony)
library(dplyr)

set.seed(42)
options(future.globals.maxSize = 4 * 1024^3)

t0 <- Sys.time()

marker_panel <- c(
  # own core markers
  "CLEC4C", "LILRA4", "IL3RA", "TCF4",     # pDC
  "PPBP", "PF4", "ITGA2B",                  # Platelet
  "CD34", "KIT",                            # Progenitor
  "HBB", "HBM",                             # RBC/Erythroid
  # cross-lineage contamination check
  "CD3D", "CD3E",                           # T
  "MS4A1", "CD79A",                         # B
  "KLRD1", "NKG7",                          # NK
  "CD14", "FCGR3A",                         # Monocyte
  "CD1C", "CLEC9A"                          # cDC
)

lineages <- list(
  list(tag = "pDC", path = file.path(PROJECT_ROOT, "rerun/05_lineage_subsetting/results/subset_pDC.rds")),
  list(tag = "Platelet", path = file.path(PROJECT_ROOT, "rerun/05_lineage_subsetting/results/subset_Platelet.rds")),
  list(tag = "Progenitor_cell", path = file.path(PROJECT_ROOT, "rerun/05_lineage_subsetting/results/subset_Progenitor_cell.rds")),
  list(tag = "RBC_Erythroid", path = file.path(PROJECT_ROOT, "rerun/05_lineage_subsetting/results/subset_RBC_Erythroid.rds"))
)

out_dir <- file.path(PROJECT_ROOT, "rerun/07_fine_annotation/results")
all_results <- list()

for (lin in lineages) {
  cat("============================================================\n")
  cat("Small lineage:", lin$tag, "\n")
  t1 <- Sys.time()
  obj <- readRDS(lin$path)
  cat("Cell count:", ncol(obj), "\n")

  obj <- FindVariableFeatures(obj, selection.method = "vst", nfeatures = 2000, verbose = FALSE)
  obj <- ScaleData(obj, features = VariableFeatures(obj), verbose = FALSE)
  obj <- RunPCA(obj, features = VariableFeatures(obj), npcs = min(30, ncol(obj) - 1), verbose = FALSE)
  obj <- RunHarmony(obj, group.by.vars = "batch", theta = 0, dims.use = 1:min(30, ncol(obj) - 1), verbose = FALSE)
  obj <- FindNeighbors(obj, reduction = "harmony", dims = 1:min(30, ncol(obj) - 1), k.param = min(30, floor(ncol(obj)/10)), verbose = FALSE)
  obj <- FindClusters(obj, resolution = 0.3, algorithm = 1, verbose = FALSE)
  n_clusters <- length(unique(Idents(obj)))
  cat("Clustering done, number of clusters:", n_clusters, "\n")
  print(table(Idents(obj)))

  markers_present <- intersect(marker_panel, rownames(obj))
  dp <- DotPlot(obj, features = markers_present)
  dp$data$lineage <- lin$tag
  write.csv(dp$data, file.path(out_dir, paste0(lin$tag, "_heterogeneity_dotplot.csv")), row.names = FALSE)
  all_results[[lin$tag]] <- dp$data

  cat("\n--- Marker expression proportion per sub-cluster (pct.exp%) ---\n")
  wide <- reshape(dp$data[, c("id", "features.plot", "pct.exp")], idvar = "id", timevar = "features.plot", direction = "wide")
  colnames(wide) <- gsub("^pct\\.exp\\.", "", colnames(wide))
  print(wide, row.names = FALSE)

  rm(obj); gc()
  cat("Elapsed for this small lineage:", format(Sys.time() - t1), "\n")
}

combined <- do.call(rbind, all_results)
write.csv(combined, file.path(out_dir, "small_lineages_heterogeneity_all.csv"), row.names = FALSE)

cat("\nAll done, total elapsed:", format(Sys.time() - t0), "\n")
