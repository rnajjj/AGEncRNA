# Step 4: independent third-party validation with AddModuleScore (independent of CellTypist, pure marker-gene scoring).
# For all fine clusters of the four major lineages T_cell/Monocyte/NK_cell/B_cell (using the original fine-clustering results, covering all clusters,
# including clusters 1 (T)/6 (NK) that have already been deeply validated, as a cross-consistency check; the focus is on covering the
# remaining clusters never individually checked before, e.g. whether unrecognized Treg/MAIT/gdT are hidden among T cells), compute module scores for several sets of classic markers,
# aggregate by cluster and compare with the CellTypist L2 majority label.

# Data root (original workspace with the rds files and results/) is set by the AGENCRNA_ROOT environment variable; see configs/paths.example.env
PROJECT_ROOT <- Sys.getenv("AGENCRNA_ROOT")
if (!nzchar(PROJECT_ROOT)) stop("Please set the AGENCRNA_ROOT environment variable first")

library(Seurat)
library(dplyr)

t0 <- Sys.time()

modules <- list(
  T_CD4 = c("CD4", "IL7R"),
  T_CD8 = c("CD8A", "CD8B"),
  Treg = c("FOXP3", "IL2RA", "CTLA4"),
  MAIT = c("SLC4A10", "KLRB1", "ZBTB16"),
  gdT = c("TRDC", "TRGC1", "TRGC2"),
  NK = c("KLRD1", "NCAM1", "NKG7", "GNLY", "FCGR3A"),
  Cytotox = c("GZMB", "PRF1"),
  Monocyte_classical = c("CD14", "LYZ", "S100A8", "S100A9", "FCN1"),
  Monocyte_nonclassical = c("FCGR3A", "MS4A7"),
  cDC1 = c("XCR1", "CLEC9A", "BATF3"),
  cDC2 = c("CD1C", "CLEC10A", "FCER1A"),
  pDC_mod = c("CLEC4C", "LILRA4", "IL3RA", "TCF4"),
  B_mod = c("MS4A1", "CD79A", "CD79B"),
  Plasma = c("MZB1", "XBP1", "JCHAIN"),
  Platelet_mod = c("PPBP", "PF4", "ITGA2B"),
  Progenitor_mod = c("CD34", "KIT"),
  Erythroid_mod = c("HBB", "HBM")
)

vote_table <- read.csv(file.path(PROJECT_ROOT, "rerun/07_fine_annotation/results/all_lineages_L2_primary_final.csv"))
vote_table$cluster <- as.character(vote_table$cluster)

lineages <- list(
  list(tag = "T_cell",   path = file.path(PROJECT_ROOT, "rerun/06_fine_clustering/results/T_cell/T_cell_clustered.rds"), res_col = "RNA_snn_res.0.05"),
  list(tag = "Monocyte", path = file.path(PROJECT_ROOT, "rerun/06_fine_clustering/results/Monocyte/Monocyte_clustered.rds"), res_col = "RNA_snn_res.0.02"),
  list(tag = "NK_cell",  path = file.path(PROJECT_ROOT, "rerun/02_clisi_theta_select/results/fine_clustering/NK_cell/NK_cell_clustered.rds"), res_col = "RNA_snn_res.0.05"),
  list(tag = "B_cell",   path = file.path(PROJECT_ROOT, "rerun/02_clisi_theta_select/results/fine_clustering/B_cell/B_cell_clustered.rds"), res_col = "RNA_snn_res.0.05")
)

out_dir <- file.path(PROJECT_ROOT, "rerun/07_fine_annotation/results")
all_cluster_scores <- list()

for (lin in lineages) {
  cat("============================================================\n")
  cat("Major lineage:", lin$tag, "\n")
  t1 <- Sys.time()
  obj <- readRDS(lin$path)
  cat("Cell count:", ncol(obj), ", elapsed:", format(Sys.time() - t1), "\n")

  present_modules <- lapply(modules, function(g) intersect(g, rownames(obj)))
  present_modules <- present_modules[sapply(present_modules, length) > 0]
  cat("Number of usable modules:", length(present_modules), "/", length(modules), "\n")

  obj <- AddModuleScore(obj, features = present_modules, name = "MS_", seed = 42)
  score_cols <- grep("^MS_[0-9]+$", colnames(obj@meta.data), value = TRUE)
  # AddModuleScore names modules MS_1,MS_2,... in order; map back to module names
  names(score_cols) <- names(present_modules)[as.numeric(gsub("MS_", "", score_cols))]

  cluster_ids <- obj@meta.data[[lin$res_col]]
  score_df <- obj@meta.data[, score_cols, drop = FALSE]
  colnames(score_df) <- names(score_cols)
  score_df$cluster <- as.character(cluster_ids)

  cluster_mean <- score_df %>% group_by(cluster) %>% summarise(across(everything(), mean), n_cells = n())
  cluster_mean$lineage <- lin$tag

  # Top-ranked module by AddModuleScore for each cluster
  module_names <- setdiff(colnames(cluster_mean), c("cluster", "n_cells", "lineage"))
  cluster_mean$top_module <- apply(cluster_mean[, module_names], 1, function(x) module_names[which.max(x)])

  write.csv(cluster_mean, file.path(out_dir, paste0(lin$tag, "_AddModuleScore_by_cluster.csv")), row.names = FALSE)
  all_cluster_scores[[lin$tag]] <- cluster_mean

  cat("\nTop-ranked module by AddModuleScore for each cluster:\n")
  print(as.data.frame(cluster_mean[, c("cluster", "n_cells", "top_module")]))

  rm(obj); gc()
  cat("Elapsed for this lineage:", format(Sys.time() - t1), "\n")
}

# Summarize and compare with the CellTypist L2 majority label
combined <- do.call(bind_rows, all_cluster_scores)
combined_compare <- merge(combined[, c("lineage", "cluster", "n_cells", "top_module")],
                           vote_table[, c("lineage", "cluster", "celltypist_majority_L2", "celltypist_majority_L2_frac")],
                           by = c("lineage", "cluster"))
write.csv(combined_compare, file.path(out_dir, "AddModuleScore_vs_CellTypist_comparison.csv"), row.names = FALSE)

cat("\n============================================================\n")
cat("=== AddModuleScore top module vs CellTypist L2 majority label comparison table ===\n")
print(as.data.frame(combined_compare))

cat("\nAll done, total elapsed:", format(Sys.time() - t0), "\n")
