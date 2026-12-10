# Stage 7 v6: flag doublet/contaminated subclusters within 4 small lineages as Unclassified_technical (2026-08-21).
# Basis: rerun/07_fine_annotation/scripts/10_small_lineage_heterogeneity_check.R marker
# review results; re-cluster with the same parameters (seed=42, resolution=0.3) to obtain per-cell barcodes.
#
# Flagging rules:
# - pDC: cluster 1(367,CD3D 43%+CD3E 62%)/cluster 3(308,CD14 60%)/cluster 9(69,PPBP/PF4 elevated) -> Unclassified_technical
# - Platelet: cluster 3(317,CD3D 63%+CD3E 73%,platelet-T doublet) -> Unclassified_technical
# - Progenitor_cell: cluster 4(154,CD3D 34%+CD3E 52%)/cluster 5(31,KLRD1 94%+NKG7 100%+CD3D/E>45%)/
#   cluster 6(28,CD14 61%) -> Unclassified_technical
# - RBC_Erythroid: cluster 0(431,CD3D 61%+CD3E 86%)/cluster 3(82,CD3D 29%+NKG7 100%)/
#   cluster 4(48,CD3D/E each 52%+KLRD1 48%+NKG7 79%) -> Unclassified_technical

# Data root (original workspace with the rds files and results/) is set by the AGENCRNA_ROOT environment variable; see configs/paths.example.env
PROJECT_ROOT <- Sys.getenv("AGENCRNA_ROOT")
if (!nzchar(PROJECT_ROOT)) stop("Please set the AGENCRNA_ROOT environment variable first")

library(Seurat)
library(harmony)
library(dplyr)

set.seed(42)
options(future.globals.maxSize = 4 * 1024^3)
t0 <- Sys.time()

lineages <- list(
  list(tag = "pDC", path = file.path(PROJECT_ROOT, "rerun/05_lineage_subsetting/results/subset_pDC.rds"),
       flag_clusters = c("1", "3", "9")),
  list(tag = "Platelet", path = file.path(PROJECT_ROOT, "rerun/05_lineage_subsetting/results/subset_Platelet.rds"),
       flag_clusters = c("3")),
  list(tag = "Progenitor_cell", path = file.path(PROJECT_ROOT, "rerun/05_lineage_subsetting/results/subset_Progenitor_cell.rds"),
       flag_clusters = c("4", "5", "6")),
  list(tag = "RBC_Erythroid", path = file.path(PROJECT_ROOT, "rerun/05_lineage_subsetting/results/subset_RBC_Erythroid.rds"),
       flag_clusters = c("0", "3", "4"))
)

flag_barcodes <- c()
for (lin in lineages) {
  obj <- readRDS(lin$path)
  obj <- FindVariableFeatures(obj, selection.method = "vst", nfeatures = 2000, verbose = FALSE)
  obj <- ScaleData(obj, features = VariableFeatures(obj), verbose = FALSE)
  obj <- RunPCA(obj, features = VariableFeatures(obj), npcs = min(30, ncol(obj) - 1), verbose = FALSE)
  obj <- RunHarmony(obj, group.by.vars = "batch", theta = 0, dims.use = 1:min(30, ncol(obj) - 1), verbose = FALSE)
  obj <- FindNeighbors(obj, reduction = "harmony", dims = 1:min(30, ncol(obj) - 1), k.param = min(30, floor(ncol(obj)/10)), verbose = FALSE)
  obj <- FindClusters(obj, resolution = 0.3, algorithm = 1, verbose = FALSE)

  cl_ids <- as.character(Idents(obj))
  is_flag <- cl_ids %in% lin$flag_clusters
  cat(lin$tag, ": cells flagged as doublet:", sum(is_flag), "/", ncol(obj), "\n")
  flag_barcodes <- c(flag_barcodes, colnames(obj)[is_flag])
  rm(obj); gc()
}

cat("\nTotal flagged cells:", length(flag_barcodes), "(expected 1,835)\n")

cat("\nLoading the Stage 7 v5 final annotation object...\n")
final_obj <- readRDS(file.path(PROJECT_ROOT, "rerun/08_reassembly/results/final_annotated_obj.rds"))
cat("Loading done, elapsed:", format(Sys.time() - t0), "\n")

idx <- rownames(final_obj@meta.data) %in% flag_barcodes
cat("Cells matched:", sum(idx), "\n")
cat("Cell_Type_L1 distribution of these cells before relabeling:\n")
print(table(final_obj$Cell_Type_L1[idx]))

final_obj$Cell_Type_L1[idx] <- "Unclassified_technical"
final_obj$Sub_cell_type[idx] <- "Doublet_multilineage_marker_coexpression"

cat("\n=== Final Cell_Type_L1 distribution (v6) ===\n")
print(table(final_obj$Cell_Type_L1))

out_path <- file.path(PROJECT_ROOT, "rerun/08_reassembly/results/final_annotated_obj.rds")
saveRDS(final_obj, out_path)
cat("\nOverwritten and saved (v6):", out_path, "\n")

write.csv(as.data.frame(table(final_obj$Cell_Type_L1, final_obj$Sub_cell_type, useNA = "ifany")),
          file.path(PROJECT_ROOT, "rerun/08_reassembly/results/final_Cell_Type_L1_Sub_cell_type_counts.csv"), row.names = FALSE)

cat("\nAll done, total elapsed:", format(Sys.time() - t0), "\n")
