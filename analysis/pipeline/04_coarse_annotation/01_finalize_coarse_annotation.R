# Purpose: formal wrap-up of Stage 3 (coarse annotation). Based on the per-cell CellTypist L1 majority vote done in the 03_coarse_clustering stage
# vs the marker+SingleR three-way comparison (cluster_annotation_3way_comparison.csv) and the dedicated L2/L3 check of cluster 16
# (cluster16_celltypist_detail.csv), fix the final Cell_Type_L1 of the 18 clusters.
#
# Decision record (2026-08-19, confirmed item by item with the user):
# - 12 clusters with three-way agreement (0,1,3,4,6,7,8,11,13,14,15,17): keep the original marker+SingleR call
# - Cluster 2 (NK cell): keep unchanged (NK cell); known to be contaminated with T cells, left for the Stage 5/6/7 fine clustering +
#   reassign workflow, not split forcibly at the coarse-clustering level
# - Clusters 5,9,10,12: originally called Unclassified_technical; CellTypist majority vote and SingleR both consistently favor real cell types
#   (5->Monocyte, 9/10/12->T cell); reassigned to the corresponding major lineage as a provisional label pending fine-clustering confirmation
# - Cluster 16: originally called Basophil/Mast; after the dedicated CellTypist L2/L3 check (L1 median conf 0.994, L2/L3 both point to
#   CMP/CLP progenitors + CD14 monocytes as the bulk; the model label scheme has no standalone Basophil/Mast label, and the closest one,
#   BaEoMaP cell, accounts for only 1.3%), reassigned to Progenitor cell (new major lineage)

# Data root (original workspace with the rds files and results/) is set by the AGENCRNA_ROOT environment variable; see configs/paths.example.env
PROJECT_ROOT <- Sys.getenv("AGENCRNA_ROOT")
if (!nzchar(PROJECT_ROOT)) stop("Please set the AGENCRNA_ROOT environment variable first")

library(Seurat)

t0 <- Sys.time()

cat("Reading Stage 1.5 dry-run clustering + old marker+SingleR annotation object...\n")
obj <- readRDS(file.path(PROJECT_ROOT, "rerun/02_clisi_theta_select/results/baseline_theta0_coarse_annotated.rds"))
cat("Read complete, elapsed:", format(Sys.time() - t0), ", cells:", ncol(obj), "\n")

# Keep the old labels for traceability
obj$Cell_Type_L1_v1_marker_singleR <- obj$Cell_Type_L1

cluster_col <- obj@meta.data[["RNA_snn_res.0.05"]]

final_mapping <- c(
  "0" = "T cell", "1" = "Monocyte", "2" = "NK cell", "3" = "T cell",
  "4" = "B cell", "5" = "Monocyte", "6" = "T cell", "7" = "B cell",
  "8" = "T cell", "9" = "T cell", "10" = "T cell", "11" = "Monocyte",
  "12" = "T cell", "13" = "pDC", "14" = "Monocyte", "15" = "Platelet",
  "16" = "Progenitor cell", "17" = "RBC/Erythroid"
)

obj$Cell_Type_L1 <- unname(final_mapping[as.character(cluster_col)])

cat("\n=== Final Cell_Type_L1 distribution ===\n")
print(table(obj$Cell_Type_L1))

cat("\n=== Old vs new label comparison (clusters that changed) ===\n")
changed <- obj@meta.data[obj$Cell_Type_L1 != obj$Cell_Type_L1_v1_marker_singleR, ]
print(table(changed[["RNA_snn_res.0.05"]], changed$Cell_Type_L1))

out_path <- file.path(PROJECT_ROOT, "rerun/04_coarse_annotation/results/coarse_annotated.rds")
saveRDS(obj, out_path)
cat("\nSaved:", out_path, "\n")

write.csv(table(obj$Cell_Type_L1), file.path(PROJECT_ROOT, "rerun/04_coarse_annotation/results/Cell_Type_L1_final_counts.csv"), row.names = FALSE)

cat("\nAll done, total elapsed:", format(Sys.time() - t0), "\n")
