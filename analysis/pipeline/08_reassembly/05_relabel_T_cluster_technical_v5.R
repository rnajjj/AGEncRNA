# Stage 7 v5: relabel T-bucket clusters 8/10/11/12 (22,065 cells, misassigned as Monocyte in v1-v4) as Unclassified_technical.
# Basis (2026-08-21): QC review shows these cells have a median nCount_RNA of 756 (43% of the normal T-bucket cluster median, 1759),
# nFeature_RNA median 310 (38% of the normal cluster median, 825), percent.mt median = 0 (clusters 8/11/12: 100% of cells have percent.mt
# exactly 0; cluster 10 = 30.9%), matching the profile of the anomalous CellRanger-processing samples (28 of 109 samples with abnormal percent.mt)
# examined early in the project (2026-08-10~08-14), for which the senior labmate decided to "keep, not exclude, and not trace the root cause further".
# CellTypist L3 is dominated by Erythrocyte (63-77%); marker DotPlot shows core cDC/pDC/monocyte markers
# all near 0%; overall judged to be technical low-quality cells that cannot be confidently assigned to any specific cell type.

# Data root (original workspace with the rds files and results/) is set by the AGENCRNA_ROOT environment variable; see configs/paths.example.env
PROJECT_ROOT <- Sys.getenv("AGENCRNA_ROOT")
if (!nzchar(PROJECT_ROOT)) stop("Please set the AGENCRNA_ROOT environment variable first")

library(Seurat)

t0 <- Sys.time()

t_obj <- readRDS(file.path(PROJECT_ROOT, "rerun/06_fine_clustering/results/T_cell/T_cell_clustered.rds"))
target_barcodes <- colnames(t_obj)[t_obj$RNA_snn_res.0.05 %in% c("8", "10", "11", "12")]
cat("Cells to relabel:", length(target_barcodes), "(should be 22,065)\n")
rm(t_obj); gc()

cat("\nLoading the Stage 7 v4 final annotation object...\n")
obj <- readRDS(file.path(PROJECT_ROOT, "rerun/08_reassembly/results/final_annotated_obj.rds"))
cat("Loading done, elapsed:", format(Sys.time() - t0), "\n")

idx <- rownames(obj@meta.data) %in% target_barcodes
cat("Cells matched:", sum(idx), "\n")
cat("Cell_Type_L1 distribution of these cells before relabeling:\n")
print(table(obj$Cell_Type_L1[idx]))

obj$Cell_Type_L1[idx] <- "Unclassified_technical"
obj$Sub_cell_type[idx] <- "Low_quality_percent.mt_anomaly_batch"

cat("\n=== Final Cell_Type_L1 distribution (v5) ===\n")
print(table(obj$Cell_Type_L1))

out_path <- file.path(PROJECT_ROOT, "rerun/08_reassembly/results/final_annotated_obj.rds")
saveRDS(obj, out_path)
cat("\nOverwritten and saved (v5):", out_path, "\n")

write.csv(as.data.frame(table(obj$Cell_Type_L1, obj$Sub_cell_type, useNA = "ifany")),
          file.path(PROJECT_ROOT, "rerun/08_reassembly/results/final_Cell_Type_L1_Sub_cell_type_counts.csv"), row.names = FALSE)

cat("\nAll done, total elapsed:", format(Sys.time() - t0), "\n")
