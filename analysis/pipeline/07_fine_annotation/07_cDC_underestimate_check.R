# Check: is cDC underestimated? Earlier (scripts 04/05) only cells with CellTypist L2 label = cDC1/cDC2/ASDC were trusted,
# which split out 2,833. But if a batch of cells are marker-positive yet misclassified by CellTypist as CD14 monocyte (not split out),
# the cDC population would be underestimated. This script looks directly at the expression of the marker genes themselves (independent of CellTypist labels), scanning the current
# Monocyte bucket (166,159 cells, after the v4 reassignment) for cells positive for cDC2 (CLEC10A/CD1C/FCER1A) and cDC1 (XCR1/CLEC9A/THBD)
# markers, and cross-tabulates with CellTypist L2 labels to see whether any "marker-positive but not recognized as cDC" cells were missed.

# Data root (original workspace with the rds files and results/) is set by the AGENCRNA_ROOT environment variable; see configs/paths.example.env
PROJECT_ROOT <- Sys.getenv("AGENCRNA_ROOT")
if (!nzchar(PROJECT_ROOT)) stop("Please set the AGENCRNA_ROOT environment variable first")

library(Seurat)
library(dplyr)

t0 <- Sys.time()

ct_pred <- read.csv(file.path(PROJECT_ROOT, "rerun/celltypist_test/results/celltypist_predictions_per_cell.csv"), row.names = 1)
ct_pred$barcode <- rownames(ct_pred)

cat("Reading current v4 final annotation object...\n")
obj <- readRDS(file.path(PROJECT_ROOT, "rerun/08_reassembly/results/final_annotated_obj.rds"))
cat("Read complete, elapsed:", format(Sys.time() - t0), "\n")

mono_barcodes <- rownames(obj@meta.data)[obj$Cell_Type_L1 == "Monocyte"]
cat("Current Monocyte bucket cell count:", length(mono_barcodes), "\n")

# The raw counts matrix is needed; Monocyte_clustered.rds (146,927, the original monocyte lineage subset) covers
# the vast majority of Monocyte bucket cells (the 22,065 cells added in v4 came from the T bucket and were confirmed by markers to have 0% expression of T/NK markers,
# i.e. clean monocytes; here the original subset is checked first: high coverage, and the most likely hiding place for cDC)
mono_obj <- readRDS(file.path(PROJECT_ROOT, "rerun/06_fine_clustering/results/Monocyte/Monocyte_clustered.rds"))
rm(obj); gc()
cat("Monocyte_clustered.rds cell count:", ncol(mono_obj), "\n")

cdc2_markers <- c("CLEC10A", "CD1C", "FCER1A")
cdc1_markers <- c("XCR1", "CLEC9A", "THBD")
all_markers <- c(cdc2_markers, cdc1_markers)
present <- intersect(all_markers, rownames(mono_obj))
cat("Markers present in the data:", paste(present, collapse=", "), "\n")
missing <- setdiff(all_markers, rownames(mono_obj))
if (length(missing) > 0) cat("Markers absent from the data:", paste(missing, collapse=", "), "\n")

# Get counts, call positivity per gene (count>0)
counts <- GetAssayData(mono_obj, layer = "counts")[present, ]
pos_mat <- counts > 0

cat("\n=== Marker-positive cell counts/proportions across the whole Monocyte bucket (146,927-cell original subset) ===\n")
for (g in present) {
  n_pos <- sum(pos_mat[g, ])
  cat(g, ": ", n_pos, " (", round(100*n_pos/ncol(mono_obj), 2), "%)\n", sep="")
}

# cDC2 positivity definition: either CD1C or CLEC10A positive (more lenient, to avoid missed detections)
cdc2_present <- intersect(cdc2_markers, present)
cdc1_present <- intersect(cdc1_markers, present)
cdc2_any_pos <- colSums(pos_mat[cdc2_present, , drop=FALSE] ) >= 1
cdc1_any_pos <- if (length(cdc1_present) > 0) colSums(pos_mat[cdc1_present, , drop=FALSE]) >= 1 else rep(FALSE, ncol(mono_obj))

cat("\ncDC2 candidates (either CD1C or CLEC10A positive) cell count:", sum(cdc2_any_pos), "(", round(100*sum(cdc2_any_pos)/ncol(mono_obj),2), "%)\n")
cat("cDC1 candidates (any of XCR1/CLEC9A/THBD positive) cell count:", sum(cdc1_any_pos), "(", round(100*sum(cdc1_any_pos)/ncol(mono_obj),2), "%)\n")

# Cross with CellTypist L2 labels: among these marker-positive cells, how many are already recognized as cDC and how many were missed (labeled monocyte)
meta <- data.frame(barcode = colnames(mono_obj), cdc2_pos = cdc2_any_pos, cdc1_pos = cdc1_any_pos)
meta <- merge(meta, ct_pred[, c("barcode", "celltypist_L2")], by = "barcode")

cat("\n=== CellTypist L2 label distribution of cDC2 marker-positive cells ===\n")
print(sort(table(meta$celltypist_L2[meta$cdc2_pos]), decreasing = TRUE)[1:10])

cat("\n=== CellTypist L2 label distribution of cDC1 marker-positive cells ===\n")
print(sort(table(meta$celltypist_L2[meta$cdc1_pos]), decreasing = TRUE)[1:10])

# Stricter version: require high pct of marker genes simultaneously (e.g. CD1C+CLEC10A both positive), to reduce single-gene noise misclassification
strict_cdc2 <- pos_mat["CD1C", ] & pos_mat["CLEC10A", ]
cat("\nStrict cDC2 candidates (CD1C and CLEC10A both positive) cell count:", sum(strict_cdc2), "\n")
strict_meta <- data.frame(barcode = colnames(mono_obj)[strict_cdc2])
strict_meta <- merge(strict_meta, ct_pred[, c("barcode", "celltypist_L2")], by = "barcode")
cat("CellTypist L2 label distribution of these cells:\n")
print(sort(table(strict_meta$celltypist_L2), decreasing = TRUE))

cat("\nAll done, total elapsed:", format(Sys.time() - t0), "\n")
