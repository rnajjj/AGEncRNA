# Stage 7 v3: split cDC1/cDC2/ASDC out of the Monocyte bucket, adding a new "cDC" major lineage (2026-08-20, confirmed by expert opinion + independent marker verification).
# Basis: rerun/07_fine_annotation/scripts/04_cDC_investigation.R (locating candidate cells) +
#       05_cDC_marker_verification.R (independent marker verification of XCR1/CLEC9A/BATF3/CD1C/CLEC10A, not circular reasoning)

# Data root (original workspace with the rds files and results/) is set by the AGENCRNA_ROOT environment variable; see configs/paths.example.env
PROJECT_ROOT <- Sys.getenv("AGENCRNA_ROOT")
if (!nzchar(PROJECT_ROOT)) stop("Please set the AGENCRNA_ROOT environment variable first")

library(Seurat)
library(dplyr)

t0 <- Sys.time()

ct_pred <- read.csv(file.path(PROJECT_ROOT, "rerun/celltypist_test/results/celltypist_predictions_per_cell.csv"), row.names = 1)
ct_pred$barcode <- rownames(ct_pred)

cat("Reading Stage 7 v2 final annotation object...\n")
obj <- readRDS(file.path(PROJECT_ROOT, "rerun/08_reassembly/results/final_annotated_obj.rds"))
cat("Read complete, elapsed:", format(Sys.time() - t0), ", cells:", ncol(obj), "\n")

meta <- data.frame(barcode = rownames(obj@meta.data), Cell_Type_L1 = obj$Cell_Type_L1)
meta <- merge(meta, ct_pred[, c("barcode", "celltypist_L2")], by = "barcode", all.x = TRUE)
rownames(meta) <- meta$barcode
meta <- meta[rownames(obj@meta.data), ]

is_cDC <- meta$Cell_Type_L1 == "Monocyte" & meta$celltypist_L2 %in% c("cDC1", "cDC2", "ASDC")
cat("\nCell candidates for cDC split out of the Monocyte bucket:", sum(is_cDC), "\n")
print(table(meta$celltypist_L2[is_cDC]))

obj$Cell_Type_L1_before_cDC_split <- obj$Cell_Type_L1
obj$Cell_Type_L1[is_cDC] <- "cDC"
obj$Sub_cell_type[is_cDC] <- meta$celltypist_L2[is_cDC]

cat("\n=== Final Cell_Type_L1 distribution (v3, with cDC split) ===\n")
print(table(obj$Cell_Type_L1))

out_path <- file.path(PROJECT_ROOT, "rerun/08_reassembly/results/final_annotated_obj.rds")
saveRDS(obj, out_path)
cat("\nSaved (v3):", out_path, "\n")

write.csv(as.data.frame(table(obj$Cell_Type_L1, obj$Sub_cell_type, useNA = "ifany")),
          file.path(PROJECT_ROOT, "rerun/08_reassembly/results/final_Cell_Type_L1_Sub_cell_type_counts.csv"), row.names = FALSE)

cat("\nAll done, total elapsed:", format(Sys.time() - t0), "\n")
