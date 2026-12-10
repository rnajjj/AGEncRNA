# Verify whether the ~2,833 cells in the Monocyte bucket called cDC1/cDC2/ASDC by CellTypist L2 have independent marker evidence
# (CellTypist alone is not sufficient evidence; lesson from the NKT case).
# markers: cDC1 (XCR1,CLEC9A,THBD,BATF3), cDC2 (CD1C,FCER1A,CLEC10A,SIRPA), monocyte controls (CD14,FCGR3A,ITGAX,CST3)

# Data root (original workspace with the rds files and results/) is set by the AGENCRNA_ROOT environment variable; see configs/paths.example.env
PROJECT_ROOT <- Sys.getenv("AGENCRNA_ROOT")
if (!nzchar(PROJECT_ROOT)) stop("Please set the AGENCRNA_ROOT environment variable first")

library(Seurat)
library(dplyr)

t0 <- Sys.time()

ct_pred <- read.csv(file.path(PROJECT_ROOT, "rerun/celltypist_test/results/celltypist_predictions_per_cell.csv"), row.names = 1)
ct_pred$barcode <- rownames(ct_pred)

cat("Reading Monocyte fine-clustering object...\n")
mono_obj <- readRDS(file.path(PROJECT_ROOT, "rerun/06_fine_clustering/results/Monocyte/Monocyte_clustered.rds"))
cat("Cell count:", ncol(mono_obj), ", elapsed:", format(Sys.time() - t0), "\n")

meta <- data.frame(barcode = colnames(mono_obj))
meta <- merge(meta, ct_pred[, c("barcode", "celltypist_L2")], by = "barcode")
rownames(meta) <- meta$barcode
meta <- meta[colnames(mono_obj), ]

group <- ifelse(meta$celltypist_L2 %in% c("cDC1", "cDC2", "ASDC"), meta$celltypist_L2, "Other_Monocyte")
cat("\nGroup cell counts:\n")
print(table(group))

mono_obj$dc_check_group <- group

# Control group uses random sampling, to avoid the full Other_Monocyte set (140k+) slowing down DotPlot
set.seed(42)
other_idx <- which(group == "Other_Monocyte")
sample_other <- sample(other_idx, min(5000, length(other_idx)))
keep_idx <- c(which(group %in% c("cDC1", "cDC2", "ASDC")), sample_other)

sub_obj <- subset(mono_obj, cells = colnames(mono_obj)[keep_idx])
cat("\nVerification subset cell count (cDC candidates + sampled controls):", ncol(sub_obj), "\n")

markers <- c("XCR1", "CLEC9A", "THBD", "BATF3",           # cDC1
             "CD1C", "FCER1A", "CLEC10A", "SIRPA",         # cDC2
             "CD14", "FCGR3A", "ITGAX", "CST3")            # monocyte/DC shared controls

markers_present <- intersect(markers, rownames(sub_obj))
markers_missing <- setdiff(markers, rownames(sub_obj))
if (length(markers_missing) > 0) cat("Missing genes:", paste(markers_missing, collapse=", "), "\n")

dp <- DotPlot(sub_obj, features = markers_present, group.by = "dc_check_group")
write.csv(dp$data, file.path(PROJECT_ROOT, "rerun/07_fine_annotation/results/cDC_marker_verification_dotplot.csv"), row.names = FALSE)

cat("\n=== Marker expression proportion per group (pct.exp%) ===\n")
wide <- reshape(dp$data[, c("id", "features.plot", "pct.exp")],
                 idvar = "id", timevar = "features.plot", direction = "wide")
colnames(wide) <- gsub("^pct\\.exp\\.", "", colnames(wide))
print(wide, row.names = FALSE)

cat("\nAll done, total elapsed:", format(Sys.time() - t0), "\n")
