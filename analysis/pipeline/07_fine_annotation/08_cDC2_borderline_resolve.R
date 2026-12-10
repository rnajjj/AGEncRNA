# Check the 2,526 cells found by script 07 that are "CD1C+CLEC10A+ double-positive but still called CD14 monocyte by CellTypist":
# are they true cDC2 missed by CellTypist, or just low-level background/weak-expression noise of ordinary monocytes.
# Method: compare the overall expression level (pct.exp+avg.exp) of core monocyte markers (CD14,LYZ,S100A8,S100A9,FCN1) and signature cDC2 markers (HLA-DRA,
# CD1C,CLEC10A,FCER1A) across three groups:
#   Group A = confirmed cDC2 (CellTypist L2=cDC2, already split out)
#   Group B = borderline (CD1C+CLEC10A double-positive but still called CD14 monocyte by CellTypist)
#   Group C = clean monocyte control (random sample, excluding A/B)

# Data root (original workspace with the rds files and results/) is set by the AGENCRNA_ROOT environment variable; see configs/paths.example.env
PROJECT_ROOT <- Sys.getenv("AGENCRNA_ROOT")
if (!nzchar(PROJECT_ROOT)) stop("Please set the AGENCRNA_ROOT environment variable first")

library(Seurat)
library(dplyr)

t0 <- Sys.time()

ct_pred <- read.csv(file.path(PROJECT_ROOT, "rerun/celltypist_test/results/celltypist_predictions_per_cell.csv"), row.names = 1)
ct_pred$barcode <- rownames(ct_pred)

cat("Reading Monocyte_clustered.rds...\n")
mono_obj <- readRDS(file.path(PROJECT_ROOT, "rerun/06_fine_clustering/results/Monocyte/Monocyte_clustered.rds"))
cat("Cell count:", ncol(mono_obj), ", elapsed:", format(Sys.time() - t0), "\n")

markers_check <- c("CD1C", "CLEC10A")
counts <- GetAssayData(mono_obj, layer = "counts")[markers_check, ]
strict_cdc2 <- counts["CD1C", ] > 0 & counts["CLEC10A", ] > 0

meta <- data.frame(barcode = colnames(mono_obj), strict_cdc2_marker = strict_cdc2)
meta <- merge(meta, ct_pred[, c("barcode", "celltypist_L2")], by = "barcode")
rownames(meta) <- meta$barcode
meta <- meta[colnames(mono_obj), ]

group <- rep("C_clean_monocyte", ncol(mono_obj))
group[meta$celltypist_L2 == "cDC2"] <- "A_confirmed_cDC2"
group[meta$strict_cdc2_marker & meta$celltypist_L2 == "CD14 monocyte"] <- "B_borderline_marker_pos_but_CT_monocyte"
cat("\nGroup statistics:\n")
print(table(group))

mono_obj$check_group <- group

set.seed(42)
c_idx <- which(group == "C_clean_monocyte")
c_sample <- sample(c_idx, 3000)
keep_idx <- c(which(group %in% c("A_confirmed_cDC2", "B_borderline_marker_pos_but_CT_monocyte")), c_sample)
sub_obj <- subset(mono_obj, cells = colnames(mono_obj)[keep_idx])
cat("\nVerification subset cell count:", ncol(sub_obj), "\n")
rm(mono_obj); gc()

check_markers <- c("CD14", "LYZ", "S100A8", "S100A9", "FCN1",   # core monocyte
                    "HLA-DRA", "CD1C", "CLEC10A", "FCER1A")     # cDC2 signature
present <- intersect(check_markers, rownames(sub_obj))
missing <- setdiff(check_markers, rownames(sub_obj))
if (length(missing) > 0) cat("Missing genes:", paste(missing, collapse=", "), "\n")

dp <- DotPlot(sub_obj, features = present, group.by = "check_group")
write.csv(dp$data, file.path(PROJECT_ROOT, "rerun/07_fine_annotation/results/cDC2_borderline_resolve_dotplot.csv"), row.names = FALSE)

cat("\n=== Three-group pct.exp(%) comparison ===\n")
wide_pct <- reshape(dp$data[, c("id", "features.plot", "pct.exp")], idvar = "id", timevar = "features.plot", direction = "wide")
colnames(wide_pct) <- gsub("^pct\\.exp\\.", "", colnames(wide_pct))
print(wide_pct, row.names = FALSE)

cat("\n=== Three-group avg.exp.scaled comparison (mean expression intensity after scaling) ===\n")
wide_avg <- reshape(dp$data[, c("id", "features.plot", "avg.exp.scaled")], idvar = "id", timevar = "features.plot", direction = "wide")
colnames(wide_avg) <- gsub("^avg\\.exp\\.scaled\\.", "", colnames(wide_avg))
print(wide_avg, row.names = FALSE)

cat("\nAll done, total elapsed:", format(Sys.time() - t0), "\n")
