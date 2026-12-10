#!/usr/bin/env Rscript
# Fresh final display-group statistics; source RDS and sealed release are read-only.
Sys.setenv(LC_ALL = "C", LANG = "C")
Sys.setlocale("LC_ALL", "C")
.libPaths(c(normalizePath("local_env/R-library"), .libPaths()))
suppressPackageStartupMessages({library(Seurat); library(Matrix); library(presto)})
future::plan(future::sequential)
set.seed(42)
out <- "data/website_exports/2026-09-24_markers_v1"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
stopifnot(!file.exists(file.path(out, "COMPLETE")))
log_event <- function(...) {
  line <- paste0("[", format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"), "] final25-markers: ", paste0(..., collapse = ""))
  cat(line, "\n"); flush.console()
  cat(line, "\n", file = "change.log", append = TRUE)
}
source <- "data/raw/pbmc_67donor/pbmc_annotated_rawcounts.rds"
sealed <- "data/website_exports/2026-09-23_v1/tables/single_cell_data.csv"
log_event("Starting fresh annotation marker export; sequential execution; source is read-only.")
capture.output(sessionInfo(), file = file.path(out, "sessionInfo.txt"))
versions <- data.frame(package = c("Seurat", "SeuratObject", "Matrix", "presto", "future"))
versions$version <- vapply(versions$package, function(x) as.character(packageVersion(x)), "")
write.csv(versions, file.path(out, "software_versions.csv"), row.names = FALSE)
log_event("Loading source RDS.")
obj <- readRDS(source)
stopifnot(ncol(obj) == 607079L, nrow(obj[["RNA"]]) == 43459L)
md <- obj[[]]
groups <- as.character(md$Sub_cell_type)
fallback <- is.na(groups) | trimws(groups) == ""
groups[fallback] <- as.character(md$Cell_Type_L1[fallback])
stopifnot(length(groups) == ncol(obj), !anyNA(groups), all(nzchar(trimws(groups))))
cells <- colnames(obj)
ref <- read.csv(sealed, colClasses = c("character", "character", rep("NULL", 14L)), check.names = FALSE)
stopifnot(nrow(ref) == length(cells), !anyDuplicated(ref$cell_id), !anyDuplicated(cells), setequal(cells, ref$cell_id))
stopifnot(identical(groups, ref$cell_type[match(cells, ref$cell_id)]))
lev <- sort(unique(groups))
stopifnot(length(lev) == 25L)
group_counts <- data.frame(Cell_Type = lev, n_cells = as.integer(table(factor(groups, levels = lev))))
write.csv(group_counts, file.path(out, "group_counts.csv"), row.names = FALSE)
writeLines(c("PASS: exact cell ID set and group labels match sealed single_cell_data.csv", paste("Cells:", length(cells)), paste("RNA features:", nrow(obj[["RNA"]])), paste("Final groups:", length(lev)), paste("Fallback cells:", sum(fallback))), file.path(out, "label_validation.txt"))
log_event("Verified all 607079 cell IDs and final25 labels against sealed export.")
rm(ref, md); gc()
DefaultAssay(obj) <- "RNA"
Idents(obj) <- factor(groups, levels = lev)
rna <- GetAssayData(obj, assay = "RNA", layer = "data")
stopifnot(inherits(rna, "sparseMatrix"), identical(colnames(rna), cells))
panel_requested <- c("CD4","CD3D","CD3E","CD3G","CD8A","CD8B","CD14","CD33","CD19","MS4A1","CD79A","CD27","CD38","NCAM1","GNLY","GZMB","SAMD3","DOCK2","KLRB1","NKG7","CD80","CD86","CD83","CLEC4C","NRP1","FCGR3A","KLRD1","CD1C","CLEC10A","FCER1A","CLEC9A","XCR1","BATF3","PPBP","PF4","CD34","HBB","HBA1")
present <- panel_requested[panel_requested %in% rownames(rna)]
write.csv(data.frame(gene = panel_requested, present = panel_requested %in% present), file.path(out, "panel_gene_availability.csv"), row.names = FALSE)
panel <- rna[present, , drop = FALSE]
membership <- sparseMatrix(i = seq_along(groups), j = match(groups, lev), x = 1, dims = c(length(groups), length(lev)))
linear <- panel
linear@x <- expm1(linear@x)
avg <- t(as.matrix(linear %*% membership)) / group_counts$n_cells
pct <- t(as.matrix((panel > 0) %*% membership)) / group_counts$n_cells
stopifnot(all(is.finite(avg)), all(avg >= 0), all(pct >= 0 & pct <= 1))
dimnames(avg) <- dimnames(pct) <- list(lev, present)
write.table(data.frame(Cell_Type = lev, avg, check.names = FALSE), file.path(out, "dotplot_average.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)
write.table(data.frame(Cell_Type = lev, pct, check.names = FALSE), file.path(out, "dotplot_detection_fraction.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)
long <- expand.grid(Cell_Type = lev, gene = present, stringsAsFactors = FALSE)
long$average_expression <- as.vector(avg)
long$detection_fraction <- as.vector(pct)
write.csv(long, file.path(out, "dotplot_long.csv"), row.names = FALSE)
log_event("Dotplot exported: ", length(lev), " groups x ", length(present), " present genes; missing: ", paste(setdiff(panel_requested, present), collapse = ", "))
rm(rna, panel, linear, membership, avg, pct, long); gc()
writeLines(c("Source: pbmc_annotated_rawcounts.rds; never modified.", "Grouping: Sub_cell_type; missing/empty falls back to Cell_Type_L1; exact sealed-export label comparison before statistics.", "Dotplot average: mean(expm1(RNA log-normalized data)), including zero cells; detection: fraction RNA data > 0 (0..1).", "FindAllMarkers: RNA assay, data slot, only.pos=TRUE, min.pct=0.25, logfc.threshold=0.25, test.use=wilcox, base=2, return.thresh=0.01, max.cells.per.ident=Inf, densify=FALSE, random.seed=42.", "Each final display group versus all other cells. No donor adjustment, no age-model rerun.", "Adjusted p-values are Seurat Bonferroni over all 43459 RNA features, not BH FDR. return.thresh applies to raw p-values for Wilcoxon.", "Sequential future plan; sparse matrices; no full-matrix dense conversion.", "Presto source commit: b5df6ee6097eb62522f2e557aa93ac21bab2d05f.", "Prior marker tables are not reused."), file.path(out, "METHOD.txt"))
log_event("Starting FindAllMarkers across all cells and 25 final display groups.")
markers <- FindAllMarkers(obj, assay = "RNA", slot = "data", only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25, test.use = "wilcox", base = 2, return.thresh = 0.01, max.cells.per.ident = Inf, densify = FALSE, random.seed = 42, verbose = TRUE)
required <- c("p_val", "avg_log2FC", "pct.1", "pct.2", "p_val_adj", "cluster", "gene")
stopifnot(all(required %in% names(markers)), setequal(as.character(unique(markers$cluster)), lev))
markers <- markers[, required]
stopifnot(all(markers$p_val_adj >= 0 & markers$p_val_adj <= 1), isTRUE(all.equal(markers$p_val_adj, pmin(1, markers$p_val * 43459), tolerance = 1e-12)))
write.csv(markers, file.path(out, "findallmarkers_full.csv"), row.names = FALSE)
write.table(markers, file.path(out, "findallmarkers_full.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)
write.csv(as.data.frame(table(markers$cluster)), file.path(out, "marker_counts.csv"), row.names = FALSE)
log_event("FindAllMarkers complete: ", nrow(markers), " markers; hashing sources and outputs.")
rm(obj); gc()
inputs <- c(source, sealed, "scripts/website/export_final25_markers.R", "rerun/02_clisi_theta_select/scripts/11_fine_annotation_generic.R")
hash_file <- function(p) digest::digest(file = p, algo = "sha256", serialize = FALSE)
write.csv(data.frame(path = inputs, sha256 = vapply(inputs, hash_file, "")), file.path(out, "source_hashes.csv"), row.names = FALSE)
outputs <- list.files(out, full.names = TRUE)
outputs <- outputs[!grepl("run\\.(stdout|stderr)\\.log$|output_hashes.csv$|COMPLETE$", outputs)]
write.csv(data.frame(file = basename(outputs), sha256 = vapply(outputs, hash_file, "")), file.path(out, "output_hashes.csv"), row.names = FALSE)
writeLines(paste("Completed", format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z")), file.path(out, "COMPLETE"))
log_event("Export verified and complete at ", out)
