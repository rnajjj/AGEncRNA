# Purpose: export the raw counts matrix from the existing coarsely annotated object (baseline theta=0) (restricted to
# the union of 2630 genes needed by the CellTypist L1/L2/L3 models, to reduce size) + meta.data,
# for Python/celltypist to read for a compatibility test, compared against the existing marker+SingleR-based Cell_Type_L1.

# Data root (original workspace with the rds files and results/) is set by the AGENCRNA_ROOT environment variable; see configs/paths.example.env
PROJECT_ROOT <- Sys.getenv("AGENCRNA_ROOT")
if (!nzchar(PROJECT_ROOT)) stop("Please set the AGENCRNA_ROOT environment variable first")

library(Seurat)
library(Matrix)

t0 <- Sys.time()
in_path <- file.path(PROJECT_ROOT, "rerun/02_clisi_theta_select/results/baseline_theta0_coarse_annotated.rds")
gene_list_path <- file.path(PROJECT_ROOT, "rerun/celltypist_test/models/union_genes.txt")
out_dir <- file.path(PROJECT_ROOT, "rerun/celltypist_test/data")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

cat("Reading annotated object:", format(Sys.time()), "\n")
seurat_obj <- readRDS(in_path)
cat("Read complete, elapsed:", format(Sys.time() - t0), ", cells:", ncol(seurat_obj), "\n")

model_genes <- readLines(gene_list_path)
genes_present <- intersect(model_genes, rownames(seurat_obj))
genes_missing <- setdiff(model_genes, rownames(seurat_obj))
cat("Genes needed by the models:", length(model_genes), ", present in this project's data:", length(genes_present),
    ", missing:", length(genes_missing), "\n")
if (length(genes_missing) > 0) {
  cat("Example missing genes:", paste(head(genes_missing, 20), collapse=", "), "\n")
}

counts <- GetAssayData(seurat_obj, layer = "counts")[genes_present, ]
cat("Exported counts matrix dimensions:", paste(dim(counts), collapse=" x "), "\n")

writeMM(counts, file.path(out_dir, "counts.mtx"))
writeLines(rownames(counts), file.path(out_dir, "genes.txt"))
writeLines(colnames(counts), file.path(out_dir, "barcodes.txt"))

meta_cols <- intersect(c("Cell_Type_L1", "personid", "batch", "sample_names", "age", "agegroup"), colnames(seurat_obj@meta.data))
cat("Meta columns actually exported:", paste(meta_cols, collapse=", "), "\n")
meta_export <- seurat_obj@meta.data[, meta_cols, drop = FALSE]
meta_export$barcode <- rownames(meta_export)
write.csv(meta_export, file.path(out_dir, "metadata.csv"), row.names = FALSE)

cat("\nExported to:", out_dir, "\n")
cat("All done, total elapsed:", format(Sys.time() - t0), "\n")
