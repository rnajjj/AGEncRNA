# Data root (original workspace with the rds files and results/) is set by the AGENCRNA_ROOT environment variable; see configs/paths.example.env
PROJECT_ROOT <- Sys.getenv("AGENCRNA_ROOT")
if (!nzchar(PROJECT_ROOT)) stop("Please set the AGENCRNA_ROOT environment variable first")

library(Seurat)
obj <- readRDS(file.path(PROJECT_ROOT, "rerun/08_reassembly/results/final_annotated_obj.rds"))

cat("=== Assays ===\n")
print(Assays(obj))

cat("\n=== RNA assay layers ===\n")
print(Layers(obj[["RNA"]]))

cts <- GetAssayData(obj, assay = "RNA", layer = "counts")
cat("\ncounts layer dimensions:", paste(dim(cts), collapse=" x "), "\n")
sample_vals <- cts[1:5, 1:5]
cat("counts top-left 5x5 example values:\n")
print(as.matrix(sample_vals))
cat("\nAre all values integers (check on 10000 sampled non-zero values):\n")
nz <- cts@x[1:min(10000, length(cts@x))]
cat("All integers:", all(nz == round(nz)), " range:", min(nz), "-", max(nz), "\n")

dat <- tryCatch(GetAssayData(obj, assay = "RNA", layer = "data"), error = function(e) NULL)
if (!is.null(dat)) {
  cat("\ndata layer (normalized) top-left 5x5:\n")
  print(as.matrix(dat[1:5, 1:5]))
}

cat("\nNumber of genes:", nrow(obj), " Number of cells:", ncol(obj), "\n")
