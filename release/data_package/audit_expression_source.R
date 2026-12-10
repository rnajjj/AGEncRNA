Sys.setenv(LC_ALL = "C", LANG = "C")
.libPaths(c(normalizePath("local_env/R-library"), .libPaths()))
suppressPackageStartupMessages({library(Seurat); library(Matrix); library(jsonlite)})
out <- "local_env/reports/expression-release"
dir.create(out, recursive=TRUE, showWarnings=FALSE)
log_event <- function(text) {
  line <- paste0("[", Sys.time(), "] expression-audit: ", text)
  cat(line, "\n"); flush.console()
  cat(line, "\n", file="change.log", append=TRUE)
}
log_event("Loading original RNA object read-only.")
obj <- readRDS("data/raw/pbmc_67donor/pbmc_annotated_rawcounts.rds")
cells <- colnames(obj)
ref <- read.csv("data/website_exports/2026-09-23_v1/tables/single_cell_data.csv", colClasses="character", check.names=FALSE)
stopifnot(!anyDuplicated(cells), !anyDuplicated(ref$cell_id), setequal(cells, ref$cell_id))
rna <- GetAssayData(obj, assay="RNA", layer="data")
counts <- GetAssayData(obj, assay="RNA", layer="counts")
stopifnot(inherits(rna,"sparseMatrix"), identical(colnames(rna),cells), !anyDuplicated(rownames(rna)))
report <- list(cells=ncol(rna), genes=nrow(rna), data_class=class(rna), data_nnz=length(rna@x),
  counts_nnz=length(counts@x), data_range=range(rna@x), counts_range=range(counts@x),
  data_bytes=as.numeric(object.size(rna)), exact_cell_set=TRUE,
  commands=capture.output(str(obj@commands, max.level=2)),
  session=capture.output(sessionInfo()))
write_json(report, file.path(out,"source-audit.json"), pretty=TRUE, auto_unbox=TRUE)
log_event(paste("Verified source:",nrow(rna),"genes;",ncol(rna),"cells;",length(rna@x),"stored normalized values."))
