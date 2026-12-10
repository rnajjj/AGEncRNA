# Read-only extraction of website metadata from the final annotated Seurat object.
# Does not recompute clusters, labels, expression, or embeddings.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2L)
input <- normalizePath(args[[1]], mustWork = TRUE)
output <- args[[2]]
if (file.exists(output)) stop("Refusing to overwrite an existing metadata export")
cat("R version:", R.version.string, "\n")
cat("Reading final annotation object:", input, "\n")
flush.console()
obj <- readRDS(input)
md <- slot(obj, "meta.data")
required <- c("RNA_snn_res.0.05", "Cell_Type_L1", "Sub_cell_type", "personid", "age", "gender", "exp_names")
stopifnot(all(required %in% colnames(md)))
stopifnot(!anyDuplicated(rownames(md)))
export <- data.frame(cell_id = rownames(md), md[, required, drop = FALSE], check.names = FALSE)
names(export)[names(export) == "RNA_snn_res.0.05"] <- "coarse_cluster_res005"
rm(obj, md)
gc()
dir.create(dirname(output), recursive = TRUE, showWarnings = FALSE)
write.csv(export, output, row.names = FALSE, na = "", fileEncoding = "UTF-8")
cat("Exported rows:", nrow(export), "\n")
cat("Coarse clusters:", length(unique(export$coarse_cluster_res005)), "\n")
cat("Saved:", normalizePath(output), "\n")
