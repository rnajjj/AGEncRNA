# Lossless gene-oriented export of the existing RNA data layer; no reanalysis.
Sys.setenv(LC_ALL="C", LANG="C")
.libPaths(c(normalizePath("local_env/R-library"), .libPaths()))
suppressPackageStartupMessages({library(Seurat); library(Matrix); library(jsonlite)})
out <- "data/website_exports/2026-09-25_expression_v1"
if (dir.exists(out)) stop("Output already exists; refusing overwrite")
dir.create(out, recursive=TRUE)
log_event <- function(text) {
  line <- paste0("[", Sys.time(), "] expression-export: ", text)
  cat(line,"\n"); flush.console(); cat(line,"\n",file="change.log",append=TRUE)
}
log_event("Loading source read-only; export all RNA features and cells.")
obj <- readRDS("data/raw/pbmc_67donor/pbmc_annotated_rawcounts.rds")
rna <- GetAssayData(obj, assay="RNA", layer="data")
counts <- GetAssayData(obj, assay="RNA", layer="counts")
cells <- colnames(rna); genes <- rownames(rna)
ref <- read.csv("data/website_exports/2026-09-23_v1/tables/single_cell_data.csv",colClasses="character")
stopifnot(ncol(rna)==607079, nrow(rna)==43459, !anyDuplicated(cells), !anyDuplicated(genes),
          identical(colnames(counts),cells), identical(rownames(counts),genes),setequal(cells,ref$cell_id))
sample_cols <- unique(as.integer(seq(1,ncol(rna),length.out=101)))
expected <- counts[,sample_cols,drop=FALSE]
for (j in seq_len(ncol(expected))) {
  ix <- seq.int(expected@p[j]+1L, expected@p[j+1L])
  if(expected@p[j+1L]>expected@p[j]) expected@x[ix] <- log1p(expected@x[ix]/sum(expected@x[ix])*10000)
}
max_error <- max(abs(expected-rna[,sample_cols,drop=FALSE]))
stopifnot(max_error < 1e-10)
write_json(list(cells=length(cells),genes=length(genes),nonzero=length(rna@x),
  assay="RNA",layer="data",normalization="log1p(count / cell_total_counts * 10000)",
  normalization_check_cells=length(sample_cols),normalization_max_error=max_error,
  command=capture.output(str(obj@commands$NormalizeData.RNA)),
  source="data/raw/pbmc_67donor/pbmc_annotated_rawcounts.rds",exact_cell_set=TRUE,
  format="gene-major blocks; each gene uint32 zero-based cell indices followed by float64 values; little endian"),
  file.path(out,"manifest.json"),pretty=TRUE,auto_unbox=TRUE,digits=16)
witness_genes <- intersect(c("CD3D","MS4A1","MALAT1","CD14","NKG7","XIST"),genes)
witness <- expand.grid(gene=witness_genes,cell_id=cells[sample_cols],stringsAsFactors=FALSE)
witness$value <- as.vector(as.matrix(rna[witness_genes,sample_cols,drop=FALSE]))
write.csv(witness,file.path(out,"witness.csv"),row.names=FALSE)
write.table(data.frame(cell_id=cells),file.path(out,"cells.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
rm(obj,counts,expected,ref); gc()
log_event("Normalization verified on 101 complete cells; transposing sparse matrix for gene-oriented export.")
by_gene <- t(rna)
rm(rna); gc()
stopifnot(inherits(by_gene,"dgCMatrix"))
nnz <- diff(by_gene@p)
write.table(data.frame(gene=genes,nnz=nnz),file.path(out,"genes.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
con <- file(file.path(out,"values.bin"),"wb")
for (j in seq_along(genes)) {
  if (nnz[j]>0L) {
    ix <- seq.int(by_gene@p[j]+1L,by_gene@p[j+1L])
    ids <- by_gene@i[ix]; values <- by_gene@x[ix]
    stopifnot(all(is.finite(values)),all(values>0),!is.unsorted(ids,strictly=TRUE))
    writeBin(ids,con,size=4,endian="little")
    writeBin(values,con,size=8,endian="little")
  }
  if (j %% 5000L==0L) log_event(paste("Exported",j,"of",length(genes),"genes"))
}
close(con)
stopifnot(file.info(file.path(out,"values.bin"))$size==sum(as.double(nnz))*12)
writeLines("Complete lossless RNA data export",file.path(out,"COMPLETE"))
log_event("Export COMPLETE; original object and all existing releases unchanged.")
