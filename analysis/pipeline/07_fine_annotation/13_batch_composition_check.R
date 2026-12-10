# Data root (original workspace with the rds files and results/) is set by the AGENCRNA_ROOT environment variable; see configs/paths.example.env
PROJECT_ROOT <- Sys.getenv("AGENCRNA_ROOT")
if (!nzchar(PROJECT_ROOT)) stop("Please set the AGENCRNA_ROOT environment variable first")

library(Seurat)
library(dplyr)

t_obj <- readRDS(file.path(PROJECT_ROOT, "rerun/06_fine_clustering/results/T_cell/T_cell_clustered.rds"))
meta <- t_obj@meta.data[, c("RNA_snn_res.0.05", "batch", "sample_names", "percent.mt")]
colnames(meta)[1] <- "cluster"
meta$cluster <- as.character(meta$cluster)

for (cl in c("8", "10", "11", "12")) {
  sub <- meta[meta$cluster == cl, ]
  cat("\nCluster", cl, "(n=", nrow(sub), ") batch composition (top 5):\n")
  print(head(sort(table(sub$batch), decreasing = TRUE), 5))
  cat("Fraction of cells with percent.mt=0:", round(100*mean(sub$percent.mt == 0), 1), "%\n")
}
