# Purpose: verify whether the "technical-noise clusters" show QC features of low-quality cells (nCount/nFeature/percent.mt low or high),
# and whether the sample/batch composition is concentrated in the known abnormal batch109/110 samples, as supplementary evidence for script 12 (checking the ranking artifact).

# Data root (original workspace with the rds files and results/) is set by the AGENCRNA_ROOT environment variable; see configs/paths.example.env
PROJECT_ROOT <- Sys.getenv("AGENCRNA_ROOT")
if (!nzchar(PROJECT_ROOT)) stop("Please set the AGENCRNA_ROOT environment variable first")

library(Seurat)
library(dplyr)

lineages <- list(
  list(tag = "T_cell",  prefix = "Tcell",    res = "0.05", clusters = c("0","1","2","3","4","5","6","7","8","9","10","11"), tech = c("0","5","6","8")),
  list(tag = "Monocyte", prefix = "Monocyte", res = "0.02", clusters = as.character(0:6), tech = c("2","3","5")),
  list(tag = "NK_cell",  prefix = "NK_cell",  res = "0.05", clusters = as.character(0:6), tech = c("6")),
  list(tag = "B_cell",   prefix = "B_cell",   res = "0.05", clusters = as.character(0:6), tech = c("3"))
)

for (lin in lineages) {
  cat("\n============================================================\n")
  cat("Major class:", lin$tag, "\n")
  in_path <- paste0(file.path(PROJECT_ROOT, "rerun/02_clisi_theta_select/results/fine_clustering/"), lin$tag, "/", lin$prefix, "_clustered.rds")
  seurat_obj <- readRDS(in_path)
  res_col <- paste0("RNA_snn_res.", lin$res)
  meta <- seurat_obj@meta.data
  meta$cluster <- as.character(meta[[res_col]])

  qc_summary <- meta %>%
    group_by(cluster) %>%
    summarise(n_cells = n(),
              median_nCount = median(nCount_RNA),
              median_nFeature = median(nFeature_RNA),
              median_pct_mt = median(percent.mt),
              n_batches = n_distinct(batch),
              top_batch = names(sort(table(batch), decreasing=TRUE))[1],
              top_batch_pct = round(100*max(table(batch))/n(),1)) %>%
    mutate(is_tech = cluster %in% lin$tech) %>%
    arrange(desc(n_cells))

  print(as.data.frame(qc_summary))
  rm(seurat_obj, meta)
  gc()
}
