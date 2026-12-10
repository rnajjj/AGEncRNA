# 目的：验证"技术噪音簇"是否表现出低质量细胞的QC特征(nCount/nFeature/percent.mt偏低或偏高)，
# 以及样本/批次构成是否集中在已知batch109/110异常样本，作为12号脚本(排序假象排查)的补充证据。

# 数据根目录（原始工作区，含 rds 与 results/）由环境变量 AGENCRNA_ROOT 指定，见 configs/paths.example.env
PROJECT_ROOT <- Sys.getenv("AGENCRNA_ROOT")
if (!nzchar(PROJECT_ROOT)) stop("请先设置环境变量 AGENCRNA_ROOT")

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
  cat("大类:", lin$tag, "\n")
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
