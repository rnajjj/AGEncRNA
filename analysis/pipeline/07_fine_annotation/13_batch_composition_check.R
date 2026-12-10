# 数据根目录（原始工作区，含 rds 与 results/）由环境变量 AGENCRNA_ROOT 指定，见 configs/paths.example.env
PROJECT_ROOT <- Sys.getenv("AGENCRNA_ROOT")
if (!nzchar(PROJECT_ROOT)) stop("请先设置环境变量 AGENCRNA_ROOT")

library(Seurat)
library(dplyr)

t_obj <- readRDS(file.path(PROJECT_ROOT, "rerun/06_fine_clustering/results/T_cell/T_cell_clustered.rds"))
meta <- t_obj@meta.data[, c("RNA_snn_res.0.05", "batch", "sample_names", "percent.mt")]
colnames(meta)[1] <- "cluster"
meta$cluster <- as.character(meta$cluster)

for (cl in c("8", "10", "11", "12")) {
  sub <- meta[meta$cluster == cl, ]
  cat("\n簇", cl, "(n=", nrow(sub), ") 批次构成(前5):\n")
  print(head(sort(table(sub$batch), decreasing = TRUE), 5))
  cat("percent.mt=0的细胞占比:", round(100*mean(sub$percent.mt == 0), 1), "%\n")
}
