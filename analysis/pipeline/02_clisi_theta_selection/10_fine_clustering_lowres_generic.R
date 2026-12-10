# 目的：08/09脚本的resolution候选(0.2-1.0)对B cell/NK cell/Monocyte来说定高了，
# 最低的0.2都给出15+个簇，远超生物学上合理的亚型数量。复用已保存对象里的SNN图，
# 追加更低的resolution候选(0.02/0.05/0.08/0.1/0.15)，不重新跑PCA/Harmony/FindNeighbors。
# 用法：Rscript 10_fine_clustering_lowres_generic.R <lineage_tag> [file_prefix]
# file_prefix可选，默认等于lineage_tag；T cell的文件前缀是"Tcell"(08脚本历史命名，无下划线)，
# 而目录名是"T_cell"(有下划线)，两者不一致，所以需要这个参数覆盖。

# 数据根目录（原始工作区，含 rds 与 results/）由环境变量 AGENCRNA_ROOT 指定，见 configs/paths.example.env
PROJECT_ROOT <- Sys.getenv("AGENCRNA_ROOT")
if (!nzchar(PROJECT_ROOT)) stop("请先设置环境变量 AGENCRNA_ROOT")

library(Seurat)
library(dplyr)

set.seed(42)
options(future.globals.maxSize = 4 * 1024^3)

args <- commandArgs(trailingOnly = TRUE)
lineage_tag <- args[1]
file_prefix <- ifelse(length(args) >= 2, args[2], lineage_tag)

in_path <- paste0(file.path(PROJECT_ROOT, "rerun/02_clisi_theta_select/results/fine_clustering/"), lineage_tag, "/", file_prefix, "_clustered.rds")
out_dir <- paste0(file.path(PROJECT_ROOT, "rerun/02_clisi_theta_select/results/fine_clustering/"), lineage_tag)

resolution_candidates <- c(0.02, 0.05, 0.08, 0.1, 0.15)

t0 <- Sys.time()
cat("=== 大类:", lineage_tag, "低resolution补扫 ===\n")
cat("开始读取已聚类对象:", in_path, format(t0), "\n")
seurat_obj <- readRDS(in_path)
cat("读取完成，用时:", format(Sys.time() - t0), "，细胞数:", ncol(seurat_obj), "\n")

res_summary <- list()
for (res in resolution_candidates) {
  t_res <- Sys.time()
  seurat_obj <- FindClusters(seurat_obj, resolution = res, algorithm = 1)
  col_name <- paste0("RNA_snn_res.", res)
  n_clusters <- length(unique(seurat_obj@meta.data[[col_name]]))
  cat("resolution =", res, " -> ", n_clusters, "个簇，用时:", format(Sys.time() - t_res), "\n")
  res_summary[[as.character(res)]] <- data.frame(resolution = res, n_clusters = n_clusters)
}
summary_df <- do.call(rbind, res_summary)
rownames(summary_df) <- NULL
write.csv(summary_df, file.path(out_dir, "resolution_scan_lowres.csv"), row.names = FALSE)
cat("\n=== 低resolution扫描结果 ===\n")
print(summary_df)

out_rds <- file.path(out_dir, paste0(file_prefix, "_clustered.rds"))
saveRDS(seurat_obj, out_rds)
cat("\n已更新:", out_rds, "\n")

cat("\n全部完成，总用时:", format(Sys.time() - t0), "\n")
