# 目的：01_baseline_coarse_clustering.R测试的resolution=0.05-0.4全部产出18-40个簇，
# 远超目标~6-8个粗类。复用已保存对象里的SNN图(不重新跑FindNeighbors，省约7.7分钟)，
# 追加更低的resolution候选继续扫描。

# 数据根目录（原始工作区，含 rds 与 results/）由环境变量 AGENCRNA_ROOT 指定，见 configs/paths.example.env
PROJECT_ROOT <- Sys.getenv("AGENCRNA_ROOT")
if (!nzchar(PROJECT_ROOT)) stop("请先设置环境变量 AGENCRNA_ROOT")

library(Seurat)
library(dplyr)

set.seed(42)
options(future.globals.maxSize = 4 * 1024^3)

in_path  <- file.path(PROJECT_ROOT, "rerun/02_clisi_theta_select/results/baseline_theta0_coarse_candidates.rds")
out_dir  <- file.path(PROJECT_ROOT, "rerun/02_clisi_theta_select/results")

resolution_candidates <- c(0.005, 0.01, 0.02, 0.03)

t0 <- Sys.time()
cat("开始读取已保存对象(含SNN图):", format(t0), "\n")
seurat_obj <- readRDS(in_path)
cat("读取完成，用时:", format(Sys.time() - t0), "\n")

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
write.csv(summary_df, file.path(out_dir, "coarse_resolution_scan_lowres.csv"), row.names = FALSE)

cat("\n=== 低resolution扫描结果 ===\n")
print(summary_df)

saveRDS(seurat_obj, file.path(out_dir, "baseline_theta0_coarse_candidates.rds"))
cat("\n已更新:", file.path(out_dir, "baseline_theta0_coarse_candidates.rds"), "\n")

cat("\n全部完成，总用时:", format(Sys.time() - t0), "\n")
