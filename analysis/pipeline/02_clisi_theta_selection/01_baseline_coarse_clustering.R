# 目的：阶段1.5第2步的第一部分——在baseline空间(theta=0)上做粗分辨率聚类，
# 目标~6-8个簇，供后续用marker基因贴粗标签(兼作cLISI热身参考标签)。
#
# 设计说明：
# - 复用01_theta_grid阶段已保存的embedding_theta0_dims30.rds(30维)，不重新跑RunHarmony，节省约7分钟。
# - 先FindNeighbors一次(耗时步骤)，再对多个候选低resolution分别跑FindClusters(便宜，复用同一个neighbor graph)，
#   一次扫描找到产出簇数最接近6-8的resolution，避免多次重跑FindNeighbors。
# - k.param=50延续01阶段复现原始聚类时的参数，保持方法一致性。

# 数据根目录（原始工作区，含 rds 与 results/）由环境变量 AGENCRNA_ROOT 指定，见 configs/paths.example.env
PROJECT_ROOT <- Sys.getenv("AGENCRNA_ROOT")
if (!nzchar(PROJECT_ROOT)) stop("请先设置环境变量 AGENCRNA_ROOT")

library(Seurat)
library(dplyr)

set.seed(42)
options(future.globals.maxSize = 4 * 1024^3)  # 30维近邻计算通过future并行传输对象超过默认500MB上限，调到4GB

obj_path <- file.path(PROJECT_ROOT, "20250106harmony_decompressed.rds")
emb_path <- file.path(PROJECT_ROOT, "rerun/01_theta_grid/results/embedding_theta0_dims30.rds")
out_dir  <- file.path(PROJECT_ROOT, "rerun/02_clisi_theta_select/results")

resolution_candidates <- c(0.05, 0.1, 0.15, 0.2, 0.3, 0.4)

t0 <- Sys.time()
cat("开始读取Seurat对象:", format(t0), "\n")
seurat_obj <- readRDS(obj_path)
cat("读取完成，用时:", format(Sys.time() - t0), "\n")

cat("读取theta0(30维)embedding:", emb_path, "\n")
emb_theta0 <- readRDS(emb_path)
stopifnot(identical(rownames(emb_theta0), colnames(seurat_obj)))

seurat_obj[["harmony_theta0_baseline"]] <- CreateDimReducObject(
  embeddings = emb_theta0,
  key = "thetabase_",
  assay = DefaultAssay(seurat_obj)
)

cat("\n开始FindNeighbors(reduction=harmony_theta0_baseline, dims=1:30, k.param=50)\n")
t_nn <- Sys.time()
seurat_obj <- FindNeighbors(seurat_obj, reduction = "harmony_theta0_baseline", dims = 1:30, k.param = 50)
cat("FindNeighbors完成，用时:", format(Sys.time() - t_nn), "\n")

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
write.csv(summary_df, file.path(out_dir, "coarse_resolution_scan.csv"), row.names = FALSE)

cat("\n=== resolution扫描结果 ===\n")
print(summary_df)

saveRDS(seurat_obj, file.path(out_dir, "baseline_theta0_coarse_candidates.rds"))
cat("\n已保存:", file.path(out_dir, "baseline_theta0_coarse_candidates.rds"), "\n")

cat("\n全部完成，总用时:", format(Sys.time() - t0), "\n")
