# 目的：对T cell大类子集(337341细胞)单独重新聚类，为精细注释(CD4/CD8/naive/effector等亚型)铺路。
# 对应plan.log阶段5的做法，同时这批结果也是阶段1.5第2步还欠的Sub_cell_type标签来源。
#
# 设计说明：
# - 不复用全局PCA/Harmony embedding，大类内部重新做FindVariableFeatures→ScaleData→RunPCA→RunHarmony，
#   因为全局HVG是为了区分T/B/NK/Mono这种大类差异选的，不一定适合捕捉T细胞内部CD4/CD8/naive/effector这种细粒度差异。
# - RunHarmony用group.by.vars="batch", theta=0，与阶段1.5粗分类用的baseline保持一致(见01_theta_grid_test.R)。
# - FindNeighbors k.param=50，延续全流程一致的参数选择。
# - resolution先扫一轮候选，同03/04脚本的做法一样，扫完再人工挑一个合理的分辨率做后续marker/SingleR注释。

# 数据根目录（原始工作区，含 rds 与 results/）由环境变量 AGENCRNA_ROOT 指定，见 configs/paths.example.env
PROJECT_ROOT <- Sys.getenv("AGENCRNA_ROOT")
if (!nzchar(PROJECT_ROOT)) stop("请先设置环境变量 AGENCRNA_ROOT")

library(Seurat)
library(harmony)
library(dplyr)

set.seed(42)
options(future.globals.maxSize = 4 * 1024^3)

in_path  <- file.path(PROJECT_ROOT, "rerun/02_clisi_theta_select/results/lineage_subsets/subset_T_cell.rds")
out_dir  <- file.path(PROJECT_ROOT, "rerun/02_clisi_theta_select/results/fine_clustering/T_cell")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

resolution_candidates <- c(0.2, 0.4, 0.6, 0.8, 1.0)

t0 <- Sys.time()
cat("开始读取T cell子集:", format(t0), "\n")
seurat_obj <- readRDS(in_path)
cat("读取完成，用时:", format(Sys.time() - t0), "，细胞数:", ncol(seurat_obj), "\n")

cat("\n开始FindVariableFeatures...\n")
t_step <- Sys.time()
seurat_obj <- FindVariableFeatures(seurat_obj, selection.method = "vst", nfeatures = 2000)
cat("完成，用时:", format(Sys.time() - t_step), "\n")

cat("\n开始ScaleData...\n")
t_step <- Sys.time()
seurat_obj <- ScaleData(seurat_obj, features = VariableFeatures(seurat_obj))
cat("完成，用时:", format(Sys.time() - t_step), "\n")

cat("\n开始RunPCA(npcs=30)...\n")
t_step <- Sys.time()
seurat_obj <- RunPCA(seurat_obj, features = VariableFeatures(seurat_obj), npcs = 30)
cat("完成，用时:", format(Sys.time() - t_step), "\n")

cat("\n开始RunHarmony(group.by.vars=batch, theta=0)...\n")
t_step <- Sys.time()
seurat_obj <- RunHarmony(seurat_obj, group.by.vars = "batch", theta = 0, dims.use = 1:30)
cat("完成，用时:", format(Sys.time() - t_step), "\n")

cat("\n开始FindNeighbors(reduction=harmony, dims=1:30, k.param=50)...\n")
t_step <- Sys.time()
seurat_obj <- FindNeighbors(seurat_obj, reduction = "harmony", dims = 1:30, k.param = 50)
cat("完成，用时:", format(Sys.time() - t_step), "\n")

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
write.csv(summary_df, file.path(out_dir, "resolution_scan.csv"), row.names = FALSE)
cat("\n=== resolution扫描结果 ===\n")
print(summary_df)

cat("\n开始RunUMAP...\n")
t_step <- Sys.time()
seurat_obj <- RunUMAP(seurat_obj, reduction = "harmony", dims = 1:30)
cat("完成，用时:", format(Sys.time() - t_step), "\n")

saveRDS(seurat_obj, file.path(out_dir, "Tcell_clustered.rds"))
cat("\n已保存:", file.path(out_dir, "Tcell_clustered.rds"), "\n")

cat("\n全部完成，总用时:", format(Sys.time() - t0), "\n")
