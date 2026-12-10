# 阶段5：大类内部重新聚类。只对T cell/Monocyte重跑(细胞构成因阶段3改判而变化)，
# NK cell/B cell子集与阶段1.5预演版完全一致(条码100%相同，已核实)，直接复用其结果，不重跑。
# resolution候选范围合并了预演版"先扫0.2-1.0再补扫0.02-0.15"两轮的经验，一次性扫低+中区间，
# 避免像之前一样先跑一轮偏高的默认值再回头补扫。
#
# 用法：Rscript 01_fine_clustering_generic.R <lineage_tag>
#   例：Rscript 01_fine_clustering_generic.R T_cell
#      Rscript 01_fine_clustering_generic.R Monocyte

# 数据根目录（原始工作区，含 rds 与 results/）由环境变量 AGENCRNA_ROOT 指定，见 configs/paths.example.env
PROJECT_ROOT <- Sys.getenv("AGENCRNA_ROOT")
if (!nzchar(PROJECT_ROOT)) stop("请先设置环境变量 AGENCRNA_ROOT")

library(Seurat)
library(harmony)
library(dplyr)

set.seed(42)
options(future.globals.maxSize = 4 * 1024^3)

args <- commandArgs(trailingOnly = TRUE)
lineage_tag <- args[1]

in_path  <- paste0(file.path(PROJECT_ROOT, "rerun/05_lineage_subsetting/results/subset_"), lineage_tag, ".rds")
out_dir  <- paste0(file.path(PROJECT_ROOT, "rerun/06_fine_clustering/results/"), lineage_tag)
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

resolution_candidates <- c(0.02, 0.05, 0.08, 0.1, 0.15, 0.2, 0.4, 0.6, 0.8, 1.0)

t0 <- Sys.time()
cat("=== 大类:", lineage_tag, "===\n")
cat("开始读取子集:", in_path, format(t0), "\n")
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

out_rds <- file.path(out_dir, paste0(lineage_tag, "_clustered.rds"))
saveRDS(seurat_obj, out_rds)
cat("\n已保存:", out_rds, "\n")

cat("\n全部完成，总用时:", format(Sys.time() - t0), "\n")
