# 目的：在 20250106harmony.rds.gz（Harmony整合后、聚类前）上，
# 按论文实际使用的参数原样复现一次聚类，作为后续诊断"young独有簇"的基准。
# 参数来源：高标准过滤数据harmony整合.R 第648-666行
#   FindNeighbors(reduction = "harmony", dims = 1:10, k.param = 50)
#   FindClusters(resolution = 1)
#   RunUMAP(reduction = "harmony", dims = 1:10)

# 数据根目录（原始工作区，含 rds 与 results/）由环境变量 AGENCRNA_ROOT 指定，见 configs/paths.example.env
PROJECT_ROOT <- Sys.getenv("AGENCRNA_ROOT")
if (!nzchar(PROJECT_ROOT)) stop("请先设置环境变量 AGENCRNA_ROOT")

library(Seurat)
library(dplyr)
library(ggplot2)

# 注意：R在本机处理路径中的中文字符时会出错(file connection乱码)，
# 所以R脚本一律通过 <AGENCRNA_ROOT> （指向本项目文件夹的ASCII路径junction）访问文件
# 注意2：原始 .rds.gz 文件是双重gzip压缩(saveRDS自带一层 + 外层又gzip了一次)，
# readRDS只会自动解一层，所以已提前用命令行 gzip -dc两次 解压成普通的 .rds 文件
src_path <- file.path(PROJECT_ROOT, "20250106harmony_decompressed.rds")
out_dir  <- file.path(PROJECT_ROOT, "test/01_reproduce_original_clustering/results")
log_dir  <- file.path(PROJECT_ROOT, "test/01_reproduce_original_clustering/logs")

t0 <- Sys.time()
cat("开始读取:", format(t0), "\n")

seurat_obj <- readRDS(src_path)

cat("读取完成，用时:", format(Sys.time() - t0), "\n")
cat("对象大小 (GB):", format(object.size(seurat_obj), units = "GB"), "\n")

# 确认 pca 和 harmony 两个 reduction 是否都还在
cat("现有 reductions:", paste(names(seurat_obj@reductions), collapse = ", "), "\n")
if (!"pca" %in% names(seurat_obj@reductions)) {
  warning("pca reduction 不存在！theta 梯度测试(03阶段)将无法直接复用此文件，需要重新确认上游步骤。")
}

cat("细胞数:", ncol(seurat_obj), "\n")
cat("meta.data 列名:", paste(colnames(seurat_obj@meta.data), collapse = ", "), "\n")

# 复现聚类
seurat_obj <- FindNeighbors(seurat_obj, reduction = "harmony", dims = 1:10, k.param = 50)
seurat_obj <- FindClusters(seurat_obj, resolution = 1)
seurat_obj <- RunUMAP(seurat_obj, reduction = "harmony", dims = 1:10)

cat("聚类完成，簇数量:", length(unique(Idents(seurat_obj))), "\n")
print(table(Idents(seurat_obj)))

# 保存复现后的对象，供02/03阶段直接读取，避免重复读取5.6GB原始文件
saveRDS(seurat_obj, file = file.path(out_dir, "reproduced_clustered_obj.rds"))

# 保存基础UMAP图（按聚类、按批次、按年龄组分别上色），用于快速目视检查
p1 <- DimPlot(seurat_obj, reduction = "umap", label = TRUE, pt.size = 0.3) + ggtitle("Clusters")
ggsave(file.path(out_dir, "umap_by_cluster.png"), p1, width = 9, height = 7, dpi = 300)

if ("batch" %in% colnames(seurat_obj@meta.data)) {
  p2 <- DimPlot(seurat_obj, reduction = "umap", group.by = "batch", pt.size = 0.3) + ggtitle("Batch")
  ggsave(file.path(out_dir, "umap_by_batch.png"), p2, width = 9, height = 7, dpi = 300)
}

if ("age" %in% colnames(seurat_obj@meta.data)) {
  seurat_obj$age_numeric <- suppressWarnings(as.numeric(as.character(seurat_obj$age)))
  p3 <- FeaturePlot(seurat_obj, features = "age_numeric", pt.size = 0.3) + ggtitle("Age (numeric)")
  ggsave(file.path(out_dir, "umap_by_age.png"), p3, width = 9, height = 7, dpi = 300)
}

if ("agegroup" %in% colnames(seurat_obj@meta.data)) {
  p4 <- DimPlot(seurat_obj, reduction = "umap", group.by = "agegroup", pt.size = 0.3) + ggtitle("Age group")
  ggsave(file.path(out_dir, "umap_by_agegroup.png"), p4, width = 9, height = 7, dpi = 300)
}

# 每个簇按 agegroup 的组成比例，用于人工目视挑出"young独有簇"候选
if ("agegroup" %in% colnames(seurat_obj@meta.data)) {
  comp_table <- seurat_obj@meta.data %>%
    count(seurat_clusters, agegroup) %>%
    group_by(seurat_clusters) %>%
    mutate(pct = n / sum(n) * 100) %>%
    ungroup()
  write.csv(comp_table, file.path(out_dir, "cluster_by_agegroup_composition.csv"), row.names = FALSE)
}

cat("全部完成，总用时:", format(Sys.time() - t0), "\n")
