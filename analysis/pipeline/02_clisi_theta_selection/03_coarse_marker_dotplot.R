# 目的：阶段1.5第2步——对已算好的18个簇(resolution=0.05, theta=0 baseline)
# 用经典谱系marker基因(与plan.log阶段3计划一致)核对表达模式，
# 供人工判断如何把18个簇合并成~6个粗类(临时标签，供后续cLISI计算用，非最终注释)。
#
# 设计说明：
# - 复用baseline_theta0_coarse_candidates.rds里已算好的RNA_snn_res.0.05列(18个簇)，不重新聚类。
# - 只看经典marker基因的DotPlot，不跑全转录组FindAllMarkers(临时标签不需要，且631k细胞跑全基因组差异表达耗时很长)。
# - marker基因列表来自plan.log阶段3: T细胞(CD3D/CD3E)、B细胞(CD19/MS4A1)、NK细胞(NCAM1/NKG7)、
#   单核细胞(CD14/FCGR3A)、树突状细胞(FCER1A)、血小板(PPBP)、红细胞/血红蛋白(HBB)。

# 数据根目录（原始工作区，含 rds 与 results/）由环境变量 AGENCRNA_ROOT 指定，见 configs/paths.example.env
PROJECT_ROOT <- Sys.getenv("AGENCRNA_ROOT")
if (!nzchar(PROJECT_ROOT)) stop("请先设置环境变量 AGENCRNA_ROOT")

library(Seurat)
library(dplyr)
library(ggplot2)

set.seed(42)

in_path  <- file.path(PROJECT_ROOT, "rerun/02_clisi_theta_select/results/baseline_theta0_coarse_candidates.rds")
out_dir  <- file.path(PROJECT_ROOT, "rerun/02_clisi_theta_select/results")

markers <- c("CD3D", "CD3E", "CD19", "MS4A1", "NCAM1", "NKG7",
             "CD14", "FCGR3A", "FCER1A", "PPBP", "HBB")

t0 <- Sys.time()
cat("开始读取已保存对象:", format(t0), "\n")
seurat_obj <- readRDS(in_path)
cat("读取完成，用时:", format(Sys.time() - t0), "\n")

Idents(seurat_obj) <- "RNA_snn_res.0.05"
cat("使用RNA_snn_res.0.05作为cluster标签，簇数:", length(unique(Idents(seurat_obj))), "\n")

markers_present <- intersect(markers, rownames(seurat_obj))
markers_missing  <- setdiff(markers, rownames(seurat_obj))
cat("marker基因在对象中存在:", paste(markers_present, collapse = ", "), "\n")
if (length(markers_missing) > 0) {
  cat("marker基因缺失(未在rownames中找到):", paste(markers_missing, collapse = ", "), "\n")
}

# 每个簇的细胞数
cluster_sizes <- table(Idents(seurat_obj))
write.csv(as.data.frame(cluster_sizes), file.path(out_dir, "coarse18_cluster_sizes.csv"), row.names = FALSE)
cat("\n各簇细胞数已保存: coarse18_cluster_sizes.csv\n")

# DotPlot数据(平均表达+表达比例)，导出成表方便人工核对
dp <- DotPlot(seurat_obj, features = markers_present)
dp_data <- dp$data
write.csv(dp_data, file.path(out_dir, "coarse18_marker_dotplot_data.csv"), row.names = FALSE)
cat("DotPlot底层数据已保存: coarse18_marker_dotplot_data.csv\n")

p <- dp + RotatedAxis() + ggtitle("18 clusters (res=0.05, theta=0 baseline) x classic lineage markers")
ggsave(file.path(out_dir, "coarse18_marker_dotplot.png"), p, width = 10, height = 8, dpi = 150)
cat("DotPlot图已保存: coarse18_marker_dotplot.png\n")

cat("\n全部完成，总用时:", format(Sys.time() - t0), "\n")
