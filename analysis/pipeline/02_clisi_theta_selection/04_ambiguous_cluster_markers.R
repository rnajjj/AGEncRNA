# 目的：18个簇(res=0.05, theta=0 baseline)里有6个簇(5/9/10/12/13/16，共52,379细胞)
# 对经典谱系marker(CD3D/E, CD19/MS4A1, NCAM1/NKG7, CD14/FCGR3A, FCER1A, PPBP, HBB)均无明显信号，
# 无法用这套marker判断谱系。此脚本对这6个簇分别跑FindMarkers(vs其余全部细胞)，
# 全转录组找差异表达基因，看能否找到其他marker基因辅助定性。
#
# 说明：presto包未安装，用Seurat默认wilcox检验(631k细胞规模，逐簇跑，非全部18个簇一起跑，
# 减少计算量；每个簇只需跟"其余全部细胞"比较一次，不需要跟其他17个簇两两比较)。

# 数据根目录（原始工作区，含 rds 与 results/）由环境变量 AGENCRNA_ROOT 指定，见 configs/paths.example.env
PROJECT_ROOT <- Sys.getenv("AGENCRNA_ROOT")
if (!nzchar(PROJECT_ROOT)) stop("请先设置环境变量 AGENCRNA_ROOT")

library(Seurat)
library(dplyr)

set.seed(42)

in_path  <- file.path(PROJECT_ROOT, "rerun/02_clisi_theta_select/results/baseline_theta0_coarse_candidates.rds")
out_dir  <- file.path(PROJECT_ROOT, "rerun/02_clisi_theta_select/results")

ambiguous_clusters <- c("5", "9", "10", "12", "13", "16")

t0 <- Sys.time()
cat("开始读取已保存对象:", format(t0), "\n")
seurat_obj <- readRDS(in_path)
cat("读取完成，用时:", format(Sys.time() - t0), "\n")

Idents(seurat_obj) <- "RNA_snn_res.0.05"

all_markers <- list()
for (cl in ambiguous_clusters) {
  t_cl <- Sys.time()
  cat("\n=== 簇", cl, "vs 其余全部细胞 ===\n")
  n_cells <- sum(Idents(seurat_obj) == cl)
  cat("该簇细胞数:", n_cells, "\n")

  markers <- FindMarkers(seurat_obj, ident.1 = cl, ident.2 = NULL,
                          only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25,
                          test.use = "wilcox")
  markers$gene <- rownames(markers)
  markers$cluster <- cl
  markers <- markers %>% arrange(desc(avg_log2FC))
  all_markers[[cl]] <- markers

  top20 <- head(markers, 20)
  cat("Top 20基因(按avg_log2FC排序):\n")
  print(top20[, c("gene", "avg_log2FC", "pct.1", "pct.2", "p_val_adj")])

  cat("用时:", format(Sys.time() - t_cl), "\n")
}

combined <- do.call(rbind, all_markers)
write.csv(combined, file.path(out_dir, "ambiguous_clusters_markers_full.csv"), row.names = FALSE)

top20_combined <- do.call(rbind, lapply(all_markers, head, 20))
write.csv(top20_combined, file.path(out_dir, "ambiguous_clusters_markers_top20.csv"), row.names = FALSE)

cat("\n结果已保存: ambiguous_clusters_markers_full.csv / ambiguous_clusters_markers_top20.csv\n")
cat("\n全部完成，总用时:", format(Sys.time() - t0), "\n")
