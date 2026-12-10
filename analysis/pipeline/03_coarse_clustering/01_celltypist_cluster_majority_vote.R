# 目的：阶段2/3衔接。selected_theta=0，阶段1.5预演版的18簇(res=0.05)聚类结果沿用为阶段2正式产出
# (聚类参数已与阶段2计划一致，theta0+dims1:30+k.param50+resolution 0.05，不重新跑聚类，见change.log
# 2026-08-19说明)。本脚本执行阶段3新流程第一步：把已跑好的CellTypist逐细胞L1预测(rerun/celltypist_test/)
# 按簇(RNA_snn_res.0.05)做众数投票，与阶段1.5已有的marker+SingleR判断(coarse_L1_marker_vs_singleR_comparison.csv)
# 交叉对比，产出阶段3正式的簇级别判定依据表。

# 数据根目录（原始工作区，含 rds 与 results/）由环境变量 AGENCRNA_ROOT 指定，见 configs/paths.example.env
PROJECT_ROOT <- Sys.getenv("AGENCRNA_ROOT")
if (!nzchar(PROJECT_ROOT)) stop("请先设置环境变量 AGENCRNA_ROOT")

library(Seurat)
library(dplyr)

t0 <- Sys.time()

cat("读取聚类meta.data(取RNA_snn_res.0.05簇标签)...\n")
obj <- readRDS(file.path(PROJECT_ROOT, "rerun/02_clisi_theta_select/results/baseline_theta0_coarse_annotated.rds"))
cluster_meta <- data.frame(
  barcode = rownames(obj@meta.data),
  cluster = obj@meta.data[["RNA_snn_res.0.05"]],
  marker_singleR_L1 = obj@meta.data[["Cell_Type_L1"]]
)
rm(obj); gc()
cat("聚类meta读取完成，用时:", format(Sys.time() - t0), "，细胞数:", nrow(cluster_meta), "\n")

cat("读取CellTypist逐细胞预测...\n")
ct_pred <- read.csv(file.path(PROJECT_ROOT, "rerun/celltypist_test/results/celltypist_predictions_per_cell.csv"),
                     row.names = 1)
ct_pred$barcode <- rownames(ct_pred)
cat("CellTypist预测读取完成，细胞数:", nrow(ct_pred), "\n")

merged <- merge(cluster_meta, ct_pred[, c("barcode", "celltypist_L1", "celltypist_L1_conf",
                                           "celltypist_L2", "celltypist_L3")],
                 by = "barcode")
cat("合并后细胞数:", nrow(merged), "(应等于630979，若不等说明barcode不完全匹配)\n")

# 每个簇：CellTypist L1众数标签 + 占比 + 平均置信度
cluster_summary <- merged %>%
  group_by(cluster) %>%
  summarise(
    n_cells = n(),
    celltypist_majority_L1 = names(sort(table(celltypist_L1), decreasing = TRUE))[1],
    celltypist_majority_frac = max(table(celltypist_L1)) / n(),
    celltypist_mean_conf = mean(celltypist_L1_conf),
    marker_singleR_L1 = unique(marker_singleR_L1)[1],
    .groups = "drop"
  ) %>%
  arrange(as.numeric(as.character(cluster)))

# 读取已有的marker+SingleR簇级判断表做对照
old_comparison <- read.csv(file.path(PROJECT_ROOT, "rerun/02_clisi_theta_select/results/coarse_L1_marker_vs_singleR_comparison.csv"))
old_comparison$cluster <- as.character(old_comparison$cluster)
cluster_summary$cluster <- as.character(cluster_summary$cluster)

final_table <- merge(cluster_summary, old_comparison[, c("cluster", "singleR_label")], by = "cluster")
final_table <- final_table[order(as.numeric(final_table$cluster)), ]

# 三方一致性判断: CellTypist众数占比是否>=70%，以及CellTypist与marker/SingleR是否一致
# (仅做粗略字符串层面提示，实际归类是否一致需要人工核对标签体系差异，比如
#  CellTypist "Erythrocyte" vs 本项目 "RBC/Erythroid"，CellTypist无独立pDC/Basophil标签等)
final_table$celltypist_confident <- final_table$celltypist_majority_frac >= 0.70

write.csv(final_table,
          file.path(PROJECT_ROOT, "rerun/03_coarse_clustering/results/cluster_annotation_3way_comparison.csv"),
          row.names = FALSE)

cat("\n=== 阶段3簇级三方对照表(CellTypist众数 / marker+SingleR / SingleR原始标签) ===\n")
print(final_table, width = 200)

cat("\n低置信度簇(CellTypist众数占比<70%，需人工/marker复核):\n")
print(final_table[!final_table$celltypist_confident, c("cluster", "n_cells", "celltypist_majority_L1",
                                                          "celltypist_majority_frac", "marker_singleR_L1")])

cat("\n全部完成，总用时:", format(Sys.time() - t0), "\n")
