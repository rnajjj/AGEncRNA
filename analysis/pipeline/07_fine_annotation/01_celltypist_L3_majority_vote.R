# 阶段6第一步：对4个大类各自选定的精细聚类结果，做CellTypist L3(71标签)逐细胞预测的
# 簇级众数投票。复用rerun/celltypist_test/已经跑好的逐细胞L1/L2/L3预测(同一个baseline
# 对象，barcode完全一致)，不需要重新跑CellTypist模型。
#
# 选定resolution(已与用户确认，2026-08-20)：
#   T_cell: res=0.05 (14簇，沿用阶段5预演版验证过的粒度)
#   Monocyte: res=0.02 (6簇，匹配AIFI L3已知约5-6个单核亚型)
#   NK_cell: res=0.05 (7簇，子集未变，直接复用阶段1.5预演版聚类结果)
#   B_cell: res=0.05 (7簇，子集未变，直接复用阶段1.5预演版聚类结果)

# 数据根目录（原始工作区，含 rds 与 results/）由环境变量 AGENCRNA_ROOT 指定，见 configs/paths.example.env
PROJECT_ROOT <- Sys.getenv("AGENCRNA_ROOT")
if (!nzchar(PROJECT_ROOT)) stop("请先设置环境变量 AGENCRNA_ROOT")

library(Seurat)
library(dplyr)

t0 <- Sys.time()

lineages <- list(
  list(tag = "T_cell", path = file.path(PROJECT_ROOT, "rerun/06_fine_clustering/results/T_cell/T_cell_clustered.rds"), res = "0.05"),
  list(tag = "Monocyte", path = file.path(PROJECT_ROOT, "rerun/06_fine_clustering/results/Monocyte/Monocyte_clustered.rds"), res = "0.02"),
  list(tag = "NK_cell", path = file.path(PROJECT_ROOT, "rerun/02_clisi_theta_select/results/fine_clustering/NK_cell/NK_cell_clustered.rds"), res = "0.05"),
  list(tag = "B_cell", path = file.path(PROJECT_ROOT, "rerun/02_clisi_theta_select/results/fine_clustering/B_cell/B_cell_clustered.rds"), res = "0.05")
)

cat("读取CellTypist逐细胞预测(复用rerun/celltypist_test/结果)...\n")
ct_pred <- read.csv(file.path(PROJECT_ROOT, "rerun/celltypist_test/results/celltypist_predictions_per_cell.csv"), row.names = 1)
ct_pred$barcode <- rownames(ct_pred)
cat("CellTypist预测细胞数:", nrow(ct_pred), "\n\n")

out_dir <- file.path(PROJECT_ROOT, "rerun/07_fine_annotation/results")
all_summaries <- list()

for (lin in lineages) {
  t1 <- Sys.time()
  cat("============================================================\n")
  cat("大类:", lin$tag, "\n")
  obj <- readRDS(lin$path)
  res_col <- paste0("RNA_snn_res.", lin$res)
  cluster_meta <- data.frame(
    barcode = rownames(obj@meta.data),
    cluster = obj@meta.data[[res_col]]
  )
  cat("细胞数:", nrow(cluster_meta), "，簇数:", length(unique(cluster_meta$cluster)), "\n")
  rm(obj); gc()

  merged <- merge(cluster_meta, ct_pred[, c("barcode", "celltypist_L3", "celltypist_L3_conf",
                                             "celltypist_L2", "celltypist_L1")], by = "barcode")
  cat("合并后细胞数:", nrow(merged), "\n")

  cluster_summary <- merged %>%
    group_by(cluster) %>%
    summarise(
      n_cells = n(),
      celltypist_majority_L3 = names(sort(table(celltypist_L3), decreasing = TRUE))[1],
      celltypist_majority_L3_frac = max(table(celltypist_L3)) / n(),
      celltypist_majority_L2 = names(sort(table(celltypist_L2), decreasing = TRUE))[1],
      celltypist_majority_L2_frac = max(table(celltypist_L2)) / n(),
      celltypist_L3_mean_conf = mean(celltypist_L3_conf),
      .groups = "drop"
    ) %>%
    arrange(as.numeric(as.character(cluster)))
  cluster_summary$lineage <- lin$tag
  cluster_summary$confident <- cluster_summary$celltypist_majority_L3_frac >= 0.70

  write.csv(cluster_summary, file.path(out_dir, paste0(lin$tag, "_L3_majority_vote.csv")), row.names = FALSE)
  print(as.data.frame(cluster_summary), row.names = FALSE)
  all_summaries[[lin$tag]] <- cluster_summary

  cat("本大类用时:", format(Sys.time() - t1), "\n\n")
}

combined <- do.call(rbind, all_summaries)
write.csv(combined, file.path(out_dir, "all_lineages_L3_majority_vote.csv"), row.names = FALSE)

cat("\n低置信度簇(众数占比<70%，共", sum(!combined$confident), "个，需marker/SingleR复核):\n")
print(combined[!combined$confident, c("lineage", "cluster", "n_cells", "celltypist_majority_L3", "celltypist_majority_L3_frac", "celltypist_L3_mean_conf")])

cat("\n全部完成，总用时:", format(Sys.time() - t0), "\n")
