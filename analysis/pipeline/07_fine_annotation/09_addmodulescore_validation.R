# 第四步：AddModuleScore第三方独立验证(不依赖CellTypist，纯marker基因打分)。
# 对T_cell/Monocyte/NK_cell/B_cell四个大类的全部精细簇(用原始fine-clustering结果，覆盖所有簇，
# 包括已经过深度验证的簇1(T)/簇6(NK)，作为交叉一致性检查；重点是覆盖此前从未单独核查过的
# 其余簇，比如T细胞里有没有藏着未被识别的Treg/MAIT/gdT)，计算多组经典marker模块打分，
# 按簇聚合后跟CellTypist L2众数标签比对。

# 数据根目录（原始工作区，含 rds 与 results/）由环境变量 AGENCRNA_ROOT 指定，见 configs/paths.example.env
PROJECT_ROOT <- Sys.getenv("AGENCRNA_ROOT")
if (!nzchar(PROJECT_ROOT)) stop("请先设置环境变量 AGENCRNA_ROOT")

library(Seurat)
library(dplyr)

t0 <- Sys.time()

modules <- list(
  T_CD4 = c("CD4", "IL7R"),
  T_CD8 = c("CD8A", "CD8B"),
  Treg = c("FOXP3", "IL2RA", "CTLA4"),
  MAIT = c("SLC4A10", "KLRB1", "ZBTB16"),
  gdT = c("TRDC", "TRGC1", "TRGC2"),
  NK = c("KLRD1", "NCAM1", "NKG7", "GNLY", "FCGR3A"),
  Cytotox = c("GZMB", "PRF1"),
  Monocyte_classical = c("CD14", "LYZ", "S100A8", "S100A9", "FCN1"),
  Monocyte_nonclassical = c("FCGR3A", "MS4A7"),
  cDC1 = c("XCR1", "CLEC9A", "BATF3"),
  cDC2 = c("CD1C", "CLEC10A", "FCER1A"),
  pDC_mod = c("CLEC4C", "LILRA4", "IL3RA", "TCF4"),
  B_mod = c("MS4A1", "CD79A", "CD79B"),
  Plasma = c("MZB1", "XBP1", "JCHAIN"),
  Platelet_mod = c("PPBP", "PF4", "ITGA2B"),
  Progenitor_mod = c("CD34", "KIT"),
  Erythroid_mod = c("HBB", "HBM")
)

vote_table <- read.csv(file.path(PROJECT_ROOT, "rerun/07_fine_annotation/results/all_lineages_L2_primary_final.csv"))
vote_table$cluster <- as.character(vote_table$cluster)

lineages <- list(
  list(tag = "T_cell",   path = file.path(PROJECT_ROOT, "rerun/06_fine_clustering/results/T_cell/T_cell_clustered.rds"), res_col = "RNA_snn_res.0.05"),
  list(tag = "Monocyte", path = file.path(PROJECT_ROOT, "rerun/06_fine_clustering/results/Monocyte/Monocyte_clustered.rds"), res_col = "RNA_snn_res.0.02"),
  list(tag = "NK_cell",  path = file.path(PROJECT_ROOT, "rerun/02_clisi_theta_select/results/fine_clustering/NK_cell/NK_cell_clustered.rds"), res_col = "RNA_snn_res.0.05"),
  list(tag = "B_cell",   path = file.path(PROJECT_ROOT, "rerun/02_clisi_theta_select/results/fine_clustering/B_cell/B_cell_clustered.rds"), res_col = "RNA_snn_res.0.05")
)

out_dir <- file.path(PROJECT_ROOT, "rerun/07_fine_annotation/results")
all_cluster_scores <- list()

for (lin in lineages) {
  cat("============================================================\n")
  cat("大类:", lin$tag, "\n")
  t1 <- Sys.time()
  obj <- readRDS(lin$path)
  cat("细胞数:", ncol(obj), "，用时:", format(Sys.time() - t1), "\n")

  present_modules <- lapply(modules, function(g) intersect(g, rownames(obj)))
  present_modules <- present_modules[sapply(present_modules, length) > 0]
  cat("可用模块数:", length(present_modules), "/", length(modules), "\n")

  obj <- AddModuleScore(obj, features = present_modules, name = "MS_", seed = 42)
  score_cols <- grep("^MS_[0-9]+$", colnames(obj@meta.data), value = TRUE)
  # AddModuleScore按顺序命名MS_1,MS_2,...，映射回模块名
  names(score_cols) <- names(present_modules)[as.numeric(gsub("MS_", "", score_cols))]

  cluster_ids <- obj@meta.data[[lin$res_col]]
  score_df <- obj@meta.data[, score_cols, drop = FALSE]
  colnames(score_df) <- names(score_cols)
  score_df$cluster <- as.character(cluster_ids)

  cluster_mean <- score_df %>% group_by(cluster) %>% summarise(across(everything(), mean), n_cells = n())
  cluster_mean$lineage <- lin$tag

  # 每个簇AddModuleScore排名第一的模块
  module_names <- setdiff(colnames(cluster_mean), c("cluster", "n_cells", "lineage"))
  cluster_mean$top_module <- apply(cluster_mean[, module_names], 1, function(x) module_names[which.max(x)])

  write.csv(cluster_mean, file.path(out_dir, paste0(lin$tag, "_AddModuleScore_by_cluster.csv")), row.names = FALSE)
  all_cluster_scores[[lin$tag]] <- cluster_mean

  cat("\n每个簇AddModuleScore排名第一的模块:\n")
  print(as.data.frame(cluster_mean[, c("cluster", "n_cells", "top_module")]))

  rm(obj); gc()
  cat("本大类用时:", format(Sys.time() - t1), "\n")
}

# 汇总，跟CellTypist L2众数标签比对
combined <- do.call(bind_rows, all_cluster_scores)
combined_compare <- merge(combined[, c("lineage", "cluster", "n_cells", "top_module")],
                           vote_table[, c("lineage", "cluster", "celltypist_majority_L2", "celltypist_majority_L2_frac")],
                           by = c("lineage", "cluster"))
write.csv(combined_compare, file.path(out_dir, "AddModuleScore_vs_CellTypist_comparison.csv"), row.names = FALSE)

cat("\n============================================================\n")
cat("=== AddModuleScore top module vs CellTypist L2众数标签 对照表 ===\n")
print(as.data.frame(combined_compare))

cat("\n全部完成，总用时:", format(Sys.time() - t0), "\n")
