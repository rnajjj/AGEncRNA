# 目的：用扩展后的marker面板(在原7个基础上补充CD8A/KLRD1/HBM，据Gong et al. 2025
# Extended Data Fig 2d)重新核查4个大类精细聚类结果里的每个簇，判断：
# (1) 之前怀疑的污染簇(NK子集里的CD4T样簇、B/NK子集里的红细胞样簇)用更严格的marker
#     (KLRD1替代NCAM1、HBM替代HBB、新增CD8A)重新看是否依然成立；
# (2) 系统性检查每个簇是否同时高表达多个不同谱系marker(Gong et al. 2025的doublet判定规则)。
#
# 方法：直接用DotPlot取平均表达+表达比例(pct.1)，不重新跑聚类/差异表达，
# 复用已有的fine_clustering结果，速度快。

# 数据根目录（原始工作区，含 rds 与 results/）由环境变量 AGENCRNA_ROOT 指定，见 configs/paths.example.env
PROJECT_ROOT <- Sys.getenv("AGENCRNA_ROOT")
if (!nzchar(PROJECT_ROOT)) stop("请先设置环境变量 AGENCRNA_ROOT")

library(Seurat)
library(dplyr)

set.seed(42)

markers <- c("CD3D", "CD3E", "CD8A",           # T
             "CD19", "MS4A1", "CD79A",          # B
             "KLRD1", "NCAM1", "NKG7",          # NK
             "CD14", "FCGR3A", "ITGAX", "CST3", # Monocyte/DC
             "FCER1A",                           # DC
             "PPBP",                             # Platelet
             "HBB", "HBM",                       # RBC
             "CD34")                             # progenitor

lineages <- list(
  list(tag = "T_cell",  prefix = "Tcell",    res = "0.05"),
  list(tag = "Monocyte", prefix = "Monocyte", res = "0.02"),
  list(tag = "NK_cell",  prefix = "NK_cell",  res = "0.05"),
  list(tag = "B_cell",   prefix = "B_cell",   res = "0.05")
)

out_dir <- file.path(PROJECT_ROOT, "rerun/02_clisi_theta_select/results/marker_recheck")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

all_results <- list()

for (lin in lineages) {
  cat("\n============================================================\n")
  cat("大类:", lin$tag, "\n")
  t0 <- Sys.time()
  in_path <- paste0(file.path(PROJECT_ROOT, "rerun/02_clisi_theta_select/results/fine_clustering/"), lin$tag, "/", lin$prefix, "_clustered.rds")
  seurat_obj <- readRDS(in_path)
  cat("读取完成，用时:", format(Sys.time() - t0), "\n")

  res_col <- paste0("RNA_snn_res.", lin$res)
  Idents(seurat_obj) <- res_col
  cat("使用", res_col, "，簇数:", length(unique(Idents(seurat_obj))), "\n")

  markers_present <- intersect(markers, rownames(seurat_obj))
  markers_missing <- setdiff(markers, rownames(seurat_obj))
  if (length(markers_missing) > 0) cat("缺失基因:", paste(markers_missing, collapse=", "), "\n")

  dp <- DotPlot(seurat_obj, features = markers_present)
  dp_data <- dp$data
  dp_data$lineage <- lin$tag
  write.csv(dp_data, file.path(out_dir, paste0(lin$tag, "_expanded_marker_dotplot.csv")), row.names = FALSE)
  all_results[[lin$tag]] <- dp_data

  # 每个簇：哪些marker的pct.exp > 20%（判定为"阳性"），用于系统性检查多谱系共表达
  cluster_sizes <- table(Idents(seurat_obj))
  cat("\n=== 各簇marker阳性情况(pct.exp > 20%的基因) ===\n")
  for (cl in levels(Idents(seurat_obj))) {
    sub <- dp_data[dp_data$id == cl, ]
    positive <- sub$features.plot[sub$pct.exp > 20]
    cat("簇", cl, "(", cluster_sizes[cl], "细胞): ", paste(positive, collapse=", "), "\n")
  }

  rm(seurat_obj)
  gc()
  cat("本大类用时:", format(Sys.time() - t0), "\n")
}

combined <- do.call(rbind, all_results)
write.csv(combined, file.path(out_dir, "all_lineages_expanded_marker_dotplot.csv"), row.names = FALSE)
cat("\n全部完成，结果已保存至:", out_dir, "\n")
