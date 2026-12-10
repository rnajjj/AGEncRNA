# 目的：阶段3(粗注释)正式收尾。基于03_coarse_clustering阶段做的CellTypist逐细胞L1众数投票
# vs marker+SingleR三方对照(cluster_annotation_3way_comparison.csv)及簇16的L2/L3专项核查
# (cluster16_celltypist_detail.csv)，把18个簇的最终Cell_Type_L1定下来。
#
# 决策记录(2026-08-19，与用户逐条确认)：
# - 12个三方一致的簇(0,1,3,4,6,7,8,11,13,14,15,17)：维持原marker+SingleR判断
# - 簇2(NK cell)：维持不变(NK cell)，已知混有T细胞污染，留给阶段5/6/7的细分聚类+
#   reassign流程处理，不在粗聚类层面强行拆分
# - 簇5,9,10,12：原判Unclassified_technical，CellTypist众数+SingleR均一致偏向真实细胞类型
#   (5->Monocyte, 9/10/12->T cell)，改判为对应大类，作为临时/待细分确认标签
# - 簇16：原判Basophil/Mast，经CellTypist L2/L3专项核查(L1 conf中位数0.994，L2/L3均指向
#   CMP/CLP祖细胞+CD14单核细胞为主体，模型标签体系里无独立Basophil/Mast标签，最接近的
#   BaEoMaP cell仅占1.3%)，改判为Progenitor cell(新增大类)

# 数据根目录（原始工作区，含 rds 与 results/）由环境变量 AGENCRNA_ROOT 指定，见 configs/paths.example.env
PROJECT_ROOT <- Sys.getenv("AGENCRNA_ROOT")
if (!nzchar(PROJECT_ROOT)) stop("请先设置环境变量 AGENCRNA_ROOT")

library(Seurat)

t0 <- Sys.time()

cat("读取阶段1.5预演聚类+旧版marker+SingleR注释对象...\n")
obj <- readRDS(file.path(PROJECT_ROOT, "rerun/02_clisi_theta_select/results/baseline_theta0_coarse_annotated.rds"))
cat("读取完成，用时:", format(Sys.time() - t0), "，细胞数:", ncol(obj), "\n")

# 保留旧版标签供溯源
obj$Cell_Type_L1_v1_marker_singleR <- obj$Cell_Type_L1

cluster_col <- obj@meta.data[["RNA_snn_res.0.05"]]

final_mapping <- c(
  "0" = "T cell", "1" = "Monocyte", "2" = "NK cell", "3" = "T cell",
  "4" = "B cell", "5" = "Monocyte", "6" = "T cell", "7" = "B cell",
  "8" = "T cell", "9" = "T cell", "10" = "T cell", "11" = "Monocyte",
  "12" = "T cell", "13" = "pDC", "14" = "Monocyte", "15" = "Platelet",
  "16" = "Progenitor cell", "17" = "RBC/Erythroid"
)

obj$Cell_Type_L1 <- unname(final_mapping[as.character(cluster_col)])

cat("\n=== 最终Cell_Type_L1分布 ===\n")
print(table(obj$Cell_Type_L1))

cat("\n=== 新旧标签对照(有变化的簇) ===\n")
changed <- obj@meta.data[obj$Cell_Type_L1 != obj$Cell_Type_L1_v1_marker_singleR, ]
print(table(changed[["RNA_snn_res.0.05"]], changed$Cell_Type_L1))

out_path <- file.path(PROJECT_ROOT, "rerun/04_coarse_annotation/results/coarse_annotated.rds")
saveRDS(obj, out_path)
cat("\n已保存:", out_path, "\n")

write.csv(table(obj$Cell_Type_L1), file.path(PROJECT_ROOT, "rerun/04_coarse_annotation/results/Cell_Type_L1_final_counts.csv"), row.names = FALSE)

cat("\n全部完成，总用时:", format(Sys.time() - t0), "\n")
