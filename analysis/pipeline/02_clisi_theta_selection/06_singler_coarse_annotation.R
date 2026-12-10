# 目的：对18个簇(res=0.05, theta=0 baseline)做大类级别(L1)注释，用SingleR做权威工具辅助
# 交叉核对经典marker基因人工判读的结果(见03_coarse_marker_dotplot.R + 04_ambiguous_cluster_markers.R)。
#
# 注意：这里用的聚类是阶段1.5(cLISI选theta)里baseline theta=0空间下的聚类，
# 不是plan.log阶段2最终选定theta后的正式全局聚类。用户要求现在先做一版大类注释+按大类拆分，
# 供下一步精细注释使用；等阶段1.5/2完成后，如果最终theta和baseline差异大，可能需要重新走一遍本脚本。
#
# 参考数据集：复用Rscript/fenxiNew.R里用过的5个celldex参考集(Monaco/Blueprint/HPCA/DICE/Novershtern)，
# SingleR用cluster模式(clusters=Idents(...))按簇聚合打分，不逐细胞跑(631k细胞逐细胞跑对5个参考集太慢)。

# 数据根目录（原始工作区，含 rds 与 results/）由环境变量 AGENCRNA_ROOT 指定，见 configs/paths.example.env
PROJECT_ROOT <- Sys.getenv("AGENCRNA_ROOT")
if (!nzchar(PROJECT_ROOT)) stop("请先设置环境变量 AGENCRNA_ROOT")

library(Seurat)
library(SingleR)
library(celldex)
library(dplyr)

set.seed(42)

in_path  <- file.path(PROJECT_ROOT, "rerun/02_clisi_theta_select/results/baseline_theta0_coarse_candidates.rds")
out_dir  <- file.path(PROJECT_ROOT, "rerun/02_clisi_theta_select/results")

t0 <- Sys.time()
cat("开始读取已保存对象:", format(t0), "\n")
seurat_obj <- readRDS(in_path)
cat("读取完成，用时:", format(Sys.time() - t0), "\n")

Idents(seurat_obj) <- "RNA_snn_res.0.05"
cat("簇数:", length(unique(Idents(seurat_obj))), "\n")

# 1. 加载5个celldex参考集
cat("\n加载celldex参考集...\n")
t_ref <- Sys.time()
ref_monaco       <- celldex::MonacoImmuneData()
ref_blueprint     <- celldex::BlueprintEncodeData()
ref_human_primary <- celldex::HumanPrimaryCellAtlasData()
ref_dice          <- celldex::DatabaseImmuneCellExpressionData()
ref_novershtern    <- celldex::NovershternHematopoieticData()
ref_list <- list(Monaco = ref_monaco, Blueprint = ref_blueprint, HPCA = ref_human_primary,
                  DICE = ref_dice, Novershtern = ref_novershtern)
cat("参考集加载完成，用时:", format(Sys.time() - t_ref), "\n")

# 2. 提取表达矩阵，按簇跑SingleR(cluster模式，快很多)
cat("\n开始SingleR(cluster模式)注释...\n")
t_sr <- Sys.time()
seurat_matrix <- GetAssayData(seurat_obj, layer = "data")

singleR_results <- SingleR(test = seurat_matrix, ref = ref_list,
                            labels = lapply(ref_list, function(ref) ref$label.main),
                            clusters = Idents(seurat_obj))
cat("SingleR完成，用时:", format(Sys.time() - t_sr), "\n")
saveRDS(singleR_results, file.path(out_dir, "singleR_results_raw.rds"))
cat("SingleR原始结果已保存(防止后续步骤出错需要重跑昂贵的分类步骤): singleR_results_raw.rds\n")

singleR_by_cluster <- data.frame(
  cluster = rownames(singleR_results),
  singleR_label = singleR_results$labels,
  singleR_pruned_label = singleR_results$pruned.labels
)
write.csv(singleR_by_cluster, file.path(out_dir, "singleR_cluster_labels.csv"), row.names = FALSE)
cat("\n=== SingleR各簇标签 ===\n")
print(singleR_by_cluster)

# 3. marker基因人工判读结果(来自03/04脚本的分析结论)，作为最终L1标签的主依据
marker_based_L1 <- c(
  "0" = "T cell", "3" = "T cell", "6" = "T cell", "8" = "T cell",
  "2" = "NK cell",
  "4" = "B cell", "7" = "B cell",
  "1" = "Monocyte", "11" = "Monocyte", "14" = "Monocyte",
  "15" = "Platelet",
  "17" = "RBC/Erythroid",
  "13" = "pDC",
  "16" = "Basophil/Mast",
  "5" = "Unclassified_technical", "9" = "Unclassified_technical",
  "10" = "Unclassified_technical", "12" = "Unclassified_technical"
)

comparison <- singleR_by_cluster
comparison$marker_based_L1 <- marker_based_L1[as.character(comparison$cluster)]
cluster_sizes <- table(Idents(seurat_obj))
comparison$n_cells <- as.integer(cluster_sizes[as.character(comparison$cluster)])
comparison <- comparison[order(-comparison$n_cells), ]
write.csv(comparison, file.path(out_dir, "coarse_L1_marker_vs_singleR_comparison.csv"), row.names = FALSE)
cat("\n=== marker判读 vs SingleR 对照表(按细胞数降序) ===\n")
print(comparison)

# 4. 最终Cell_Type_L1采用marker-based结果(依据更充分，见03/04脚本的差异表达证据)，
#    SingleR结果作为交叉验证参考，写入meta.data供人工复核，不自动覆盖marker判读结果
seurat_obj$Cell_Type_L1 <- unname(marker_based_L1[as.character(Idents(seurat_obj))])
cat("\nCell_Type_L1分布:\n")
print(table(seurat_obj$Cell_Type_L1))

saveRDS(seurat_obj, file.path(out_dir, "baseline_theta0_coarse_annotated.rds"))
cat("\n已保存:", file.path(out_dir, "baseline_theta0_coarse_annotated.rds"), "\n")

cat("\n全部完成，总用时:", format(Sys.time() - t0), "\n")
