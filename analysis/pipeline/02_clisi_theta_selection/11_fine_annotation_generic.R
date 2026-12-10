# 目的：对每个大类在选定resolution下的簇做精细注释(阶段6)：SingleR(label.fine，同一批5个celldex参考集，
# cluster模式) + FindAllMarkers(marker基因人工核对用)，两者输出对照表供人工定Sub_cell_type标签。
# 不在脚本里自动拍板最终标签，跟06号粗注释脚本的做法一致(marker证据为主，SingleR为交叉验证)。
#
# 用法：Rscript 11_fine_annotation_generic.R <lineage_tag> <file_prefix> <resolution>
#   例：Rscript 11_fine_annotation_generic.R T_cell Tcell 0.05
#      Rscript 11_fine_annotation_generic.R Monocyte Monocyte 0.02
#      Rscript 11_fine_annotation_generic.R NK_cell NK_cell 0.05
#      Rscript 11_fine_annotation_generic.R B_cell B_cell 0.05

# 数据根目录（原始工作区，含 rds 与 results/）由环境变量 AGENCRNA_ROOT 指定，见 configs/paths.example.env
PROJECT_ROOT <- Sys.getenv("AGENCRNA_ROOT")
if (!nzchar(PROJECT_ROOT)) stop("请先设置环境变量 AGENCRNA_ROOT")

library(Seurat)
library(SingleR)
library(celldex)
library(dplyr)

set.seed(42)
options(future.globals.maxSize = 4 * 1024^3)

args <- commandArgs(trailingOnly = TRUE)
lineage_tag <- args[1]
file_prefix <- args[2]
resolution  <- args[3]

in_path <- paste0(file.path(PROJECT_ROOT, "rerun/02_clisi_theta_select/results/fine_clustering/"), lineage_tag, "/", file_prefix, "_clustered.rds")
out_dir <- paste0(file.path(PROJECT_ROOT, "rerun/02_clisi_theta_select/results/fine_annotation/"), lineage_tag)
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

t0 <- Sys.time()
cat("=== 大类:", lineage_tag, " resolution =", resolution, "===\n")
cat("开始读取已聚类对象:", in_path, format(t0), "\n")
seurat_obj <- readRDS(in_path)
cat("读取完成，用时:", format(Sys.time() - t0), "，细胞数:", ncol(seurat_obj), "\n")

res_col <- paste0("RNA_snn_res.", resolution)
stopifnot(res_col %in% colnames(seurat_obj@meta.data))
Idents(seurat_obj) <- res_col
n_clusters <- length(unique(Idents(seurat_obj)))
cat("使用", res_col, "，簇数:", n_clusters, "\n")
cluster_sizes <- table(Idents(seurat_obj))
write.csv(as.data.frame(cluster_sizes), file.path(out_dir, "cluster_sizes.csv"), row.names = FALSE)

# 1. SingleR(label.fine, cluster模式)
cat("\n加载celldex参考集...\n")
t_ref <- Sys.time()
ref_monaco        <- celldex::MonacoImmuneData()
ref_blueprint      <- celldex::BlueprintEncodeData()
ref_human_primary  <- celldex::HumanPrimaryCellAtlasData()
ref_dice           <- celldex::DatabaseImmuneCellExpressionData()
ref_novershtern     <- celldex::NovershternHematopoieticData()
ref_list <- list(Monaco = ref_monaco, Blueprint = ref_blueprint, HPCA = ref_human_primary,
                  DICE = ref_dice, Novershtern = ref_novershtern)
cat("参考集加载完成，用时:", format(Sys.time() - t_ref), "\n")

cat("\n开始SingleR(label.fine, cluster模式)...\n")
t_sr <- Sys.time()
seurat_matrix <- GetAssayData(seurat_obj, layer = "data")
singleR_results <- SingleR(test = seurat_matrix, ref = ref_list,
                            labels = lapply(ref_list, function(ref) ref$label.fine),
                            clusters = Idents(seurat_obj))
cat("SingleR完成，用时:", format(Sys.time() - t_sr), "\n")
saveRDS(singleR_results, file.path(out_dir, "singleR_finelabel_raw.rds"))

singleR_by_cluster <- data.frame(
  cluster = rownames(singleR_results),
  singleR_fine_label = singleR_results$labels,
  singleR_fine_pruned = singleR_results$pruned.labels
)
write.csv(singleR_by_cluster, file.path(out_dir, "singleR_finelabel_by_cluster.csv"), row.names = FALSE)
cat("\n=== SingleR各簇label.fine ===\n")
print(singleR_by_cluster)

# 2. FindAllMarkers(marker基因人工核对用)
cat("\n开始FindAllMarkers(only.pos=TRUE, min.pct=0.25, logfc.threshold=0.25)...\n")
t_fm <- Sys.time()
all_markers <- FindAllMarkers(seurat_obj, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25, test.use = "wilcox")
cat("FindAllMarkers完成，用时:", format(Sys.time() - t_fm), "\n")
write.csv(all_markers, file.path(out_dir, "findallmarkers_full.csv"), row.names = FALSE)

top10_markers <- all_markers %>% group_by(cluster) %>% slice_max(order_by = avg_log2FC, n = 10)
write.csv(top10_markers, file.path(out_dir, "findallmarkers_top10.csv"), row.names = FALSE)
cat("\n=== 各簇Top10 marker基因 ===\n")
print(as.data.frame(top10_markers[, c("cluster", "gene", "avg_log2FC", "pct.1", "pct.2")]))

# 3. 合并对照表(SingleR + marker + 细胞数)，供人工定最终Sub_cell_type
top3_genes <- top10_markers %>% group_by(cluster) %>% slice_head(n = 3) %>%
  summarise(top3_genes = paste(gene, collapse = ", "))
comparison <- singleR_by_cluster %>%
  left_join(top3_genes, by = "cluster") %>%
  left_join(as.data.frame(cluster_sizes) %>% rename(cluster = Var1, n_cells = Freq), by = "cluster") %>%
  arrange(desc(n_cells))
write.csv(comparison, file.path(out_dir, "fine_annotation_comparison.csv"), row.names = FALSE)
cat("\n=== 精细注释对照表(SingleR label.fine + top3 marker + 细胞数) ===\n")
print(comparison)

cat("\n全部完成，总用时:", format(Sys.time() - t0), "\n")
