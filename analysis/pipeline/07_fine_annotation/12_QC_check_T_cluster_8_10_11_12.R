# 核查T桶簇8/10/11/12(22,065细胞)是否为低质量/低RNA含量细胞，用QC指标
# (nCount_RNA/nFeature_RNA/percent.mt)跟T桶其他正常簇对比。

# 数据根目录（原始工作区，含 rds 与 results/）由环境变量 AGENCRNA_ROOT 指定，见 configs/paths.example.env
PROJECT_ROOT <- Sys.getenv("AGENCRNA_ROOT")
if (!nzchar(PROJECT_ROOT)) stop("请先设置环境变量 AGENCRNA_ROOT")

library(Seurat)
library(dplyr)

t0 <- Sys.time()

cat("读取T_cell_clustered.rds...\n")
t_obj <- readRDS(file.path(PROJECT_ROOT, "rerun/06_fine_clustering/results/T_cell/T_cell_clustered.rds"))
cat("meta.data QC相关列:", paste(grep("nCount|nFeature|percent.mt|percent\\.mt", colnames(t_obj@meta.data), value=TRUE, ignore.case=TRUE), collapse=", "), "\n")

qc_cols <- c("nCount_RNA", "nFeature_RNA")
mt_col <- grep("percent.*mt|mt.*percent", colnames(t_obj@meta.data), value = TRUE, ignore.case = TRUE)[1]
if (!is.na(mt_col)) qc_cols <- c(qc_cols, mt_col)
cat("使用的QC列:", paste(qc_cols, collapse=", "), "\n")

meta <- t_obj@meta.data[, c("RNA_snn_res.0.05", qc_cols)]
colnames(meta)[1] <- "cluster"
meta$cluster <- as.character(meta$cluster)

summary_tab <- meta %>%
  group_by(cluster) %>%
  summarise(across(all_of(qc_cols), list(median = median, mean = mean), .names = "{.col}_{.fn}"),
            n_cells = n())

cat("\n=== 全部T桶簇的QC指标(median/mean) ===\n")
print(as.data.frame(summary_tab), row.names = FALSE)

cat("\n=== 重点关注簇8/10/11/12 vs 其余簇整体对比 ===\n")
meta$group <- ifelse(meta$cluster %in% c("8", "10", "11", "12"), "疑难簇(8/10/11/12)", "其余T桶正常簇")
group_summary <- meta %>%
  group_by(group) %>%
  summarise(across(all_of(qc_cols), list(median = median, mean = mean), .names = "{.col}_{.fn}"),
            n_cells = n())
print(as.data.frame(group_summary), row.names = FALSE)

write.csv(summary_tab, file.path(PROJECT_ROOT, "rerun/07_fine_annotation/results/T_cluster_QC_by_cluster.csv"), row.names = FALSE)

cat("\n全部完成，总用时:", format(Sys.time() - t0), "\n")
