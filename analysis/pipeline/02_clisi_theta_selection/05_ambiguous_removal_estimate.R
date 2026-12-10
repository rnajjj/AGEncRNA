# 目的：估算把6个疑难簇(5/9/10/12/13/16)剔除后，剩多少细胞、多少人(personid)。
# 只读meta.data做统计，不做任何聚类/差异表达计算，跑完立即退出释放内存
# (当前04_ambiguous_cluster_markers.R仍在后台跑，避免同时占用过多内存)。

# 数据根目录（原始工作区，含 rds 与 results/）由环境变量 AGENCRNA_ROOT 指定，见 configs/paths.example.env
PROJECT_ROOT <- Sys.getenv("AGENCRNA_ROOT")
if (!nzchar(PROJECT_ROOT)) stop("请先设置环境变量 AGENCRNA_ROOT")

library(Seurat)
library(dplyr)

in_path <- file.path(PROJECT_ROOT, "rerun/02_clisi_theta_select/results/baseline_theta0_coarse_candidates.rds")
out_dir <- file.path(PROJECT_ROOT, "rerun/02_clisi_theta_select/results")

ambiguous_clusters <- c("5", "9", "10", "12", "13", "16")

t0 <- Sys.time()
cat("开始读取已保存对象:", format(t0), "\n")
seurat_obj <- readRDS(in_path)
cat("读取完成，用时:", format(Sys.time() - t0), "\n")

meta <- seurat_obj@meta.data
meta$cluster <- meta[["RNA_snn_res.0.05"]]
rm(seurat_obj); gc()

id_col_candidates <- c("personid", "person_id", "personID")
id_col <- id_col_candidates[id_col_candidates %in% colnames(meta)][1]
cat("使用的个体ID列:", id_col, "\n")

total_cells <- nrow(meta)
total_persons <- length(unique(meta[[id_col]]))
cat("剔除前：", total_cells, "个细胞，", total_persons, "个人\n")

is_ambiguous <- meta$cluster %in% ambiguous_clusters
kept <- meta[!is_ambiguous, ]
removed <- meta[is_ambiguous, ]

kept_cells <- nrow(kept)
kept_persons <- length(unique(kept[[id_col]]))
cat("剔除后：", kept_cells, "个细胞，", kept_persons, "个人\n")
cat("被剔除：", nrow(removed), "个细胞（占比", round(100*nrow(removed)/total_cells,2), "%）\n")

# 检查：有没有人因为疑难簇被整个剔光(即该人的细胞100%落在疑难簇里)
persons_removed_entirely <- setdiff(unique(meta[[id_col]]), unique(kept[[id_col]]))
cat("因疑难簇被整体剔除的人数:", length(persons_removed_entirely), "\n")
if (length(persons_removed_entirely) > 0) {
  cat("这些人的personid:", paste(persons_removed_entirely, collapse = ", "), "\n")
}

# 每个疑难簇里，细胞数最多的样本/个体集中度，供判断是否与已知batch109/110异常样本重叠
sample_col_candidates <- c("sample_names", "sample_name", "batch")
sample_col <- sample_col_candidates[sample_col_candidates %in% colnames(meta)][1]
cat("\n=== 各疑难簇的样本/批次集中度(使用列:", sample_col, ") ===\n")
for (cl in ambiguous_clusters) {
  sub <- meta[meta$cluster == cl, ]
  tab <- sort(table(sub[[sample_col]]), decreasing = TRUE)
  top3 <- head(tab, 3)
  cat("簇", cl, "(", nrow(sub), "细胞): 前3大来源 =", paste(names(top3), "(", top3, ")", collapse=", "), "\n")
}

summary_df <- data.frame(
  metric = c("total_cells", "total_persons", "kept_cells", "kept_persons",
             "removed_cells", "removed_pct", "persons_removed_entirely"),
  value = c(total_cells, total_persons, kept_cells, kept_persons,
            nrow(removed), round(100*nrow(removed)/total_cells,2), length(persons_removed_entirely))
)
write.csv(summary_df, file.path(out_dir, "ambiguous_removal_estimate.csv"), row.names = FALSE)
cat("\n结果已保存: ambiguous_removal_estimate.csv\n")

cat("\n全部完成，总用时:", format(Sys.time() - t0), "\n")
