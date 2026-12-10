# 目的：按06脚本产出的Cell_Type_L1大类标签，把细胞拆分成每个大类一个独立Seurat对象，
# 存成results/subset_<lineage>.rds，供下一步精细聚类/精细注释使用(对应plan.log阶段4的做法)。
# Unclassified_technical(技术性异常，与已知batch109/110问题重叠，见change.log 2026-08-18记录)
# 单独拆出来存档，不进入常规精细注释流程，是否最终剔除待师兄决定。

# 数据根目录（原始工作区，含 rds 与 results/）由环境变量 AGENCRNA_ROOT 指定，见 configs/paths.example.env
PROJECT_ROOT <- Sys.getenv("AGENCRNA_ROOT")
if (!nzchar(PROJECT_ROOT)) stop("请先设置环境变量 AGENCRNA_ROOT")

library(Seurat)
library(dplyr)

in_path <- file.path(PROJECT_ROOT, "rerun/02_clisi_theta_select/results/baseline_theta0_coarse_annotated.rds")
out_dir <- file.path(PROJECT_ROOT, "rerun/02_clisi_theta_select/results/lineage_subsets")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

t0 <- Sys.time()
cat("开始读取已注释对象:", format(t0), "\n")
seurat_obj <- readRDS(in_path)
cat("读取完成，用时:", format(Sys.time() - t0), "\n")

lineages <- unique(seurat_obj$Cell_Type_L1)
cat("大类:", paste(lineages, collapse = ", "), "\n")

summary_list <- list()
for (lin in lineages) {
  t_lin <- Sys.time()
  cells <- colnames(seurat_obj)[seurat_obj$Cell_Type_L1 == lin]
  sub_obj <- subset(seurat_obj, cells = cells)

  file_tag <- gsub("[^A-Za-z0-9]+", "_", lin)
  out_path <- file.path(out_dir, paste0("subset_", file_tag, ".rds"))
  saveRDS(sub_obj, out_path)

  n_cells <- ncol(sub_obj)
  n_persons <- length(unique(sub_obj$personid))
  cat("大类:", lin, "-", n_cells, "细胞,", n_persons, "人, 存至", out_path,
      ", 用时:", format(Sys.time() - t_lin), "\n")
  summary_list[[lin]] <- data.frame(lineage = lin, n_cells = n_cells, n_persons = n_persons, file = out_path)
}

summary_df <- do.call(rbind, summary_list)
rownames(summary_df) <- NULL
write.csv(summary_df, file.path(dirname(out_dir), "lineage_split_summary.csv"), row.names = FALSE)
cat("\n=== 拆分汇总 ===\n")
print(summary_df)

cat("\n全部完成，总用时:", format(Sys.time() - t0), "\n")
