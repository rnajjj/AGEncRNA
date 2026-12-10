# 目的：阶段4。按阶段3最终确定的Cell_Type_L1(8类)拆分成独立对象，供阶段5各大类内部
# 重新聚类使用。大类数比阶段1.5预演版少一个(9->8)，因为Unclassified_technical已消化、
# Basophil/Mast已改判为Progenitor cell。

# 数据根目录（原始工作区，含 rds 与 results/）由环境变量 AGENCRNA_ROOT 指定，见 configs/paths.example.env
PROJECT_ROOT <- Sys.getenv("AGENCRNA_ROOT")
if (!nzchar(PROJECT_ROOT)) stop("请先设置环境变量 AGENCRNA_ROOT")

library(Seurat)

t0 <- Sys.time()
in_path <- file.path(PROJECT_ROOT, "rerun/04_coarse_annotation/results/coarse_annotated.rds")
out_dir <- file.path(PROJECT_ROOT, "rerun/05_lineage_subsetting/results")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

cat("读取阶段3产出:", format(Sys.time()), "\n")
seurat_obj <- readRDS(in_path)
cat("读取完成，用时:", format(Sys.time() - t0), "，细胞数:", ncol(seurat_obj), "\n")

lineages <- unique(seurat_obj$Cell_Type_L1)
cat("大类:", paste(lineages, collapse=", "), "\n\n")

summary_rows <- list()
for (lin in lineages) {
  t1 <- Sys.time()
  sub <- subset(seurat_obj, subset = Cell_Type_L1 == lin)
  n_people <- length(unique(sub$personid))
  safe_name <- gsub("[/ ]", "_", lin)
  out_path <- file.path(out_dir, paste0("subset_", safe_name, ".rds"))
  saveRDS(sub, out_path)
  cat(lin, ": 细胞数", ncol(sub), "，人数", n_people, "，用时", format(Sys.time() - t1), "-> 已保存至", out_path, "\n")
  summary_rows[[lin]] <- data.frame(lineage = lin, n_cells = ncol(sub), n_people = n_people, file = out_path)
  rm(sub); gc()
}

summary_df <- do.call(rbind, summary_rows)
write.csv(summary_df, file.path(out_dir, "lineage_subset_summary.csv"), row.names = FALSE)
cat("\n=== 拆分汇总 ===\n")
print(summary_df)

cat("\n全部完成，总用时:", format(Sys.time() - t0), "\n")
