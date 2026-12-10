# 阶段8第2步（聚合部分）：donor-level pseudobulk聚合。
# 对每个分析单位(Sub_cell_type，4个未细分小类退回Cell_Type_L1) x personid，
# 把raw counts按细胞求和，得到 基因 x 捐献者 的pseudobulk计数矩阵。
# 另外单独做一份"全部细胞不分亚型"的pseudobulk(对应手稿原始全血bulk RNA-seq设计)。
# 本步骤只做聚合，不做归一化/统计检验(TMM归一化和Age+Sex模型放在下一步，
# 因为归一化因子应该和模型一起在最终分析集合上计算，不提前做)。

# 数据根目录（原始工作区，含 rds 与 results/）由环境变量 AGENCRNA_ROOT 指定，见 configs/paths.example.env
PROJECT_ROOT <- Sys.getenv("AGENCRNA_ROOT")
if (!nzchar(PROJECT_ROOT)) stop("请先设置环境变量 AGENCRNA_ROOT")

library(Seurat)
library(Matrix)
library(dplyr)

obj <- readRDS(file.path(PROJECT_ROOT, "data/raw/pbmc_67donor/pbmc_annotated_rawcounts.rds"))
counts <- GetAssayData(obj, assay = "RNA", layer = "counts")
md <- obj@meta.data
md$age <- as.numeric(md$age)
md$analysis_unit <- ifelse(is.na(md$Sub_cell_type) | md$Sub_cell_type == "",
                            as.character(md$Cell_Type_L1),
                            as.character(md$Sub_cell_type))
stopifnot(identical(colnames(counts), rownames(md)))
rm(obj); gc()

cat("counts维度:", paste(dim(counts), collapse=" x "), "\n")
cat("分析单位数(不含Whole_PBMC):", length(unique(md$analysis_unit)), "\n")

# 按personid把某个细胞子集的counts求和 + 对应协变量表，donor顺序由同一个sort()结果决定，
# 避免base sort()和dplyr::arrange()对字符型personid排序规则不一致导致列名错位。
agg_by_donor <- function(counts_sub, sub_md) {
  donors <- sort(unique(sub_md$personid))
  ind <- sparseMatrix(i = seq_len(nrow(sub_md)),
                       j = match(sub_md$personid, donors),
                       x = 1,
                       dims = c(nrow(sub_md), length(donors)))
  pb <- as.matrix(counts_sub %*% ind)
  colnames(pb) <- donors

  dm <- sub_md %>%
    group_by(personid) %>%
    summarise(n_cells = n(),
              age = dplyr::first(age),
              gender = dplyr::first(gender),
              exp_names = dplyr::first(exp_names),
              .groups = "drop")
  dm <- dm[match(donors, dm$personid), ]

  list(pb = pb, dm = dm)
}

pseudobulk_list <- list()
donor_meta_list <- list()

units <- sort(unique(md$analysis_unit))
for (u in units) {
  idx <- which(md$analysis_unit == u)
  sub_md <- md[idx, ]
  res <- agg_by_donor(counts[, idx, drop = FALSE], sub_md)
  stopifnot(identical(colnames(res$pb), res$dm$personid))
  pseudobulk_list[[u]] <- res$pb
  donor_meta_list[[u]] <- res$dm
  cat(sprintf("[%s] %d donors, %d cells\n", u, ncol(res$pb), sum(res$dm$n_cells)))
}

# Whole_PBMC: 全部细胞不分亚型，一个donor一列
res_all <- agg_by_donor(counts, md)
stopifnot(identical(colnames(res_all$pb), res_all$dm$personid))
pseudobulk_list[["Whole_PBMC"]] <- res_all$pb
donor_meta_list[["Whole_PBMC"]] <- res_all$dm
cat(sprintf("[Whole_PBMC] %d donors, %d cells\n", ncol(res_all$pb), sum(res_all$dm$n_cells)))
pb_all <- res_all$pb
dm_all <- res_all$dm

out_dir <- file.path(PROJECT_ROOT, "rerun/09_aging_ncRNA/results/pseudobulk")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

saveRDS(list(pseudobulk = pseudobulk_list, donor_meta = donor_meta_list),
        file.path(out_dir, "pseudobulk_all.rds"))

# 单独导出Whole_PBMC的counts+meta为CSV，方便直接用
write.csv(pb_all, file.path(out_dir, "Whole_PBMC_pseudobulk_counts.csv"))
write.csv(dm_all, file.path(out_dir, "Whole_PBMC_donor_meta.csv"), row.names = FALSE)

# 汇总表：每个分析单位的捐献者数/细胞数/是否有捐献者<20细胞(不可靠标记)
summary_tbl <- do.call(rbind, lapply(names(donor_meta_list), function(u) {
  dm <- donor_meta_list[[u]]
  data.frame(
    analysis_unit = u,
    n_donors = nrow(dm),
    n_donors_lt20cells = sum(dm$n_cells < 20),
    total_cells = sum(dm$n_cells),
    median_cells_per_donor = median(dm$n_cells),
    n_donors_gender_known = sum(dm$gender %in% c("F", "M"))
  )
}))
summary_tbl <- summary_tbl[order(-summary_tbl$total_cells), ]
write.csv(summary_tbl, file.path(out_dir, "pseudobulk_summary.csv"), row.names = FALSE)

cat("\n=== 汇总表 ===\n")
print(summary_tbl, row.names = FALSE)

cat("\n已保存到:", out_dir, "\n")
cat("完成。\n")
