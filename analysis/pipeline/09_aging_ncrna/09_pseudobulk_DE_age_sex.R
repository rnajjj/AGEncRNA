# 阶段8第2步（模型部分）：donor-level pseudobulk上做TMM归一化 + edgeR quasi-likelihood
# 完备统计模型 表达量 ~ Age + Sex，对每个分析单位(细胞亚型)分别检验。
# 覆盖审稿人要求：(1)不再把细胞当独立重复(已在聚合步骤解决) (2)年龄用连续变量非分组
# (3)显式纳入性别协变量(老代码完全没有这一项) (4)BH-FDR多重检验校正 (5)低表达基因先过滤。

# 数据根目录（原始工作区，含 rds 与 results/）由环境变量 AGENCRNA_ROOT 指定，见 configs/paths.example.env
PROJECT_ROOT <- Sys.getenv("AGENCRNA_ROOT")
if (!nzchar(PROJECT_ROOT)) stop("请先设置环境变量 AGENCRNA_ROOT")

library(edgeR)
library(dplyr)

MIN_DONORS <- 10          # 做Age+Sex回归所需的最少捐献者数(性别已知且细胞数达标)
MIN_CELLS_PER_DONOR <- 20 # 单个捐献者在该亚型里贡献细胞数低于此值，该捐献者的pseudobulk视为不可靠，剔除

raw <- readRDS(file.path(PROJECT_ROOT, "rerun/09_aging_ncRNA/results/pseudobulk/pseudobulk_all.rds"))
pseudobulk_list <- raw$pseudobulk
donor_meta_list <- raw$donor_meta

out_dir <- file.path(PROJECT_ROOT, "rerun/09_aging_ncRNA/results/DE_age_sex")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# --- 全局诊断：exp_names批次是否与年龄系统性混杂 ---
# 用Whole_PBMC的67人(含gender=None)做一次性检查：批次是分类变量，用单因素方差分析看
# 批次能解释多少年龄方差(R^2)，R^2过高说明某些批次年龄高度集中，批次效应和年龄效应会纠缠。
dm_all <- donor_meta_list[["Whole_PBMC"]]
aov_fit <- aov(age ~ factor(exp_names), data = dm_all)
r2_batch_age <- summary(aov_fit)[[1]][1, "Sum Sq"] / sum(summary(aov_fit)[[1]][, "Sum Sq"])
cat(sprintf("=== 批次(exp_names)-年龄混杂检查 ===\nexp_names解释年龄方差的R^2 = %.3f (21个批次，67个捐献者)\n", r2_batch_age))
batch_note <- if (r2_batch_age > 0.5) {
  "R^2>0.5，批次与年龄存在较强关联，正式模型建议加入批次校正或改用替代变量法(SVA)"
} else {
  "R^2<=0.5，批次不是年龄的主要解释因素，本轮主模型不纳入批次协变量(21个批次对当前样本量而言自由度代价过高)，此结论已记录供后续复核"
}
cat(batch_note, "\n\n")
writeLines(c(sprintf("R^2 = %.4f", r2_batch_age), batch_note),
           file.path(out_dir, "batch_age_confounding_check.txt"))

# --- 主循环：对每个分析单位跑Age+Sex模型 ---
units <- names(pseudobulk_list)
summary_rows <- list()
skip_rows <- list()

for (u in units) {
  pb <- pseudobulk_list[[u]]
  dm <- donor_meta_list[[u]]

  keep <- dm$gender %in% c("F", "M") & dm$n_cells >= MIN_CELLS_PER_DONOR
  dm2 <- dm[keep, ]
  pb2 <- pb[, dm2$personid, drop = FALSE]

  if (nrow(dm2) < MIN_DONORS) {
    cat(sprintf("[跳过] %s: 满足条件(性别已知且细胞数>=%d)的捐献者只有%d个(<%d)，样本量不足以做回归\n",
                u, MIN_CELLS_PER_DONOR, nrow(dm2), MIN_DONORS))
    skip_rows[[u]] <- data.frame(analysis_unit = u, n_eligible_donors = nrow(dm2),
                                  reason = "样本量不足(<10个捐献者)")
    next
  }

  dm2$Sex <- factor(dm2$gender, levels = c("F", "M"))

  y <- DGEList(counts = pb2, samples = dm2)
  design <- model.matrix(~ age + Sex, data = dm2)
  keep_genes <- filterByExpr(y, design = design)
  y <- y[keep_genes, , keep.lib.sizes = FALSE]
  y <- calcNormFactors(y, method = "TMM")
  y <- estimateDisp(y, design)
  fit <- glmQLFit(y, design)

  age_col <- grep("^age$", colnames(design), value = TRUE)
  sex_col <- grep("^Sex", colnames(design), value = TRUE)

  qlf_age <- glmQLFTest(fit, coef = age_col)
  qlf_sex <- glmQLFTest(fit, coef = sex_col)

  tt_age <- topTags(qlf_age, n = Inf, adjust.method = "BH")$table
  tt_age$gene <- rownames(tt_age)
  tt_sex <- topTags(qlf_sex, n = Inf, adjust.method = "BH")$table
  tt_sex$gene <- rownames(tt_sex)

  unit_tag <- gsub("[^A-Za-z0-9]+", "_", u)
  write.csv(tt_age, file.path(out_dir, paste0(unit_tag, "_Age_results.csv")), row.names = FALSE)
  write.csv(tt_sex, file.path(out_dir, paste0(unit_tag, "_Sex_results.csv")), row.names = FALSE)

  logcpm <- cpm(y, log = TRUE)
  saveRDS(logcpm, file.path(out_dir, paste0(unit_tag, "_logCPM.rds")))

  n_sig_age <- sum(tt_age$FDR < 0.05)
  n_sig_sex <- sum(tt_sex$FDR < 0.05)

  cat(sprintf("[完成] %s: %d个捐献者, %d个基因通过表达过滤, Age显著(FDR<0.05)=%d, Sex显著(FDR<0.05)=%d\n",
              u, nrow(dm2), nrow(y), n_sig_age, n_sig_sex))

  summary_rows[[u]] <- data.frame(
    analysis_unit = u, n_donors = nrow(dm2), n_genes_tested = nrow(y),
    n_sig_age_fdr05 = n_sig_age, n_sig_sex_fdr05 = n_sig_sex
  )
}

summary_tbl <- do.call(rbind, summary_rows)
summary_tbl <- summary_tbl[order(-summary_tbl$n_donors), ]
write.csv(summary_tbl, file.path(out_dir, "DE_summary_by_unit.csv"), row.names = FALSE)

if (length(skip_rows) > 0) {
  skip_tbl <- do.call(rbind, skip_rows)
  write.csv(skip_tbl, file.path(out_dir, "DE_skipped_units.csv"), row.names = FALSE)
  cat("\n=== 跳过的亚型 ===\n")
  print(skip_tbl, row.names = FALSE)
}

cat("\n=== 各亚型检验汇总 ===\n")
print(summary_tbl, row.names = FALSE)

cat("\n已保存到:", out_dir, "\n")
cat("完成。\n")
