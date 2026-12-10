# 阶段8第2步(专家意见修订版)：批次固定效应主模型，替代此前的方案A(dream随机效应)
# 和方案B(批次子集丢弃)。
# 模型：表达量 ~ age_centered + Sex + exp_names(批次固定效应)，用全部合格捐献者。
# 数学上等价于用"批次内部中心化年龄"做回归(专家1的age_within思路)：
# 批次固定效应吸收每个批次的截距差异，年龄系数只由批次内部的年龄变异决定，
# 批次内部年龄方差为0的捐献者不贡献年龄斜率信息，但不被人为剔除样本(区别于方案B)。
# edgeR核心算法(TMM/tagwise dispersion/glmQLFit)均为确定性计算，无随机优化，
# 不需要像dream()那样做双跑确定性测试。

# 数据根目录（原始工作区，含 rds 与 results/）由环境变量 AGENCRNA_ROOT 指定，见 configs/paths.example.env
PROJECT_ROOT <- Sys.getenv("AGENCRNA_ROOT")
if (!nzchar(PROJECT_ROOT)) stop("请先设置环境变量 AGENCRNA_ROOT")

library(edgeR)
library(dplyr)

MIN_DONORS <- 10
MIN_CELLS_PER_DONOR <- 20
MIN_RESIDUAL_DF <- 5  # 残差自由度低于此值，模型不可靠，跳过

raw <- readRDS(file.path(PROJECT_ROOT, "rerun/09_aging_ncRNA/results/pseudobulk/pseudobulk_all.rds"))
pseudobulk_list <- raw$pseudobulk
donor_meta_list <- raw$donor_meta

out_dir <- file.path(PROJECT_ROOT, "rerun/09_aging_ncRNA/results/DE_fixedeffect_batch")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

units <- names(pseudobulk_list)
summary_rows <- list()
skip_rows <- list()

for (u in units) {
  pb <- pseudobulk_list[[u]]
  dm <- donor_meta_list[[u]]
  keep <- dm$gender %in% c("F", "M") & dm$n_cells >= MIN_CELLS_PER_DONOR
  dm2 <- dm[keep, ]
  n_batches <- length(unique(dm2$exp_names))
  residual_df <- nrow(dm2) - (n_batches - 1) - 1 - 1 - 1  # 减去批次哑变量、Sex、Age、截距

  if (nrow(dm2) < MIN_DONORS || residual_df < MIN_RESIDUAL_DF) {
    cat(sprintf("[跳过] %s: 合格捐献者%d个, 涉及批次%d个, 残差df=%d(需要>=%d)\n",
                u, nrow(dm2), n_batches, residual_df, MIN_RESIDUAL_DF))
    skip_rows[[u]] <- data.frame(analysis_unit = u, n_donors = nrow(dm2), n_batches = n_batches,
                                  residual_df = residual_df, reason = "样本量或残差自由度不足")
    next
  }

  dm2$Sex <- factor(dm2$gender, levels = c("F", "M"))
  dm2$age_c <- dm2$age - mean(dm2$age)
  dm2$exp_names <- factor(dm2$exp_names)
  pb2 <- pb[, dm2$personid, drop = FALSE]

  y <- DGEList(counts = pb2, samples = dm2)
  design <- model.matrix(~ age_c + Sex + exp_names, data = dm2)
  keep_genes <- filterByExpr(y, design = design)
  y <- y[keep_genes, , keep.lib.sizes = FALSE]
  y <- calcNormFactors(y, method = "TMM")
  y <- estimateDisp(y, design)
  fit <- glmQLFit(y, design)

  age_col <- grep("^age_c$", colnames(design), value = TRUE)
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

  n_sig_age <- sum(tt_age$FDR < 0.05)
  n_sig_sex <- sum(tt_sex$FDR < 0.05)

  cat(sprintf("[完成] %s: %d个捐献者(%d个批次,残差df=%d), %d个基因, Age显著(FDR<0.05)=%d(%.2f%%), Sex显著=%d\n",
              u, nrow(dm2), n_batches, residual_df, nrow(y), n_sig_age, 100*n_sig_age/nrow(y), n_sig_sex))

  summary_rows[[u]] <- data.frame(analysis_unit = u, n_donors = nrow(dm2), n_batches = n_batches,
                                   residual_df = residual_df, n_genes_tested = nrow(y),
                                   n_sig_age_fdr05 = n_sig_age, pct_sig_age = round(100*n_sig_age/nrow(y), 2),
                                   n_sig_sex_fdr05 = n_sig_sex)
}

summary_tbl <- do.call(rbind, summary_rows)
if (!is.null(summary_tbl)) {
  summary_tbl <- summary_tbl[order(-summary_tbl$n_donors), ]
  write.csv(summary_tbl, file.path(out_dir, "fixedeffect_summary_by_unit.csv"), row.names = FALSE)
}
if (length(skip_rows) > 0) {
  skip_tbl <- do.call(rbind, skip_rows)
  write.csv(skip_tbl, file.path(out_dir, "fixedeffect_skipped_units.csv"), row.names = FALSE)
}

cat("\n=== 批次固定效应主模型汇总 ===\n")
print(summary_tbl, row.names = FALSE)
cat("\n完成。\n")
