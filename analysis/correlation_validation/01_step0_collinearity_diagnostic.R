# Step 0（阻塞性诊断，先跑这个再决定后续模型A/B对比是否还有意义）：
# 检验batch(exp_names)与age的共线程度。背景：rerun/09_aging_ncRNA/31-34号脚本已发现
# batch-age R²=0.956、且"保护age不被batch吸收"后age变成残差矩阵里的主导因子(PC1解释
# 51.8%方差)。外部专家审阅后指出更尖锐的问题：既然batch解释了age 95.6%的方差，那么
# removeBatchEffect去掉batch的那一刻，age的绝大部分变异已经跟着走了——"模型A(去age)
# vs 模型B(保留age)"这个对照能不能立住，取决于批次内部到底还剩多少年龄变异可用。
# 本脚本对每个细胞类型分析单元(合格捐献者子集不同，分别算)给出三个诊断数字：
# 1. 去批次后age还剩多少有效变异：var(age) vs var(residuals(lm(age~exp_names)))
# 2. 每个批次内部年龄跨度(min/max/range/sd/n)分布，重点看零跨度批次和单人批次占比
# 3. age在~age_c+exp_names设计矩阵里的VIF(=1/(1-R²)，与第1点的R²是同一个数，
#    但VIF是更标准的共线性判读指标，经验阈值VIF>10认为严重共线)，以及设计矩阵条件数
#    (kappa()，经验阈值>30认为病态)

# 数据根目录（原始工作区，含 rds 与 results/）由环境变量 AGENCRNA_ROOT 指定，见 configs/paths.example.env
PROJECT_ROOT <- Sys.getenv("AGENCRNA_ROOT")
if (!nzchar(PROJECT_ROOT)) stop("请先设置环境变量 AGENCRNA_ROOT")

suppressPackageStartupMessages({
  library(dplyr)
})

MIN_CELLS_PER_DONOR <- 20
MIN_DONORS_PER_UNIT <- 15

raw <- readRDS(file.path(PROJECT_ROOT, "rerun/09_aging_ncRNA/results/pseudobulk/pseudobulk_all.rds"))
donor_meta_list <- raw$donor_meta

EXCLUDE_UNITS <- c("Low_confidence_pending_review",
                    "Low_confidence_NK_leaning_pending_review",
                    "Mixed_CD4CD8_cytotoxic_pending_review")
units <- setdiff(names(donor_meta_list), EXCLUDE_UNITS)

out_dir <- file.path(PROJECT_ROOT, "corre_test/results")
batch_detail_dir <- file.path(out_dir, "batch_diagnostic")
dir.create(batch_detail_dir, recursive = TRUE, showWarnings = FALSE)

summary_rows <- list()
batch_detail_rows <- list()

for (u in units) {
  dm <- donor_meta_list[[u]]
  keep <- dm$gender %in% c("F", "M") & dm$n_cells >= MIN_CELLS_PER_DONOR
  dm2 <- dm[keep, ]
  if (nrow(dm2) < MIN_DONORS_PER_UNIT) {
    cat(sprintf("[跳过] %s: 合格捐献者仅%d个(<%d阈值)\n", u, nrow(dm2), MIN_DONORS_PER_UNIT))
    next
  }
  dm2$exp_names <- factor(dm2$exp_names)
  dm2$age_c <- dm2$age - mean(dm2$age)

  # 1. 去批次后年龄还剩多少有效变异
  var_age_total <- var(dm2$age)
  fit_age_batch <- lm(age ~ exp_names, data = dm2)
  r2_age_batch <- summary(fit_age_batch)$r.squared
  var_age_resid <- var(residuals(fit_age_batch))
  pct_age_remaining <- 100 * var_age_resid / var_age_total

  # 2. 批次内部年龄跨度
  batch_age_stats <- dm2 %>%
    group_by(exp_names) %>%
    summarise(n = n(), age_min = min(age), age_max = max(age),
              age_range = age_max - age_min, age_sd = sd(age), .groups = "drop")
  batch_age_stats$analysis_unit <- u
  batch_detail_rows[[u]] <- batch_age_stats

  n_batches <- nrow(batch_age_stats)
  n_batches_zero_range <- sum(batch_age_stats$age_range == 0, na.rm = TRUE)
  n_batches_singleton <- sum(batch_age_stats$n == 1)

  # 3. VIF(单个连续协变量对其余设计矩阵的VIF = 1/(1-R²)，R²即上面算出的r2_age_batch)
  #    + 设计矩阵条件数
  vif_val <- 1 / (1 - r2_age_batch)
  X <- model.matrix(~ age_c + exp_names, data = dm2)
  cond_num <- kappa(X)

  summary_rows[[u]] <- data.frame(
    analysis_unit = u, n_donors = nrow(dm2), n_batches = n_batches,
    n_batches_zero_age_range = n_batches_zero_range,
    n_batches_singleton = n_batches_singleton,
    pct_batches_zero_or_singleton = round(100 * (n_batches_zero_range + n_batches_singleton) / n_batches, 1),
    r2_age_on_batch = round(r2_age_batch, 4),
    pct_age_variance_remaining_after_batch = round(pct_age_remaining, 2),
    age_VIF = round(vif_val, 2),
    design_matrix_condition_number = round(cond_num, 1)
  )
  cat(sprintf("[完成] %s: n_donors=%d, batch数=%d(零跨度%d+单人%d, 占%.1f%%), batch解释age的R²=%.4f, 去批次后剩余age方差=%.2f%%, age的VIF=%.2f, 设计矩阵条件数=%.1f\n",
              u, nrow(dm2), n_batches, n_batches_zero_range, n_batches_singleton,
              100 * (n_batches_zero_range + n_batches_singleton) / n_batches,
              r2_age_batch, pct_age_remaining, vif_val, cond_num))
}

summary_tbl <- do.call(rbind, summary_rows)
summary_tbl <- summary_tbl[order(-summary_tbl$age_VIF), ]
write.csv(summary_tbl, file.path(out_dir, "step0_collinearity_summary.csv"), row.names = FALSE)

batch_detail_tbl <- do.call(rbind, batch_detail_rows)
write.csv(batch_detail_tbl, file.path(batch_detail_dir, "batch_age_ranges_by_unit.csv"), row.names = FALSE)

cat("\n=== Step0共线性诊断汇总(按age VIF降序) ===\n")
print(summary_tbl, row.names = FALSE)

cat("\n=== 判读参考 ===\n")
cat("VIF>10 通常认为严重共线；条件数>30 通常认为设计矩阵病态。\n")
cat("若多数单元age的VIF很高、去批次后剩余age方差比例很低，说明'模型A(严格去age) vs\n")
cat("模型B(保留age)'这个对照在本数据上区分度有限，模型A估计出的'去age后信号'主要靠\n")
cat("批次内部所剩无几的年龄变异支撑，标准误会很大、结果不稳定，需要在报告结论时明确\n")
cat("这一局限，而不是把模型A当作能完全'干净'剔除年龄效应的金标准。\n")
cat("\n完成。\n")
