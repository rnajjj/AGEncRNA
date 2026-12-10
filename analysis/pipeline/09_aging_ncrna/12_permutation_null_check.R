# 置换检验：直接证明基线模型34.9%/36.6%的"显著"基因比例是否明显超出零假设下的随机水平。
# 把年龄标签在合格捐献者间随机打乱(打破真实的批次-年龄关联)，用同一套edgeR流程重跑，
# 重复N次，统计每次置换后FDR<0.05的基因数分布，跟真实观测值对比。

# 数据根目录（原始工作区，含 rds 与 results/）由环境变量 AGENCRNA_ROOT 指定，见 configs/paths.example.env
PROJECT_ROOT <- Sys.getenv("AGENCRNA_ROOT")
if (!nzchar(PROJECT_ROOT)) stop("请先设置环境变量 AGENCRNA_ROOT")

library(edgeR)

MIN_CELLS_PER_DONOR <- 20
N_PERM <- 100
set.seed(42)

raw <- readRDS(file.path(PROJECT_ROOT, "rerun/09_aging_ncRNA/results/pseudobulk/pseudobulk_all.rds"))
pseudobulk_list <- raw$pseudobulk
donor_meta_list <- raw$donor_meta

out_dir <- file.path(PROJECT_ROOT, "rerun/09_aging_ncRNA/results/permutation_check")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

run_perm_test <- function(unit, n_perm) {
  pb <- pseudobulk_list[[unit]]
  dm <- donor_meta_list[[unit]]
  keep <- dm$gender %in% c("F", "M") & dm$n_cells >= MIN_CELLS_PER_DONOR
  dm <- dm[keep, ]
  dm$Sex <- factor(dm$gender, levels = c("F", "M"))
  pb <- pb[, dm$personid, drop = FALSE]

  design_real <- model.matrix(~ age + Sex, data = dm)
  y <- DGEList(counts = pb, samples = dm)
  keep_genes <- filterByExpr(y, design = design_real)
  y <- y[keep_genes, , keep.lib.sizes = FALSE]
  y <- calcNormFactors(y, method = "TMM")

  fit_one <- function(age_vec) {
    dm_tmp <- dm; dm_tmp$age <- age_vec
    design <- model.matrix(~ age + Sex, data = dm_tmp)
    yy <- estimateDisp(y, design)
    fit <- glmQLFit(yy, design)
    qlf <- glmQLFTest(fit, coef = "age")
    tt <- topTags(qlf, n = Inf, adjust.method = "BH")$table
    sum(tt$FDR < 0.05)
  }

  n_sig_real <- fit_one(dm$age)
  cat(sprintf("[%s] 真实数据: %d个捐献者, %d个基因, Age显著(FDR<0.05)=%d (%.1f%%)\n",
              unit, nrow(dm), nrow(y), n_sig_real, 100*n_sig_real/nrow(y)))

  n_sig_perm <- integer(n_perm)
  for (i in seq_len(n_perm)) {
    perm_age <- sample(dm$age)
    n_sig_perm[i] <- fit_one(perm_age)
    if (i %% 20 == 0) cat(sprintf("  ...置换%d/%d完成\n", i, n_perm))
  }

  empirical_p <- (sum(n_sig_perm >= n_sig_real) + 1) / (n_perm + 1)
  cat(sprintf("[%s] 置换零分布: 均值=%.1f, 中位数=%.0f, 范围=%d-%d, 经验p值(真实值>=置换值的比例)=%.4f\n\n",
              unit, mean(n_sig_perm), median(n_sig_perm), min(n_sig_perm), max(n_sig_perm), empirical_p))

  res <- data.frame(analysis_unit = unit, n_donors = nrow(dm), n_genes_tested = nrow(y),
                     n_sig_real = n_sig_real, pct_sig_real = 100*n_sig_real/nrow(y),
                     perm_mean = mean(n_sig_perm), perm_median = median(n_sig_perm),
                     perm_min = min(n_sig_perm), perm_max = max(n_sig_perm), empirical_p = empirical_p)
  write.csv(data.frame(perm_n_sig = n_sig_perm), file.path(out_dir, paste0(gsub("[^A-Za-z0-9]+","_",unit), "_perm_null_distribution.csv")), row.names = FALSE)
  res
}

results <- do.call(rbind, lapply(c("Whole_PBMC", "CD14 monocyte"), run_perm_test, n_perm = N_PERM))
write.csv(results, file.path(out_dir, "permutation_test_summary.csv"), row.names = FALSE)
cat("=== 置换检验汇总 ===\n")
print(results, row.names = FALSE)
cat("\n完成。\n")
