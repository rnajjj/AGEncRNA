# 第4步：单个mRNA层面的lncRNA-mRNA相关性检验，在03号脚本产出的干净残差矩阵上进行
# (batch+Sex已去除，不保护age，09_aging_ncRNA/02号验证脚本已确认这版残差没有主导性
# 全局混杂——PC1从51.8%降到15.0%，且不再与age/Sex/exp_names相关)。
#
# 每个分析单元同时跑两件事，用同一套流程、同一批残差矩阵，方便直接对比：
# (a) 真实分析：lncRNA(检出率过滤后的最终目标集) vs mRNA背景池
# (b) 阴性对照：从mRNA背景池随机抽取、数量对齐的"假目标"(与背景池互斥) vs 剩余mRNA背景池
#     ——此前rerun/09_aging_ncRNA/32号脚本用同样设计的阴性对照，在"保护age"的旧版残差上
#     测出94%-100%的假阳性率；本次目的是验证清除年龄主导混杂后，这个假阳性率是否降到
#     合理水平
#
# 统计方法(与rerun/09_aging_ncRNA/31-33号脚本一致，已验证实现正确、置换次数已收敛)：
# Spearman相关(秩变换+crossprod矩阵乘法) + 置换检验(打乱lncRNA/假目标的捐献者对应关系，
# 重算"每个目标基因的最强mRNA相关系数"，构造经验零分布)，N_PERM从200提到1000(此前
# 验证过200次的零分布分位数已收敛，提到1000主要是让单个基因的经验p值分辨率更细，
# 便于BH FDR排序在大量并列p值时更可靠)，细胞类型内部BH校正。

# 数据根目录（原始工作区，含 rds 与 results/）由环境变量 AGENCRNA_ROOT 指定，见 configs/paths.example.env
PROJECT_ROOT <- Sys.getenv("AGENCRNA_ROOT")
if (!nzchar(PROJECT_ROOT)) stop("请先设置环境变量 AGENCRNA_ROOT")

suppressPackageStartupMessages({
  library(dplyr)
})

set.seed(20260902)
N_PERM <- 1000
TOP_N_PARTNERS_SAVE <- 20
FDR_SAVE_PARTNERS <- 0.25
PROGRESS_EVERY <- 100  # 每跑完这么多次置换，往进度文件里写一行

res_dir <- file.path(PROJECT_ROOT, "corre_test/results/clean_residuals")
out_dir <- file.path(PROJECT_ROOT, "corre_test/results/single_mRNA_correlation")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(out_dir, "real"), showWarnings = FALSE)
dir.create(file.path(out_dir, "negctrl"), showWarnings = FALSE)

# 进度文件：直接用cat(..., file=, append=TRUE)写，不经过R的stdout/console，
# 不受conda run包装器打印子进程输出时的编码崩溃问题影响(此前31/32/33号脚本都因为
# 依赖console打印丢过结果，见rerun/09_aging_ncRNA/change.log 2026-08-19/09-01~02记录)。
# 随时用tail/cat读这个文件就知道跑到哪个单元、哪个阶段、第几次置换。
PROGRESS_FILE <- file.path(PROJECT_ROOT, "corre_test/logs/04_progress.txt")
write_progress <- function(msg) {
  cat(sprintf("[%s] %s\n", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), msg),
      file = PROGRESS_FILE, append = TRUE)
}
cat("", file = PROGRESS_FILE)  # 清空/新建进度文件
write_progress(sprintf("脚本启动，N_PERM=%d", N_PERM))

units_summary <- read.csv(file.path(PROJECT_ROOT, "corre_test/results/clean_residuals_summary.csv"))
units <- units_summary$analysis_unit
write_progress(sprintf("共%d个分析单元待处理: %s", length(units), paste(units, collapse = " | ")))

rank_scale <- function(mat) {
  r <- apply(mat, 2, rank)
  s <- scale(r)
  s[is.na(s)] <- 0
  s
}
spearman_matrix <- function(Xs, Ys, n) crossprod(Xs, Ys) / (n - 1)

run_one <- function(resid_mat, target_genes, bg_genes, n_perm, progress_label) {
  X <- t(resid_mat[bg_genes, , drop = FALSE])
  Y <- t(resid_mat[target_genes, , drop = FALSE])
  n <- nrow(X)
  Xs <- rank_scale(X)
  Ys <- rank_scale(Y)
  R_obs <- spearman_matrix(Xs, Ys, n)

  best_idx <- apply(R_obs, 2, function(col) which.max(abs(col)))
  best_r <- R_obs[cbind(best_idx, seq_along(best_idx))]
  best_partner <- bg_genes[best_idx]

  write_progress(sprintf("%s: 开始置换检验(n_donors=%d, mRNA背景=%d, 目标基因=%d, 共%d次置换)",
                          progress_label, n, length(bg_genes), length(target_genes), n_perm))
  t_perm_start <- Sys.time()
  perm_maxr <- matrix(NA_real_, nrow = n_perm, ncol = ncol(Ys))
  for (p in seq_len(n_perm)) {
    perm_idx <- sample(n)
    Rp <- spearman_matrix(Xs, Ys[perm_idx, , drop = FALSE], n)
    perm_maxr[p, ] <- apply(abs(Rp), 2, max)
    if (p %% PROGRESS_EVERY == 0 || p == n_perm) {
      elapsed_sec <- as.numeric(difftime(Sys.time(), t_perm_start, units = "secs"))
      eta_sec <- elapsed_sec / p * (n_perm - p)
      write_progress(sprintf("%s: 置换%d/%d (%.1f%%)，已用时%.0fs，预计还需%.0fs",
                              progress_label, p, n_perm, 100 * p / n_perm, elapsed_sec, eta_sec))
    }
  }
  emp_p <- vapply(seq_along(best_r), function(i) {
    (1 + sum(perm_maxr[, i] >= abs(best_r[i]))) / (n_perm + 1)
  }, numeric(1))
  fdr <- p.adjust(emp_p, method = "BH")

  list(R_obs = R_obs, best_partner = best_partner, best_r = as.numeric(best_r),
       emp_p = emp_p, fdr = fdr, bg_genes = bg_genes, target_genes = target_genes, n = n)
}

master_rows <- list()
t_start_all <- Sys.time()

for (u_i in seq_along(units)) {
  u <- units[u_i]
  unit_tag <- gsub("[^A-Za-z0-9]+", "_", u)
  write_progress(sprintf("===== 开始单元 %d/%d: %s =====", u_i, length(units), u))
  resid_mat <- readRDS(file.path(res_dir, paste0(unit_tag, "_residuals.rds")))
  gl <- readRDS(file.path(res_dir, paste0(unit_tag, "_gene_lists.rds")))
  mrna_genes <- gl$mrna_genes
  lncrna_genes <- gl$lncrna_genes
  t0 <- Sys.time()

  # (a) 真实分析
  res_real <- run_one(resid_mat, lncrna_genes, mrna_genes, N_PERM,
                       progress_label = sprintf("%s[真实]", u))
  real_tbl <- data.frame(
    analysis_unit = u, lncRNA_gene = res_real$target_genes,
    best_mRNA_partner = res_real$best_partner, spearman_r = res_real$best_r,
    abs_r = abs(res_real$best_r), empirical_p = res_real$emp_p, FDR_within_unit = res_real$fdr,
    n_donors = res_real$n, n_mRNA_background = length(mrna_genes), n_lncRNA_tested = length(lncrna_genes)
  )
  real_tbl <- real_tbl[order(real_tbl$FDR_within_unit, -real_tbl$abs_r), ]
  write.csv(real_tbl, file.path(out_dir, "real", paste0(unit_tag, "_real_summary.csv")), row.names = FALSE)

  sig_lnc <- real_tbl$lncRNA_gene[real_tbl$FDR_within_unit < FDR_SAVE_PARTNERS]
  if (length(sig_lnc) > 0) {
    partner_rows <- list()
    for (g in sig_lnc) {
      col_idx <- match(g, res_real$target_genes)
      r_vec <- res_real$R_obs[, col_idx]
      ord <- order(-abs(r_vec))
      topn <- min(TOP_N_PARTNERS_SAVE, length(r_vec))
      partner_rows[[g]] <- data.frame(analysis_unit = u, lncRNA_gene = g,
                                       mRNA_gene = mrna_genes[ord][seq_len(topn)],
                                       spearman_r = r_vec[ord][seq_len(topn)], rank = seq_len(topn))
    }
    write.csv(do.call(rbind, partner_rows),
              file.path(out_dir, "real", paste0(unit_tag, "_top", TOP_N_PARTNERS_SAVE, "_partners_FDRlt", FDR_SAVE_PARTNERS, ".csv")),
              row.names = FALSE)
  }

  # (b) 阴性对照：随机抽等量mRNA当假目标，与背景池互斥
  fake_target <- sample(mrna_genes, length(lncrna_genes))
  bg_for_negctrl <- setdiff(mrna_genes, fake_target)
  res_neg <- run_one(resid_mat, fake_target, bg_for_negctrl, N_PERM,
                      progress_label = sprintf("%s[阴性对照]", u))
  neg_tbl <- data.frame(
    analysis_unit = u, fake_target_gene = res_neg$target_genes,
    best_mRNA_partner = res_neg$best_partner, spearman_r = res_neg$best_r,
    abs_r = abs(res_neg$best_r), empirical_p = res_neg$emp_p, FDR_within_unit = res_neg$fdr,
    n_donors = res_neg$n, n_mRNA_background = length(bg_for_negctrl), n_fake_target = length(fake_target)
  )
  write.csv(neg_tbl, file.path(out_dir, "negctrl", paste0(unit_tag, "_negctrl_summary.csv")), row.names = FALSE)

  elapsed <- round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1)
  n_fdr05_real <- sum(real_tbl$FDR_within_unit < 0.05)
  n_fdr05_neg <- sum(neg_tbl$FDR_within_unit < 0.05)
  write_progress(sprintf("===== 完成单元 %d/%d: %s (%.1fmin) 真实FDR<0.05=%d/%d(%.1f%%), 阴性对照FDR<0.05=%d/%d(%.1f%%) =====",
                          u_i, length(units), u, elapsed, n_fdr05_real, nrow(real_tbl), 100 * n_fdr05_real / nrow(real_tbl),
                          n_fdr05_neg, nrow(neg_tbl), 100 * n_fdr05_neg / nrow(neg_tbl)))

  master_rows[[u]] <- data.frame(
    analysis_unit = u, n_donors = res_real$n,
    n_mRNA_background = length(mrna_genes), n_lncRNA_tested = length(lncrna_genes),
    real_n_FDR_lt_0.05 = n_fdr05_real, real_pct_FDR_lt_0.05 = round(100 * n_fdr05_real / nrow(real_tbl), 2),
    real_median_best_abs_r = round(median(real_tbl$abs_r), 3),
    negctrl_n_FDR_lt_0.05 = n_fdr05_neg, negctrl_pct_FDR_lt_0.05 = round(100 * n_fdr05_neg / nrow(neg_tbl), 2),
    negctrl_median_best_abs_r = round(median(neg_tbl$abs_r), 3)
  )
}

master_tbl <- do.call(rbind, master_rows)
write.csv(master_tbl, file.path(out_dir, "master_summary_real_vs_negctrl.csv"), row.names = FALSE)

total_elapsed <- round(as.numeric(difftime(Sys.time(), t_start_all, units = "mins")), 1)
write_progress(sprintf("全部完成，总用时%.1f分钟，结果见master_summary_real_vs_negctrl.csv", total_elapsed))

# 汇总表额外用sink()写一份人类可读的文本版(conda run包装器打印console输出时遇中文字符
# 会崩溃丢失，见此前多次记录；CSV本身不受影响，这里只是额外存一份方便直接查看，不依赖console)
summary_txt <- file.path(out_dir, "master_summary_real_vs_negctrl_readable.txt")
sink(summary_txt, split = TRUE)
cat(sprintf("=== 全部完成，总用时%.1f分钟 ===\n", total_elapsed))
cat("\n=== 真实分析 vs 阴性对照 汇总(按细胞类型) ===\n")
print(master_tbl, row.names = FALSE)
cat("\n完成。\n")
sink()
