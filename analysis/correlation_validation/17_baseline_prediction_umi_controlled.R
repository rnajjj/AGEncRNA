# 第17步：15号脚本的负对照(随机mRNA)本身R²中位数0.048，16号脚本查明主因是总UMI数/
# 检出基因数这类测序深度/复杂度的技术性因素(PC1平均R²=0.16-0.19，年龄/批次/性别
# 基本为0)。本脚本把这两个协变量从输入(50个通路打分)和输出(目标基因表达)里都
# 回归掉，再重新跑一遍15号脚本同样的岭回归+嵌套CV+真实目标vs负对照对比，检验
# 控制后"真实目标显著跑赢负对照"这个核心结论是变得更干净，还是真实目标本身也
# 明显下降(如果是后者，说明之前测到的部分"真实信号"混了技术性成分，要如实报告，
# 不能因为不符合预期就选择性忽略)。
#
# 控制方法：跟09/12号脚本一致的线性回归残差法——对每个通路打分(50个,跨donor)、
# 以及每个目标/负对照基因的表达残差，各自单独对(log_umi, n_genes_detected)做
# 线性回归取residuals，再对残差化后的通路打分矩阵做PCA(而不是先PCA再控制，这样
# 保证PC本身就是"控制技术因素之后"的主轴，不会又被技术因素主导)，其余流程(选
# 目标基因、负对照构造、岭回归、嵌套CV、置换检验、Wilcoxon对比)跟15号脚本完全一致。

# 数据根目录（原始工作区，含 rds 与 results/）由环境变量 AGENCRNA_ROOT 指定，见 configs/paths.example.env
PROJECT_ROOT <- Sys.getenv("AGENCRNA_ROOT")
if (!nzchar(PROJECT_ROOT)) stop("请先设置环境变量 AGENCRNA_ROOT")

suppressPackageStartupMessages({
  library(msigdbr)
  library(dplyr)
})

set.seed(20260903)
N_NEGCTRL_PER_UNIT <- 30
N_PERM <- 100
K_OUTER <- 5
K_INNER <- 5
LAMBDA_GRID <- exp(seq(log(1), log(10000), length.out = 15))
MIN_PATHWAY_GENES <- 5
MAX_PC <- 10

PROGRESS_FILE <- file.path(PROJECT_ROOT, "corre_test/logs/17_progress.txt")
write_progress <- function(msg) {
  cat(sprintf("[%s] %s\n", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), msg),
      file = PROGRESS_FILE, append = TRUE)
}
cat("", file = PROGRESS_FILE)
write_progress("脚本启动")

ridge_beta <- function(Xs, ys, lambda) {
  p <- ncol(Xs)
  solve(crossprod(Xs) + lambda * diag(p), crossprod(Xs, ys))
}
ridge_kfold_predict <- function(X, y, lambda, k, fold_id) {
  n <- length(y); preds <- numeric(n)
  for (fold in seq_len(k)) {
    test_idx <- which(fold_id == fold); train_idx <- setdiff(seq_len(n), test_idx)
    Xtr <- X[train_idx, , drop = FALSE]; ytr <- y[train_idx]; Xte <- X[test_idx, , drop = FALSE]
    mu_x <- colMeans(Xtr); sd_x <- apply(Xtr, 2, sd); sd_x[sd_x == 0] <- 1
    Xtr_s <- scale(Xtr, center = mu_x, scale = sd_x); Xte_s <- scale(Xte, center = mu_x, scale = sd_x)
    mu_y <- mean(ytr); sd_y <- sd(ytr); if (sd_y == 0) sd_y <- 1
    ytr_s <- (ytr - mu_y) / sd_y
    beta <- ridge_beta(Xtr_s, ytr_s, lambda)
    preds[test_idx] <- as.numeric(Xte_s %*% beta) * sd_y + mu_y
  }
  preds
}
r2_score <- function(y, pred) 1 - sum((y - pred)^2) / sum((y - mean(y))^2)
nested_ridge_cv <- function(X, y, lambda_grid, k_outer, k_inner) {
  n <- length(y); fold_outer <- sample(rep(seq_len(k_outer), length.out = n))
  preds <- numeric(n); chosen_lambdas <- numeric(k_outer)
  for (fo in seq_len(k_outer)) {
    test_idx <- which(fold_outer == fo); train_idx <- setdiff(seq_len(n), test_idx)
    Xtr_full <- X[train_idx, , drop = FALSE]; ytr_full <- y[train_idx]
    fold_inner <- sample(rep(seq_len(k_inner), length.out = length(train_idx)))
    mse_by_lambda <- sapply(lambda_grid, function(lam) {
      p_inner <- ridge_kfold_predict(Xtr_full, ytr_full, lam, k_inner, fold_inner)
      mean((p_inner - ytr_full)^2)
    })
    best_lambda <- lambda_grid[which.min(mse_by_lambda)]; chosen_lambdas[fo] <- best_lambda
    mu_x <- colMeans(Xtr_full); sd_x <- apply(Xtr_full, 2, sd); sd_x[sd_x == 0] <- 1
    Xtr_s <- scale(Xtr_full, center = mu_x, scale = sd_x)
    Xte_s <- scale(X[test_idx, , drop = FALSE], center = mu_x, scale = sd_x)
    mu_y <- mean(ytr_full); sd_y <- sd(ytr_full); if (sd_y == 0) sd_y <- 1
    ytr_s <- (ytr_full - mu_y) / sd_y
    beta <- ridge_beta(Xtr_s, ytr_s, best_lambda)
    preds[test_idx] <- as.numeric(Xte_s %*% beta) * sd_y + mu_y
  }
  list(r2 = r2_score(y, preds), preds = preds, fixed_lambda = median(chosen_lambdas))
}
score_pathways <- function(resid_mat, mrna_genes, pathway_list) {
  z <- t(scale(t(resid_mat[mrna_genes, , drop = FALSE])))
  scores <- list(); kept_pathways <- character(0)
  for (pname in names(pathway_list)) {
    genes_in_bg <- intersect(pathway_list[[pname]], mrna_genes)
    if (length(genes_in_bg) < MIN_PATHWAY_GENES) next
    scores[[pname]] <- colMeans(z[genes_in_bg, , drop = FALSE], na.rm = TRUE)
    kept_pathways <- c(kept_pathways, pname)
  }
  score_mat <- do.call(rbind, scores); rownames(score_mat) <- kept_pathways
  score_mat
}
resid_out_covar <- function(v, covar_df) as.numeric(residuals(lm(v ~ log_umi + n_genes_detected, data = covar_df)))
pca_reduce <- function(score_mat, max_pc) {
  n_donors <- ncol(score_mat)
  k <- max(2, min(max_pc, floor(n_donors / 4)))
  pr <- prcomp(t(score_mat), center = TRUE, scale. = TRUE)
  k <- min(k, ncol(pr$x))
  pr$x[, seq_len(k), drop = FALSE]
}

hallmark <- msigdbr(species = "Homo sapiens", collection = "H")
pathway_list <- split(hallmark$gene_symbol, hallmark$gs_name)

res_dir <- file.path(PROJECT_ROOT, "corre_test/results/clean_residuals")
out_dir <- file.path(PROJECT_ROOT, "corre_test/results/baseline_prediction")
units_summary <- read.csv(file.path(PROJECT_ROOT, "corre_test/results/clean_residuals_summary.csv"))
units <- units_summary$analysis_unit
raw <- readRDS(file.path(PROJECT_ROOT, "rerun/09_aging_ncRNA/results/pseudobulk/pseudobulk_all.rds"))

target_genes_tbl <- read.csv(file.path(out_dir, "..", "pathway_correlation", "baseline_target_gene_selection.csv"))
TARGET_LNCRNA <- target_genes_tbl$lncRNA_gene

run_one <- function(X, y, group_label, gene, u) {
  real <- nested_ridge_cv(X, y, LAMBDA_GRID, K_OUTER, K_INNER)
  perm_r2 <- numeric(N_PERM)
  for (i in seq_len(N_PERM)) {
    y_perm <- sample(y)
    fold_perm <- sample(rep(seq_len(K_OUTER), length.out = length(y_perm)))
    pred_perm <- ridge_kfold_predict(X, y_perm, real$fixed_lambda, K_OUTER, fold_perm)
    perm_r2[i] <- r2_score(y_perm, pred_perm)
  }
  emp_p <- (1 + sum(perm_r2 >= real$r2)) / (1 + N_PERM)
  data.frame(group = group_label, analysis_unit = u, gene = gene, n_donors = length(y),
             n_pc = ncol(X), real_r2 = real$r2, perm_r2_mean = mean(perm_r2),
             empirical_p = emp_p, fixed_lambda = real$fixed_lambda)
}

all_results <- list()
for (u_i in seq_along(units)) {
  u <- units[u_i]
  unit_tag <- gsub("[^A-Za-z0-9]+", "_", u)
  gl <- readRDS(file.path(res_dir, paste0(unit_tag, "_gene_lists.rds")))
  resid_mat <- readRDS(file.path(res_dir, paste0(unit_tag, "_residuals.rds")))
  mrna_genes_full <- gl$mrna_genes
  lncrna_genes <- gl$lncrna_genes
  dm2 <- gl$donor_meta

  targets_here <- intersect(TARGET_LNCRNA, lncrna_genes)
  set.seed(20260903 + u_i)
  negctrl_here <- sample(mrna_genes_full, min(N_NEGCTRL_PER_UNIT, length(mrna_genes_full)))
  if (length(targets_here) == 0 && length(negctrl_here) == 0) next

  # 协变量：跟09/12/16号脚本一致的构造
  pb_raw <- raw$pseudobulk[[u]][, dm2$personid, drop = FALSE]
  total_umi <- colSums(pb_raw); n_genes_detected_v <- colSums(pb_raw > 0)
  covar_df_full <- data.frame(log_umi = log2(total_umi), n_genes_detected = n_genes_detected_v,
                               row.names = dm2$personid)

  mrna_genes_bg <- setdiff(mrna_genes_full, negctrl_here)
  score_mat <- score_pathways(resid_mat, mrna_genes_bg, pathway_list)
  donors <- colnames(score_mat)
  covar_df <- covar_df_full[donors, , drop = FALSE]

  # 先把每个通路打分对(log_umi, n_genes_detected)回归掉，再做PCA
  score_mat_adj <- t(apply(score_mat, 1, resid_out_covar, covar_df = covar_df))
  colnames(score_mat_adj) <- donors
  X_pc <- pca_reduce(score_mat_adj, MAX_PC)
  donors_pc <- rownames(X_pc)
  covar_df_pc <- covar_df[donors_pc, , drop = FALSE]

  for (g in targets_here) {
    y_raw <- resid_mat[g, donors_pc]
    y_adj <- resid_out_covar(y_raw, covar_df_pc)
    all_results[[length(all_results) + 1]] <- run_one(X_pc, y_adj, "real_lncRNA_target", g, u)
  }
  for (g in negctrl_here) {
    y_raw <- resid_mat[g, donors_pc]
    y_adj <- resid_out_covar(y_raw, covar_df_pc)
    all_results[[length(all_results) + 1]] <- run_one(X_pc, y_adj, "negctrl_random_mRNA", g, u)
  }
  write_progress(sprintf("完成单元 %d/%d: %s (真实目标%d个, 负对照%d个, K=%d个主成分, 已控制UMI+检出基因数)",
                          u_i, length(units), u, length(targets_here), length(negctrl_here), ncol(X_pc)))
}

result_tbl <- do.call(rbind, all_results)
result_tbl$FDR <- p.adjust(result_tbl$empirical_p, method = "BH")
write.csv(result_tbl, file.path(out_dir, "baseline_prediction_umi_controlled_results.csv"), row.names = FALSE)

real_r2 <- result_tbl$real_r2[result_tbl$group == "real_lncRNA_target"]
neg_r2 <- result_tbl$real_r2[result_tbl$group == "negctrl_random_mRNA"]
wilcox_p <- tryCatch(wilcox.test(real_r2, neg_r2)$p.value, error = function(e) NA)

# 跟15号脚本(未控制UMI/复杂度)的结果对比
prev <- read.csv(file.path(out_dir, "baseline_prediction_fixed_results.csv"))
prev_real <- prev$real_r2[prev$group == "real_lncRNA_target"]
prev_neg <- prev$real_r2[prev$group == "negctrl_random_mRNA"]

write_progress("全部完成")

summary_txt <- file.path(out_dir, "baseline_prediction_umi_controlled_summary.txt")
sink(summary_txt, split = TRUE)
cat("=== Baseline预测实验(控制总UMI数+检出基因数之后) vs 控制前(15号脚本) ===\n\n")
cat(sprintf("真实目标: %d个组合 | 负对照: %d个组合\n\n", length(real_r2), length(neg_r2)))
cat("--- 控制UMI/复杂度之后 ---\n")
cat("真实目标 real_r2:\n"); print(summary(real_r2))
cat("负对照 real_r2:\n"); print(summary(neg_r2))
cat(sprintf("Wilcoxon(真实 vs 负对照): p=%.4e\n", wilcox_p))
cat(sprintf("真实目标 R²>0.3比例: %.1f%%  负对照 R²>0.3比例: %.1f%%\n", 100*mean(real_r2>0.3), 100*mean(neg_r2>0.3)))
cat(sprintf("真实目标 FDR<0.05比例: %.1f%%  负对照 FDR<0.05比例: %.1f%%\n\n",
            100*mean(result_tbl$FDR[result_tbl$group=="real_lncRNA_target"]<0.05),
            100*mean(result_tbl$FDR[result_tbl$group=="negctrl_random_mRNA"]<0.05)))

cat("--- 对比控制前(15号脚本) ---\n")
cat(sprintf("真实目标中位数R²: 控制前=%.3f -> 控制后=%.3f (变化%+.3f)\n",
            median(prev_real), median(real_r2), median(real_r2)-median(prev_real)))
cat(sprintf("负对照中位数R²:   控制前=%.3f -> 控制后=%.3f (变化%+.3f)\n",
            median(prev_neg), median(neg_r2), median(neg_r2)-median(prev_neg)))
cat(sprintf("真实-负对照中位数差距: 控制前=%.3f -> 控制后=%.3f\n",
            median(prev_real)-median(prev_neg), median(real_r2)-median(neg_r2)))
cat("\n完成。\n")
sink()
