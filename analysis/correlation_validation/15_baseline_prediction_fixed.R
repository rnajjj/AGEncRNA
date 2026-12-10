# 第15步：13号脚本baseline的修复版。14号脚本已证实原始设计是artifact——50个高度
# 互相关的Hallmark通路特征在n=16-58下正则化不够，岭回归实际是在重建一个低维的
# "捐献者整体状态"共享信号，不分mRNA/lncRNA，随机基因也能跑出同样离谱的高R²。
#
# 修复：
#   1. 特征降维：对50个通路打分矩阵做PCA，只留前K个主成分(K跟着每个单元的捐献者数
#      动态调整，K=min(10, floor(n_donors/4))，强制模型自由度远小于n，不再依赖50个
#      冗余特征)。
#   2. 抬高正则化下限：LAMBDA_GRID下限从0.1提到1，避免嵌套CV选出接近不正则化的解。
#   3. **真实目标 vs 随机基因负对照绑定在同一次运行里**，不再分两个独立脚本，直接
#      对比两组R²分布(Wilcoxon检验)，只有真实目标显著跑赢负对照才算有证据价值。
#
# 目标基因清单复用13号脚本已选定的50个(baseline_target_gene_selection.csv，按
# 最佳单pair强度选，非n_pathways_robust)。负对照：每个单元独立随机抽30个mRNA基因
# (从通路打分背景池剔除，保证不出现在X里)。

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

PROGRESS_FILE <- file.path(PROJECT_ROOT, "corre_test/logs/15_progress.txt")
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
pca_reduce <- function(score_mat, max_pc) {
  # score_mat: pathway x donor -> PCA跨donor做，取前K个主成分当新特征(donor x K)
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

  targets_here <- intersect(TARGET_LNCRNA, lncrna_genes)
  set.seed(20260903 + u_i)
  negctrl_here <- sample(mrna_genes_full, min(N_NEGCTRL_PER_UNIT, length(mrna_genes_full)))

  if (length(targets_here) == 0 && length(negctrl_here) == 0) next

  mrna_genes_bg <- setdiff(mrna_genes_full, negctrl_here)  # 负对照基因不进X
  score_mat <- score_pathways(resid_mat, mrna_genes_bg, pathway_list)
  X_pc <- pca_reduce(score_mat, MAX_PC)
  donors <- rownames(X_pc)

  for (g in targets_here) {
    y <- resid_mat[g, donors]
    all_results[[length(all_results) + 1]] <- run_one(X_pc, y, "real_lncRNA_target", g, u)
  }
  for (g in negctrl_here) {
    y <- resid_mat[g, donors]
    all_results[[length(all_results) + 1]] <- run_one(X_pc, y, "negctrl_random_mRNA", g, u)
  }
  write_progress(sprintf("完成单元 %d/%d: %s (真实目标%d个, 负对照%d个, K=%d个主成分)",
                          u_i, length(units), u, length(targets_here), length(negctrl_here), ncol(X_pc)))
}

result_tbl <- do.call(rbind, all_results)
result_tbl$FDR <- p.adjust(result_tbl$empirical_p, method = "BH")
write.csv(result_tbl, file.path(out_dir, "baseline_prediction_fixed_results.csv"), row.names = FALSE)

real_r2 <- result_tbl$real_r2[result_tbl$group == "real_lncRNA_target"]
neg_r2 <- result_tbl$real_r2[result_tbl$group == "negctrl_random_mRNA"]
wilcox_p <- tryCatch(wilcox.test(real_r2, neg_r2)$p.value, error = function(e) NA)

write_progress("全部完成")

summary_txt <- file.path(out_dir, "baseline_prediction_fixed_summary_readable.txt")
sink(summary_txt, split = TRUE)
cat("=== Baseline预测实验(修复版：PCA降维+抬高正则化下限+真实目标vs负对照同批对比) ===\n\n")
cat(sprintf("真实lncRNA目标: %d个组合 | 负对照随机mRNA: %d个组合\n\n", length(real_r2), length(neg_r2)))
cat("真实目标 real_r2 分布:\n"); print(summary(real_r2))
cat("\n负对照 real_r2 分布:\n"); print(summary(neg_r2))
cat(sprintf("\nWilcoxon检验(真实目标 vs 负对照 real_r2分布是否有差异): p=%.4e\n", wilcox_p))
cat(sprintf("真实目标 real_r2>0.3 比例: %.1f%%  |  负对照 real_r2>0.3 比例: %.1f%%\n",
            100*mean(real_r2>0.3), 100*mean(neg_r2>0.3)))
cat(sprintf("真实目标 FDR<0.05 比例: %.1f%%  |  负对照 FDR<0.05 比例: %.1f%%\n",
            100*mean(result_tbl$FDR[result_tbl$group=="real_lncRNA_target"]<0.05),
            100*mean(result_tbl$FDR[result_tbl$group=="negctrl_random_mRNA"]<0.05)))
real_tbl <- result_tbl[result_tbl$group == "real_lncRNA_target", ]
real_tbl <- real_tbl[order(-real_tbl$real_r2), ]
cat("\n=== 真实目标R²最高的前20个组合 ===\n")
print(head(real_tbl, 20), row.names = FALSE)
cat("\n完成。\n")
sink()
