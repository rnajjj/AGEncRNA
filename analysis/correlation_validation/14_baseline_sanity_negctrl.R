# 第14步：13号脚本baseline预测实验的结果R²中位数0.60、最高0.9997，跟此前单通路
# 相关性(|r|中位数0.2-0.4，对应R²约0.04-0.16)差距过大，需要排查是不是artifact。
#
# 怀疑：50个Hallmark通路本身高度互相关，岭回归可能是在重建一个低维的"捐献者整体
# 状态"共享因子(项目最早期就诊断过的"捐献者层面共享潜在因子"问题)，而不是学到了
# mRNA→lncRNA的特异性关系。如果这是真的，随便挑一批普通mRNA基因当"伪目标"(从
# 通路打分的mRNA背景池里剔除，保证不在X里出现，跟lncRNA目标基因的处理方式对齐)，
# 用同一套岭回归+嵌套CV+置换检验流程，应该也会跑出类似离谱的高R²。
#
# 做法：4个跨样本量大小的单元(pDC n=18, cDC2 n=24, Naive CD4 T cell n=52,
# Whole_PBMC n=58)，各随机抽30个mRNA基因当伪目标，从该单元的mRNA背景池里剔除
# 后重新算通路打分(保证伪目标基因不在X里)，其表达残差当y，跑跟13号脚本完全
# 相同的岭回归流程。若这些普通mRNA基因也跑出中位数R²>0.3-0.5这种量级，判定
# 13号脚本结果是shared low-rank confound artifact，不是真实的基因特异性预测能力。

# 数据根目录（原始工作区，含 rds 与 results/）由环境变量 AGENCRNA_ROOT 指定，见 configs/paths.example.env
PROJECT_ROOT <- Sys.getenv("AGENCRNA_ROOT")
if (!nzchar(PROJECT_ROOT)) stop("请先设置环境变量 AGENCRNA_ROOT")

suppressPackageStartupMessages({
  library(msigdbr)
  library(dplyr)
})

set.seed(20260903)
N_FAKE_TARGET <- 30
N_PERM <- 100
K_OUTER <- 5
K_INNER <- 5
LAMBDA_GRID <- exp(seq(log(0.1), log(1000), length.out = 15))
MIN_PATHWAY_GENES <- 5
TEST_UNITS <- c("pDC", "cDC2", "Naive CD4 T cell", "Whole_PBMC")

PROGRESS_FILE <- file.path(PROJECT_ROOT, "corre_test/logs/14_progress.txt")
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

hallmark <- msigdbr(species = "Homo sapiens", collection = "H")
pathway_list <- split(hallmark$gene_symbol, hallmark$gs_name)

res_dir <- file.path(PROJECT_ROOT, "corre_test/results/clean_residuals")
out_dir <- file.path(PROJECT_ROOT, "corre_test/results/baseline_prediction")

all_results <- list()
for (u in TEST_UNITS) {
  unit_tag <- gsub("[^A-Za-z0-9]+", "_", u)
  gl <- readRDS(file.path(res_dir, paste0(unit_tag, "_gene_lists.rds")))
  resid_mat <- readRDS(file.path(res_dir, paste0(unit_tag, "_residuals.rds")))
  mrna_genes_full <- gl$mrna_genes

  set.seed(20260903 + nchar(u))
  fake_targets <- sample(mrna_genes_full, N_FAKE_TARGET)
  mrna_genes_bg <- setdiff(mrna_genes_full, fake_targets)  # 把伪目标从背景池剔除，保证不出现在X里

  score_mat <- score_pathways(resid_mat, mrna_genes_bg, pathway_list)
  X <- t(score_mat)

  for (g in fake_targets) {
    y <- resid_mat[g, rownames(X)]
    real <- nested_ridge_cv(X, y, LAMBDA_GRID, K_OUTER, K_INNER)

    perm_r2 <- numeric(N_PERM)
    for (i in seq_len(N_PERM)) {
      y_perm <- sample(y)
      fold_perm <- sample(rep(seq_len(K_OUTER), length.out = length(y_perm)))
      pred_perm <- ridge_kfold_predict(X, y_perm, real$fixed_lambda, K_OUTER, fold_perm)
      perm_r2[i] <- r2_score(y_perm, pred_perm)
    }
    emp_p <- (1 + sum(perm_r2 >= real$r2)) / (1 + N_PERM)

    all_results[[length(all_results) + 1]] <- data.frame(
      analysis_unit = u, fake_target_mRNA_gene = g, n_donors = length(y), n_pathways = nrow(score_mat),
      real_r2 = real$r2, perm_r2_mean = mean(perm_r2), empirical_p = emp_p, fixed_lambda = real$fixed_lambda
    )
  }
  write_progress(sprintf("完成单元: %s (%d个伪目标mRNA测完)", u, length(fake_targets)))
}

result_tbl <- do.call(rbind, all_results)
result_tbl <- result_tbl[order(-result_tbl$real_r2), ]
write.csv(result_tbl, file.path(out_dir, "sanity_negctrl_random_mRNA_results.csv"), row.names = FALSE)
write_progress("全部完成")

summary_txt <- file.path(out_dir, "sanity_negctrl_summary_readable.txt")
sink(summary_txt, split = TRUE)
cat("=== 负对照：用随机mRNA基因当伪目标，测同一套岭回归流程是否也跑出离谱高R² ===\n\n")
cat("R²分布(随机mRNA伪目标):\n"); print(summary(result_tbl$real_r2))
cat(sprintf("\nreal_r2 > 0.3 的比例: %.1f%%\n", 100*mean(result_tbl$real_r2 > 0.3)))
cat("\n前15个:\n"); print(head(result_tbl, 15), row.names = FALSE)
cat("\n完成。\n")
sink()
