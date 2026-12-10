# 第13步(第4步/baseline预测实验)：用整条mRNA通路打分预测具体lncRNA表达量，测真正
# 的预测精度(留出集R²)，而不是相关系数显著不显著。回答"这个信号强到能用来预测吗"。
#
# 选目标基因的方法(用户明确提醒的坑，直接对应12号脚本刚证明的结构性偏差)：
# 不用n_pathways_robust(跨多少个通路都稳健，这个计数指标被n_units_tested结构性
# 污染，按它选会把"广谱伪影"基因重新选回来)。改为：从crosscell_replication_
# robust_candidates.csv(已要求跨>=2个细胞类型复现且方向一致)里，每个lncRNA取它
# 最强的单个(lncRNA,pathway)pair(按n_celltypes_significant降序、mean_abs_r降序)，
# 按这个"最佳单pair强度"给lncRNA排名，选前50个——测的是"这个lncRNA有没有至少一个
# 强、稳的通路关系"，不是"广泛沾边多少个通路"。
#
# 输入：50个Hallmark通路打分(复用07号脚本的score_pathways，donor层面)
# 输出：目标lncRNA的表达残差(具体基因，不是通路级打分)
# 方法：岭回归(base R矩阵解析解，glmnet未装，手写避免临时装包)。
#   真实评估：5折外层CV，每折内部再做5折CV选lambda(嵌套CV，避免"用同一份数据选
#   参数又拿来评估"的乐观偏差)，得到留出集预测，算R²=1-SSres/SStot。
#   置换零分布：把y的donor顺序打乱100次，固定用真实数据嵌套CV选出的lambda中位数
#   (不给每次置换都重新做嵌套调参，计算量顶不住，这是明确记录的简化)，同样5折CV
#   算R²，经验p值=（1+置换R²>=真实R²的次数）/(1+100)。
# 覆盖范围：每个选中的lncRNA，在它出现过的全部单元里都测(不只挑复现最强的那几个
# 单元)，如实呈现包括不复现场景在内的完整情况。

# 数据根目录（原始工作区，含 rds 与 results/）由环境变量 AGENCRNA_ROOT 指定，见 configs/paths.example.env
PROJECT_ROOT <- Sys.getenv("AGENCRNA_ROOT")
if (!nzchar(PROJECT_ROOT)) stop("请先设置环境变量 AGENCRNA_ROOT")

suppressPackageStartupMessages({
  library(msigdbr)
  library(dplyr)
})

set.seed(20260903)
N_TARGET_LNCRNA <- 50
N_PERM <- 100
K_OUTER <- 5
K_INNER <- 5
LAMBDA_GRID <- exp(seq(log(0.1), log(1000), length.out = 15))
MIN_PATHWAY_GENES <- 5

PROGRESS_FILE <- file.path(PROJECT_ROOT, "corre_test/logs/13_progress.txt")
write_progress <- function(msg) {
  cat(sprintf("[%s] %s\n", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), msg),
      file = PROGRESS_FILE, append = TRUE)
}
cat("", file = PROGRESS_FILE)
write_progress("脚本启动")

# ---------- 1. 选目标基因(明确不用n_pathways_robust) ----------
pathway_dir <- file.path(PROJECT_ROOT, "corre_test/results/pathway_correlation")
robust <- read.csv(file.path(pathway_dir, "crosscell_replication_robust_candidates.csv"))

# 每个lncRNA的最佳单pair：先按(n_celltypes_significant, mean_abs_r)双key排序，
# 再取每个基因的第一条(distinct保留首次出现)，避免slice_max只按单一key排序的问题
best_pair <- robust %>%
  arrange(desc(n_celltypes_significant), desc(mean_abs_r)) %>%
  distinct(lncRNA_gene, .keep_all = TRUE)

target_genes_tbl <- best_pair %>%
  arrange(desc(n_celltypes_significant), desc(mean_abs_r)) %>%
  head(N_TARGET_LNCRNA)
write.csv(target_genes_tbl, file.path(pathway_dir, "baseline_target_gene_selection.csv"), row.names = FALSE)
TARGET_LNCRNA <- target_genes_tbl$lncRNA_gene
write_progress(sprintf("选定%d个目标lncRNA(按最佳单pair强度排名，非n_pathways_robust)。最强: %s(最佳pair=%s, %d个细胞类型, |r|=%.3f)",
                        length(TARGET_LNCRNA), TARGET_LNCRNA[1], target_genes_tbl$pathway[1],
                        target_genes_tbl$n_celltypes_significant[1], target_genes_tbl$mean_abs_r[1]))

# ---------- 2. 岭回归工具函数 ----------
ridge_beta <- function(Xs, ys, lambda) {
  p <- ncol(Xs)
  solve(crossprod(Xs) + lambda * diag(p), crossprod(Xs, ys))
}

ridge_kfold_predict <- function(X, y, lambda, k, fold_id) {
  n <- length(y)
  preds <- numeric(n)
  for (fold in seq_len(k)) {
    test_idx <- which(fold_id == fold)
    train_idx <- setdiff(seq_len(n), test_idx)
    Xtr <- X[train_idx, , drop = FALSE]; ytr <- y[train_idx]
    Xte <- X[test_idx, , drop = FALSE]
    mu_x <- colMeans(Xtr); sd_x <- apply(Xtr, 2, sd); sd_x[sd_x == 0] <- 1
    Xtr_s <- scale(Xtr, center = mu_x, scale = sd_x)
    Xte_s <- scale(Xte, center = mu_x, scale = sd_x)
    mu_y <- mean(ytr); sd_y <- sd(ytr); if (sd_y == 0) sd_y <- 1
    ytr_s <- (ytr - mu_y) / sd_y
    beta <- ridge_beta(Xtr_s, ytr_s, lambda)
    preds[test_idx] <- as.numeric(Xte_s %*% beta) * sd_y + mu_y
  }
  preds
}

r2_score <- function(y, pred) 1 - sum((y - pred)^2) / sum((y - mean(y))^2)

nested_ridge_cv <- function(X, y, lambda_grid, k_outer, k_inner) {
  n <- length(y)
  fold_outer <- sample(rep(seq_len(k_outer), length.out = n))
  preds <- numeric(n)
  chosen_lambdas <- numeric(k_outer)
  for (fo in seq_len(k_outer)) {
    test_idx <- which(fold_outer == fo)
    train_idx <- setdiff(seq_len(n), test_idx)
    Xtr_full <- X[train_idx, , drop = FALSE]; ytr_full <- y[train_idx]
    fold_inner <- sample(rep(seq_len(k_inner), length.out = length(train_idx)))
    mse_by_lambda <- sapply(lambda_grid, function(lam) {
      p_inner <- ridge_kfold_predict(Xtr_full, ytr_full, lam, k_inner, fold_inner)
      mean((p_inner - ytr_full)^2)
    })
    best_lambda <- lambda_grid[which.min(mse_by_lambda)]
    chosen_lambdas[fo] <- best_lambda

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
  scores <- list()
  kept_pathways <- character(0)
  for (pname in names(pathway_list)) {
    genes_in_bg <- intersect(pathway_list[[pname]], mrna_genes)
    if (length(genes_in_bg) < MIN_PATHWAY_GENES) next
    scores[[pname]] <- colMeans(z[genes_in_bg, , drop = FALSE], na.rm = TRUE)
    kept_pathways <- c(kept_pathways, pname)
  }
  score_mat <- do.call(rbind, scores)
  rownames(score_mat) <- kept_pathways
  score_mat
}

# ---------- 3. 通路集 + 数据路径 ----------
hallmark <- msigdbr(species = "Homo sapiens", collection = "H")
pathway_list <- split(hallmark$gene_symbol, hallmark$gs_name)

res_dir <- file.path(PROJECT_ROOT, "corre_test/results/clean_residuals")
out_dir <- file.path(PROJECT_ROOT, "corre_test/results/baseline_prediction")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
units_summary <- read.csv(file.path(PROJECT_ROOT, "corre_test/results/clean_residuals_summary.csv"))
units <- units_summary$analysis_unit

# ---------- 4. 主循环：每个目标lncRNA x 每个它出现过的单元 ----------
all_results <- list()
combo_i <- 0
for (u in units) {
  unit_tag <- gsub("[^A-Za-z0-9]+", "_", u)
  gl <- readRDS(file.path(res_dir, paste0(unit_tag, "_gene_lists.rds")))
  resid_mat <- readRDS(file.path(res_dir, paste0(unit_tag, "_residuals.rds")))
  mrna_genes <- gl$mrna_genes
  lncrna_genes <- gl$lncrna_genes
  targets_here <- intersect(TARGET_LNCRNA, lncrna_genes)
  if (length(targets_here) == 0) {
    write_progress(sprintf("%s: 目标lncRNA都不在此单元，跳过", u))
    next
  }

  score_mat <- score_pathways(resid_mat, mrna_genes, pathway_list)
  X <- t(score_mat)  # donor x pathway

  for (g in targets_here) {
    combo_i <- combo_i + 1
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
      analysis_unit = u, lncRNA_gene = g, n_donors = length(y), n_pathways = nrow(score_mat),
      real_r2 = real$r2, perm_r2_mean = mean(perm_r2), perm_r2_sd = sd(perm_r2),
      empirical_p = emp_p, fixed_lambda = real$fixed_lambda
    )
  }
  write_progress(sprintf("完成单元: %s (%d个目标lncRNA测完，累计%d组合)", u, length(targets_here), combo_i))
}

result_tbl <- do.call(rbind, all_results)
result_tbl$FDR <- p.adjust(result_tbl$empirical_p, method = "BH")
result_tbl <- result_tbl[order(-result_tbl$real_r2), ]
write.csv(result_tbl, file.path(out_dir, "baseline_prediction_results.csv"), row.names = FALSE)

write_progress("全部完成")

summary_txt <- file.path(out_dir, "baseline_prediction_summary_readable.txt")
sink(summary_txt, split = TRUE)
cat("=== Baseline预测实验：整条mRNA通路打分(岭回归,嵌套CV) 预测具体lncRNA表达量 ===\n\n")
cat(sprintf("目标lncRNA: %d个(按最佳单pair强度选，非n_pathways_robust) | 组合总数: %d\n\n",
            length(TARGET_LNCRNA), nrow(result_tbl)))
cat(sprintf("real_r2 > 0 的组合数: %d (%.1f%%)\n", sum(result_tbl$real_r2 > 0),
            100 * mean(result_tbl$real_r2 > 0)))
cat(sprintf("经验p<0.05的组合数: %d (%.1f%%)\n", sum(result_tbl$empirical_p < 0.05),
            100 * mean(result_tbl$empirical_p < 0.05)))
cat(sprintf("FDR<0.05的组合数: %d (%.1f%%)\n\n", sum(result_tbl$FDR < 0.05),
            100 * mean(result_tbl$FDR < 0.05)))
cat("R²分布:\n")
print(summary(result_tbl$real_r2))
cat("\n=== R²最高的前30个组合 ===\n")
print(head(result_tbl, 30), row.names = FALSE)
cat("\n完成。\n")
sink()
