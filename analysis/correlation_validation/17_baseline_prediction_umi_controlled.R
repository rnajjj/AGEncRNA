# Step 17: the negative control of script 15 (random mRNAs) itself has a median R² of 0.048, and script 16 found the main cause to be total UMI count/
# number of detected genes, technical factors of sequencing depth/complexity (mean R² of PC1=0.16-0.19, with age/batch/sex
# essentially 0). This script regresses these two covariates out of both the input (50 pathway scores) and the output (target gene expression),
# then reruns the same ridge regression + nested CV + real targets vs negative control comparison as script 15, to test whether
# after control the core conclusion that "real targets significantly outperform the negative control" becomes cleaner, or whether the real targets themselves also
# drop markedly (if the latter, part of the "real signal" measured earlier was mixed with technical components, which must be reported honestly,
# and cannot be selectively ignored just because it does not match expectations).
#
# Control method: the linear regression residual method, consistent with scripts 09/12 -- for each pathway score (50, across donors),
# and the expression residuals of each target/negative-control gene, each separately run against (log_umi, n_genes_detected)
# by linear regression to take residuals, then run PCA on the residualized pathway score matrix (rather than PCA first and then controlling, so that
# the PCs themselves are the main axes "after controlling for technical factors" and are not again dominated by technical factors); the rest of the workflow (selecting
# target genes, negative-control construction, ridge regression, nested CV, permutation test, Wilcoxon comparison) is exactly the same as script 15.

# Data root (original workspace with the rds files and results/) is set by the AGENCRNA_ROOT environment variable; see configs/paths.example.env
PROJECT_ROOT <- Sys.getenv("AGENCRNA_ROOT")
if (!nzchar(PROJECT_ROOT)) stop("Please set the AGENCRNA_ROOT environment variable first")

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
write_progress("Script started")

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

  # Covariates: same construction as scripts 09/12/16
  pb_raw <- raw$pseudobulk[[u]][, dm2$personid, drop = FALSE]
  total_umi <- colSums(pb_raw); n_genes_detected_v <- colSums(pb_raw > 0)
  covar_df_full <- data.frame(log_umi = log2(total_umi), n_genes_detected = n_genes_detected_v,
                               row.names = dm2$personid)

  mrna_genes_bg <- setdiff(mrna_genes_full, negctrl_here)
  score_mat <- score_pathways(resid_mat, mrna_genes_bg, pathway_list)
  donors <- colnames(score_mat)
  covar_df <- covar_df_full[donors, , drop = FALSE]

  # First regress each pathway score on (log_umi, n_genes_detected), then run PCA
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
  write_progress(sprintf("Finished unit %d/%d: %s (real targets %d, negative controls %d, K=%d principal components, UMI+detected genes controlled)",
                          u_i, length(units), u, length(targets_here), length(negctrl_here), ncol(X_pc)))
}

result_tbl <- do.call(rbind, all_results)
result_tbl$FDR <- p.adjust(result_tbl$empirical_p, method = "BH")
write.csv(result_tbl, file.path(out_dir, "baseline_prediction_umi_controlled_results.csv"), row.names = FALSE)

real_r2 <- result_tbl$real_r2[result_tbl$group == "real_lncRNA_target"]
neg_r2 <- result_tbl$real_r2[result_tbl$group == "negctrl_random_mRNA"]
wilcox_p <- tryCatch(wilcox.test(real_r2, neg_r2)$p.value, error = function(e) NA)

# Comparison with the results of script 15 (UMI/complexity not controlled)
prev <- read.csv(file.path(out_dir, "baseline_prediction_fixed_results.csv"))
prev_real <- prev$real_r2[prev$group == "real_lncRNA_target"]
prev_neg <- prev$real_r2[prev$group == "negctrl_random_mRNA"]

write_progress("All done")

summary_txt <- file.path(out_dir, "baseline_prediction_umi_controlled_summary.txt")
sink(summary_txt, split = TRUE)
cat("=== Baseline prediction experiment (after controlling total UMI count + detected genes) vs before control (script 15) ===\n\n")
cat(sprintf("Real targets: %d combinations | negative control: %d combinations\n\n", length(real_r2), length(neg_r2)))
cat("--- After controlling UMI/complexity ---\n")
cat("Real-target real_r2:\n"); print(summary(real_r2))
cat("Negative-control real_r2:\n"); print(summary(neg_r2))
cat(sprintf("Wilcoxon (real vs negative control): p=%.4e\n", wilcox_p))
cat(sprintf("Real-target R²>0.3 fraction: %.1f%%  negative-control R²>0.3 fraction: %.1f%%\n", 100*mean(real_r2>0.3), 100*mean(neg_r2>0.3)))
cat(sprintf("Real-target FDR<0.05 fraction: %.1f%%  negative-control FDR<0.05 fraction: %.1f%%\n\n",
            100*mean(result_tbl$FDR[result_tbl$group=="real_lncRNA_target"]<0.05),
            100*mean(result_tbl$FDR[result_tbl$group=="negctrl_random_mRNA"]<0.05)))

cat("--- Comparison with before control (script 15) ---\n")
cat(sprintf("Real-target median R²:       before control=%.3f -> after control=%.3f (change %+.3f)\n",
            median(prev_real), median(real_r2), median(real_r2)-median(prev_real)))
cat(sprintf("Negative-control median R²:  before control=%.3f -> after control=%.3f (change %+.3f)\n",
            median(prev_neg), median(neg_r2), median(neg_r2)-median(prev_neg)))
cat(sprintf("Median gap real minus negative control: before control=%.3f -> after control=%.3f\n",
            median(prev_real)-median(prev_neg), median(real_r2)-median(neg_r2)))
cat("\nDone.\n")
sink()
