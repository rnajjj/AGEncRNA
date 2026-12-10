# Step 14: the results of the script 13 baseline prediction experiment (median R² 0.60, maximum 0.9997) are far too different from the earlier single-pathway
# correlations (median |r| 0.2-0.4, corresponding to R² of about 0.04-0.16); we need to check whether this is an artifact.
#
# Suspicion: the 50 Hallmark pathways are themselves highly intercorrelated, and ridge regression may be reconstructing a low-dimensional shared factor of "overall donor
# state" (the "donor-level shared latent factor" problem diagnosed at the very start of the project), rather than learning a specific
# mRNA->lncRNA relationship. If this is true, then picking a random batch of ordinary mRNA genes as "fake targets" (removed from
# the mRNA background pool used for pathway scoring, to guarantee they do not appear in X, aligned with how the lncRNA target genes are handled),
# and running the same ridge + nested CV + permutation-test workflow should also yield similarly absurdly high R².
#
# Procedure: 4 units spanning sample sizes (pDC n=18, cDC2 n=24, Naive CD4 T cell n=52,
# Whole_PBMC n=58); in each, randomly draw 30 mRNA genes as fake targets, remove them from that unit's mRNA background pool,
# then recompute the pathway scores (guaranteeing the fake target genes are not in X), use their expression residuals as y, and run exactly the same
# ridge regression workflow as script 13. If these ordinary mRNA genes also yield a median R² on the order of >0.3-0.5, then
# the script 13 results are judged to be a shared low-rank confound artifact, not real gene-specific predictive ability.

# Data root (original workspace with the rds files and results/) is set by the AGENCRNA_ROOT environment variable; see configs/paths.example.env
PROJECT_ROOT <- Sys.getenv("AGENCRNA_ROOT")
if (!nzchar(PROJECT_ROOT)) stop("Please set the AGENCRNA_ROOT environment variable first")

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
  mrna_genes_bg <- setdiff(mrna_genes_full, fake_targets)  # remove fake targets from the background pool, guaranteeing they do not appear in X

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
  write_progress(sprintf("Finished unit: %s (%d fake-target mRNAs tested)", u, length(fake_targets)))
}

result_tbl <- do.call(rbind, all_results)
result_tbl <- result_tbl[order(-result_tbl$real_r2), ]
write.csv(result_tbl, file.path(out_dir, "sanity_negctrl_random_mRNA_results.csv"), row.names = FALSE)
write_progress("All done")

summary_txt <- file.path(out_dir, "sanity_negctrl_summary_readable.txt")
sink(summary_txt, split = TRUE)
cat("=== Negative control: using random mRNA genes as fake targets, test whether the same ridge workflow also yields absurdly high R² ===\n\n")
cat("R² distribution (random mRNA fake targets):\n"); print(summary(result_tbl$real_r2))
cat(sprintf("\nProportion with real_r2 > 0.3: %.1f%%\n", 100*mean(result_tbl$real_r2 > 0.3)))
cat("\nTop 15:\n"); print(head(result_tbl, 15), row.names = FALSE)
cat("\nDone.\n")
sink()
