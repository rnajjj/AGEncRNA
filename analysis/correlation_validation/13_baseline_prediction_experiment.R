# Step 13 (step 4 / baseline prediction experiment): use the whole mRNA pathway scores to predict the expression of a specific lncRNA, measuring true
# prediction accuracy (held-out R²) rather than whether the correlation coefficient is significant. Answers "is this signal strong enough to be used for prediction".
#
# Method of selecting target genes (a pitfall explicitly flagged by the user, directly corresponding to the structural bias just demonstrated by script 12):
# Do not use n_pathways_robust (how many pathways are robust; this count metric is structurally
# contaminated by n_units_tested, and selecting by it would bring back "broad-spectrum artifact" genes). Instead: from crosscell_replication_
# robust_candidates.csv (which already requires replication in >=2 cell types with consistent direction), for each lncRNA take its
# strongest single (lncRNA,pathway) pair (sorted by n_celltypes_significant descending, then mean_abs_r descending),
# rank lncRNAs by this "best single-pair strength" and select the top 50 -- this tests "does this lncRNA have at least one
# strong, stable pathway relationship", not "how many pathways it touches broadly".
#
# Input: scores of the 50 Hallmark pathways (reusing score_pathways of script 07, at the donor level)
# Output: expression residuals of the target lncRNA (specific gene, not a pathway-level score)
# Method: ridge regression (base R closed-form matrix solution; glmnet is not installed, written by hand to avoid installing a package temporarily).
#   Real evaluation: 5-fold outer CV, with another 5-fold CV inside each fold to choose lambda (nested CV, avoiding the optimistic bias of "choosing
#   parameters and evaluating on the same data"), giving held-out predictions, then R²=1-SSres/SStot.
#   Permutation null distribution: shuffle the donor order of y 100 times, fixing lambda to the median of the lambdas chosen by nested CV on the real data
#   (nested tuning is not redone for every permutation because the computation cost is too high; this is an explicitly recorded simplification), and use the same 5-fold CV
#   to compute R²; empirical p-value=(1+number of times permuted R²>=real R²)/(1+100).
# Coverage: each selected lncRNA is tested in all units in which it appeared (not only the few units with the strongest
# replication), presenting the complete picture honestly, including non-replicating scenarios.

# Data root (original workspace with the rds files and results/) is set by the AGENCRNA_ROOT environment variable; see configs/paths.example.env
PROJECT_ROOT <- Sys.getenv("AGENCRNA_ROOT")
if (!nzchar(PROJECT_ROOT)) stop("Please set the AGENCRNA_ROOT environment variable first")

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
write_progress("Script started")

# ---------- 1. Select target genes (explicitly not using n_pathways_robust) ----------
pathway_dir <- file.path(PROJECT_ROOT, "corre_test/results/pathway_correlation")
robust <- read.csv(file.path(pathway_dir, "crosscell_replication_robust_candidates.csv"))

# Best single pair per lncRNA: first sort by the double key (n_celltypes_significant, mean_abs_r),
# then take the first row per gene (distinct keeps the first occurrence), avoiding the problem of slice_max sorting by only a single key
best_pair <- robust %>%
  arrange(desc(n_celltypes_significant), desc(mean_abs_r)) %>%
  distinct(lncRNA_gene, .keep_all = TRUE)

target_genes_tbl <- best_pair %>%
  arrange(desc(n_celltypes_significant), desc(mean_abs_r)) %>%
  head(N_TARGET_LNCRNA)
write.csv(target_genes_tbl, file.path(pathway_dir, "baseline_target_gene_selection.csv"), row.names = FALSE)
TARGET_LNCRNA <- target_genes_tbl$lncRNA_gene
write_progress(sprintf("Selected %d target lncRNAs (ranked by best single-pair strength, not n_pathways_robust). Strongest: %s(best pair=%s, %d cell types, |r|=%.3f)",
                        length(TARGET_LNCRNA), TARGET_LNCRNA[1], target_genes_tbl$pathway[1],
                        target_genes_tbl$n_celltypes_significant[1], target_genes_tbl$mean_abs_r[1]))

# ---------- 2. Ridge regression helper functions ----------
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

# ---------- 3. Pathway sets + data paths ----------
hallmark <- msigdbr(species = "Homo sapiens", collection = "H")
pathway_list <- split(hallmark$gene_symbol, hallmark$gs_name)

res_dir <- file.path(PROJECT_ROOT, "corre_test/results/clean_residuals")
out_dir <- file.path(PROJECT_ROOT, "corre_test/results/baseline_prediction")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
units_summary <- read.csv(file.path(PROJECT_ROOT, "corre_test/results/clean_residuals_summary.csv"))
units <- units_summary$analysis_unit

# ---------- 4. Main loop: each target lncRNA x each unit in which it appears ----------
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
    write_progress(sprintf("%s: none of the target lncRNAs is in this unit, skipping", u))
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
  write_progress(sprintf("Finished unit: %s (%d target lncRNAs tested, cumulative %d combinations)", u, length(targets_here), combo_i))
}

result_tbl <- do.call(rbind, all_results)
result_tbl$FDR <- p.adjust(result_tbl$empirical_p, method = "BH")
result_tbl <- result_tbl[order(-result_tbl$real_r2), ]
write.csv(result_tbl, file.path(out_dir, "baseline_prediction_results.csv"), row.names = FALSE)

write_progress("All done")

summary_txt <- file.path(out_dir, "baseline_prediction_summary_readable.txt")
sink(summary_txt, split = TRUE)
cat("=== Baseline prediction experiment: whole mRNA pathway scores (ridge regression, nested CV) predicting specific lncRNA expression ===\n\n")
cat(sprintf("Target lncRNAs: %d (selected by best single-pair strength, not n_pathways_robust) | total combinations: %d\n\n",
            length(TARGET_LNCRNA), nrow(result_tbl)))
cat(sprintf("Combinations with real_r2 > 0: %d (%.1f%%)\n", sum(result_tbl$real_r2 > 0),
            100 * mean(result_tbl$real_r2 > 0)))
cat(sprintf("Combinations with empirical p<0.05: %d (%.1f%%)\n", sum(result_tbl$empirical_p < 0.05),
            100 * mean(result_tbl$empirical_p < 0.05)))
cat(sprintf("Combinations with FDR<0.05: %d (%.1f%%)\n\n", sum(result_tbl$FDR < 0.05),
            100 * mean(result_tbl$FDR < 0.05)))
cat("R² distribution:\n")
print(summary(result_tbl$real_r2))
cat("\n=== Top 30 combinations by R² ===\n")
print(head(result_tbl, 30), row.names = FALSE)
cat("\nDone.\n")
sink()
