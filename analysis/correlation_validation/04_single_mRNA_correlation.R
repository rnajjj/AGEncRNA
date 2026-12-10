# Step 4: single-mRNA-level lncRNA-mRNA correlation test, performed on the clean residual matrices produced by script 03
# (batch+Sex removed, age not protected; validation script 02 of 09_aging_ncRNA confirmed that this version of the residuals has no dominant
# global confounding -- PC1 dropped from 51.8% to 15.0% and is no longer correlated with age/Sex/exp_names).
#
# Each analysis unit runs two things, using the same workflow and the same residual matrices for direct comparison:
# (a) Real analysis: lncRNA (final target set after detection-rate filtering) vs mRNA background pool
# (b) Negative control: randomly drawn "fake targets" of matched number from the mRNA background pool (disjoint from the background pool) vs the remaining mRNA background pool
#     -- earlier, script 32 of rerun/09_aging_ncRNA used a negative control of the same design and, on the old "age-protected" residuals,
#     measured a 94%-100% false positive rate; the goal this time is to verify whether, after removing the age-dominated confounding, this false positive rate drops to a
#     reasonable level
#
# Statistical methods (consistent with scripts 31-33 of rerun/09_aging_ncRNA; implementation verified correct and permutation count converged):
# Spearman correlation (rank transform + crossprod matrix multiplication) + permutation test (shuffle the donor correspondence of lncRNAs/fake targets,
# recompute the "strongest mRNA correlation coefficient for each target gene" to build the empirical null distribution), N_PERM raised from 200 to 1000 (it was earlier
# verified that the null-distribution quantiles had converged at 200 permutations; raising to 1000 mainly gives finer resolution of the empirical p-value of each gene,
# making the BH FDR ranking more reliable when there are many tied p-values), with BH correction within each cell type.

# Data root (original workspace with the rds files and results/) is set by the AGENCRNA_ROOT environment variable; see configs/paths.example.env
PROJECT_ROOT <- Sys.getenv("AGENCRNA_ROOT")
if (!nzchar(PROJECT_ROOT)) stop("Please set the AGENCRNA_ROOT environment variable first")

suppressPackageStartupMessages({
  library(dplyr)
})

set.seed(20260902)
N_PERM <- 1000
TOP_N_PARTNERS_SAVE <- 20
FDR_SAVE_PARTNERS <- 0.25
PROGRESS_EVERY <- 100  # after this many permutations, write one line to the progress file

res_dir <- file.path(PROJECT_ROOT, "corre_test/results/clean_residuals")
out_dir <- file.path(PROJECT_ROOT, "corre_test/results/single_mRNA_correlation")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(out_dir, "real"), showWarnings = FALSE)
dir.create(file.path(out_dir, "negctrl"), showWarnings = FALSE)

# Progress file: written directly with cat(..., file=, append=TRUE), bypassing R's stdout/console,
# so it is not affected by the encoding crash when the conda run wrapper prints subprocess output (scripts 31/32/33 all previously
# lost results by relying on console printing; see the 2026-08-19/09-01~02 entries in rerun/09_aging_ncRNA/change.log).
# You can read this file at any time with tail/cat to see which unit, which stage, and which permutation it has reached.
PROGRESS_FILE <- file.path(PROJECT_ROOT, "corre_test/logs/04_progress.txt")
write_progress <- function(msg) {
  cat(sprintf("[%s] %s\n", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), msg),
      file = PROGRESS_FILE, append = TRUE)
}
cat("", file = PROGRESS_FILE)  # clear/create the progress file
write_progress(sprintf("Script started, N_PERM=%d", N_PERM))

units_summary <- read.csv(file.path(PROJECT_ROOT, "corre_test/results/clean_residuals_summary.csv"))
units <- units_summary$analysis_unit
write_progress(sprintf("%d analysis units to process: %s", length(units), paste(units, collapse = " | ")))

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

  write_progress(sprintf("%s: starting permutation test (n_donors=%d, mRNA background=%d, target genes=%d, %d permutations in total)",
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
      write_progress(sprintf("%s: permutation %d/%d (%.1f%%), elapsed %.0fs, estimated remaining %.0fs",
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
  write_progress(sprintf("===== Starting unit %d/%d: %s =====", u_i, length(units), u))
  resid_mat <- readRDS(file.path(res_dir, paste0(unit_tag, "_residuals.rds")))
  gl <- readRDS(file.path(res_dir, paste0(unit_tag, "_gene_lists.rds")))
  mrna_genes <- gl$mrna_genes
  lncrna_genes <- gl$lncrna_genes
  t0 <- Sys.time()

  # (a) Real analysis
  res_real <- run_one(resid_mat, lncrna_genes, mrna_genes, N_PERM,
                       progress_label = sprintf("%s[real]", u))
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

  # (b) Negative control: randomly draw an equal number of mRNAs as fake targets, disjoint from the background pool
  fake_target <- sample(mrna_genes, length(lncrna_genes))
  bg_for_negctrl <- setdiff(mrna_genes, fake_target)
  res_neg <- run_one(resid_mat, fake_target, bg_for_negctrl, N_PERM,
                      progress_label = sprintf("%s[negative control]", u))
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
  write_progress(sprintf("===== Finished unit %d/%d: %s (%.1fmin) real FDR<0.05=%d/%d(%.1f%%), negative-control FDR<0.05=%d/%d(%.1f%%) =====",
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
write_progress(sprintf("All done, total elapsed %.1f minutes; results in master_summary_real_vs_negctrl.csv", total_elapsed))

# The summary table is also written as a human-readable text version with sink() (the conda run wrapper crashes and loses output when printing console output with Chinese characters,
# as recorded several times before; the CSV itself is unaffected, this is just an extra copy for easy viewing, not depending on the console)
summary_txt <- file.path(out_dir, "master_summary_real_vs_negctrl_readable.txt")
sink(summary_txt, split = TRUE)
cat(sprintf("=== All done, total elapsed %.1f minutes ===\n", total_elapsed))
cat("\n=== Real analysis vs negative control summary (by cell type) ===\n")
print(master_tbl, row.names = FALSE)
cat("\nDone.\n")
sink()
