# Permutation test: directly test whether the 34.9%/36.6% "significant" gene fractions of the baseline model clearly exceed the random level under the null.
# Randomly shuffle age labels among qualifying donors (breaking the true batch-age association), rerun the same edgeR pipeline,
# repeat N times, tabulate the distribution of the number of genes with FDR<0.05 per permutation, and compare with the observed value.

# Data root (original workspace with the rds files and results/) is set by the AGENCRNA_ROOT environment variable; see configs/paths.example.env
PROJECT_ROOT <- Sys.getenv("AGENCRNA_ROOT")
if (!nzchar(PROJECT_ROOT)) stop("Please set the AGENCRNA_ROOT environment variable first")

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
  cat(sprintf("[%s] Real data: %d donors, %d genes, Age significant (FDR<0.05)=%d (%.1f%%)\n",
              unit, nrow(dm), nrow(y), n_sig_real, 100*n_sig_real/nrow(y)))

  n_sig_perm <- integer(n_perm)
  for (i in seq_len(n_perm)) {
    perm_age <- sample(dm$age)
    n_sig_perm[i] <- fit_one(perm_age)
    if (i %% 20 == 0) cat(sprintf("  ...permutation %d/%d done\n", i, n_perm))
  }

  empirical_p <- (sum(n_sig_perm >= n_sig_real) + 1) / (n_perm + 1)
  cat(sprintf("[%s] Permutation null distribution: mean=%.1f, median=%.0f, range=%d-%d, empirical p-value (proportion where observed value >= permuted value)=%.4f\n\n",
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
cat("=== Permutation test summary ===\n")
print(results, row.names = FALSE)
cat("\nDone.\n")
