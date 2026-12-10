# Step 0 (blocking diagnostic; run this first, then decide whether the later model A/B comparison is still meaningful):
# Test the degree of collinearity between batch (exp_names) and age. Background: scripts 31-34 in rerun/09_aging_ncRNA already found
# batch-age R²=0.956, and that after "protecting age from being absorbed by batch", age became the dominant factor in the residual matrix (PC1 explains
# 51.8% of variance). An external expert review raised a sharper issue: since batch explains 95.6% of the variance of age, then
# the moment removeBatchEffect removes batch, most of the variation in age goes with it -- whether the "model A (age removed)
# vs model B (age retained)" comparison holds depends on how much age variation is actually left within batches.
# For each cell-type analysis unit (the eligible donor subsets differ, so each is computed separately), this script gives three diagnostic numbers:
# 1. How much effective age variation remains after batch removal: var(age) vs var(residuals(lm(age~exp_names)))
# 2. Distribution of the age span within each batch (min/max/range/sd/n), focusing on the share of zero-span and single-donor batches
# 3. The VIF of age in the ~age_c+exp_names design matrix (=1/(1-R²), the same number as the R² in point 1,
#    but VIF is the more standard collinearity metric; rule-of-thumb threshold: VIF>10 means severe collinearity), plus the design matrix condition number
#    (kappa(); rule-of-thumb threshold: >30 means ill-conditioned)

# Data root (original workspace with the rds files and results/) is set by the AGENCRNA_ROOT environment variable; see configs/paths.example.env
PROJECT_ROOT <- Sys.getenv("AGENCRNA_ROOT")
if (!nzchar(PROJECT_ROOT)) stop("Please set the AGENCRNA_ROOT environment variable first")

suppressPackageStartupMessages({
  library(dplyr)
})

MIN_CELLS_PER_DONOR <- 20
MIN_DONORS_PER_UNIT <- 15

raw <- readRDS(file.path(PROJECT_ROOT, "rerun/09_aging_ncRNA/results/pseudobulk/pseudobulk_all.rds"))
donor_meta_list <- raw$donor_meta

EXCLUDE_UNITS <- c("Low_confidence_pending_review",
                    "Low_confidence_NK_leaning_pending_review",
                    "Mixed_CD4CD8_cytotoxic_pending_review")
units <- setdiff(names(donor_meta_list), EXCLUDE_UNITS)

out_dir <- file.path(PROJECT_ROOT, "corre_test/results")
batch_detail_dir <- file.path(out_dir, "batch_diagnostic")
dir.create(batch_detail_dir, recursive = TRUE, showWarnings = FALSE)

summary_rows <- list()
batch_detail_rows <- list()

for (u in units) {
  dm <- donor_meta_list[[u]]
  keep <- dm$gender %in% c("F", "M") & dm$n_cells >= MIN_CELLS_PER_DONOR
  dm2 <- dm[keep, ]
  if (nrow(dm2) < MIN_DONORS_PER_UNIT) {
    cat(sprintf("[skipped] %s: only %d eligible donors (< threshold %d)\n", u, nrow(dm2), MIN_DONORS_PER_UNIT))
    next
  }
  dm2$exp_names <- factor(dm2$exp_names)
  dm2$age_c <- dm2$age - mean(dm2$age)

  # 1. Remaining effective age variation after batch removal
  var_age_total <- var(dm2$age)
  fit_age_batch <- lm(age ~ exp_names, data = dm2)
  r2_age_batch <- summary(fit_age_batch)$r.squared
  var_age_resid <- var(residuals(fit_age_batch))
  pct_age_remaining <- 100 * var_age_resid / var_age_total

  # 2. Age span within batches
  batch_age_stats <- dm2 %>%
    group_by(exp_names) %>%
    summarise(n = n(), age_min = min(age), age_max = max(age),
              age_range = age_max - age_min, age_sd = sd(age), .groups = "drop")
  batch_age_stats$analysis_unit <- u
  batch_detail_rows[[u]] <- batch_age_stats

  n_batches <- nrow(batch_age_stats)
  n_batches_zero_range <- sum(batch_age_stats$age_range == 0, na.rm = TRUE)
  n_batches_singleton <- sum(batch_age_stats$n == 1)

  # 3. VIF (VIF of a single continuous covariate against the rest of the design matrix = 1/(1-R²), where R² is the r2_age_batch computed above)
  #    + design matrix condition number
  vif_val <- 1 / (1 - r2_age_batch)
  X <- model.matrix(~ age_c + exp_names, data = dm2)
  cond_num <- kappa(X)

  summary_rows[[u]] <- data.frame(
    analysis_unit = u, n_donors = nrow(dm2), n_batches = n_batches,
    n_batches_zero_age_range = n_batches_zero_range,
    n_batches_singleton = n_batches_singleton,
    pct_batches_zero_or_singleton = round(100 * (n_batches_zero_range + n_batches_singleton) / n_batches, 1),
    r2_age_on_batch = round(r2_age_batch, 4),
    pct_age_variance_remaining_after_batch = round(pct_age_remaining, 2),
    age_VIF = round(vif_val, 2),
    design_matrix_condition_number = round(cond_num, 1)
  )
  cat(sprintf("[done] %s: n_donors=%d, n_batches=%d (zero-span %d + single-donor %d, %.1f%%), R² of age explained by batch=%.4f, remaining age variance after batch removal=%.2f%%, VIF of age=%.2f, design matrix condition number=%.1f\n",
              u, nrow(dm2), n_batches, n_batches_zero_range, n_batches_singleton,
              100 * (n_batches_zero_range + n_batches_singleton) / n_batches,
              r2_age_batch, pct_age_remaining, vif_val, cond_num))
}

summary_tbl <- do.call(rbind, summary_rows)
summary_tbl <- summary_tbl[order(-summary_tbl$age_VIF), ]
write.csv(summary_tbl, file.path(out_dir, "step0_collinearity_summary.csv"), row.names = FALSE)

batch_detail_tbl <- do.call(rbind, batch_detail_rows)
write.csv(batch_detail_tbl, file.path(batch_detail_dir, "batch_age_ranges_by_unit.csv"), row.names = FALSE)

cat("\n=== Step 0 collinearity diagnostic summary (sorted by age VIF, descending) ===\n")
print(summary_tbl, row.names = FALSE)

cat("\n=== Interpretation guide ===\n")
cat("VIF>10 is usually considered severe collinearity; condition number >30 is usually considered an ill-conditioned design matrix.\n")
cat("If most units have a very high age VIF and a very low share of remaining age variance after batch removal, this means the 'model A (strictly remove age) vs\n")
cat("model B (retain age)' comparison has limited discriminating power on this data; the 'age-removed signal' estimated by model A rests mainly on the\n")
cat("little age variation left within batches, so standard errors will be large and results unstable. This limitation must be stated explicitly when reporting conclusions,\n")
cat("rather than treating model A as a gold standard that cleanly removes the age effect.\n")
cat("\nDone.\n")
