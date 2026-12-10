# Stage 8 step 2 (model part): TMM normalization + edgeR quasi-likelihood on donor-level pseudobulk,
# full statistical model expression ~ Age + Sex, tested separately for each analysis unit (cell subtype).
# Covers reviewer requirements: (1) cells are no longer treated as independent replicates (solved in the aggregation step) (2) age is a continuous variable, not grouped
# (3) sex covariate explicitly included (absent from the old code) (4) BH-FDR multiple-testing correction (5) low-expression genes filtered first.

# Data root (original workspace with the rds files and results/) is set by the AGENCRNA_ROOT environment variable; see configs/paths.example.env
PROJECT_ROOT <- Sys.getenv("AGENCRNA_ROOT")
if (!nzchar(PROJECT_ROOT)) stop("Please set the AGENCRNA_ROOT environment variable first")

library(edgeR)
library(dplyr)

MIN_DONORS <- 10          # Minimum number of donors required for the Age+Sex regression (sex known and cell count sufficient)
MIN_CELLS_PER_DONOR <- 20 # If a donor contributes fewer cells than this to the subtype, that donor's pseudobulk is considered unreliable and removed

raw <- readRDS(file.path(PROJECT_ROOT, "rerun/09_aging_ncRNA/results/pseudobulk/pseudobulk_all.rds"))
pseudobulk_list <- raw$pseudobulk
donor_meta_list <- raw$donor_meta

out_dir <- file.path(PROJECT_ROOT, "rerun/09_aging_ncRNA/results/DE_age_sex")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# --- Global diagnostic: is the exp_names batch systematically confounded with age ---
# One-off check using the 67 Whole_PBMC donors (including gender=None): batch is categorical, so use one-way ANOVA to see
# how much age variance batch explains (R^2); a high R^2 means age is highly concentrated in some batches, so batch and age effects get entangled.
dm_all <- donor_meta_list[["Whole_PBMC"]]
aov_fit <- aov(age ~ factor(exp_names), data = dm_all)
r2_batch_age <- summary(aov_fit)[[1]][1, "Sum Sq"] / sum(summary(aov_fit)[[1]][, "Sum Sq"])
cat(sprintf("=== Batch (exp_names)-age confounding check ===\nAge variance explained by exp_names: R^2 = %.3f (21 batches, 67 donors)\n", r2_batch_age))
batch_note <- if (r2_batch_age > 0.5) {
  "R^2>0.5, batch and age are strongly associated; the formal model should include batch correction or use a surrogate-variable approach (SVA)"
} else {
  "R^2<=0.5, batch is not the main explanation of age; the main model this round does not include a batch covariate (21 batches cost too many degrees of freedom for the current sample size); this conclusion is recorded for later review"
}
cat(batch_note, "\n\n")
writeLines(c(sprintf("R^2 = %.4f", r2_batch_age), batch_note),
           file.path(out_dir, "batch_age_confounding_check.txt"))

# --- Main loop: run the Age+Sex model for each analysis unit ---
units <- names(pseudobulk_list)
summary_rows <- list()
skip_rows <- list()

for (u in units) {
  pb <- pseudobulk_list[[u]]
  dm <- donor_meta_list[[u]]

  keep <- dm$gender %in% c("F", "M") & dm$n_cells >= MIN_CELLS_PER_DONOR
  dm2 <- dm[keep, ]
  pb2 <- pb[, dm2$personid, drop = FALSE]

  if (nrow(dm2) < MIN_DONORS) {
    cat(sprintf("[Skipped] %s: donors meeting the criteria (sex known and cell count>=%d) number only %d (<%d), sample size too small for regression\n",
                u, MIN_CELLS_PER_DONOR, nrow(dm2), MIN_DONORS))
    skip_rows[[u]] <- data.frame(analysis_unit = u, n_eligible_donors = nrow(dm2),
                                  reason = "Insufficient sample size (<10 donors)")
    next
  }

  dm2$Sex <- factor(dm2$gender, levels = c("F", "M"))

  y <- DGEList(counts = pb2, samples = dm2)
  design <- model.matrix(~ age + Sex, data = dm2)
  keep_genes <- filterByExpr(y, design = design)
  y <- y[keep_genes, , keep.lib.sizes = FALSE]
  y <- calcNormFactors(y, method = "TMM")
  y <- estimateDisp(y, design)
  fit <- glmQLFit(y, design)

  age_col <- grep("^age$", colnames(design), value = TRUE)
  sex_col <- grep("^Sex", colnames(design), value = TRUE)

  qlf_age <- glmQLFTest(fit, coef = age_col)
  qlf_sex <- glmQLFTest(fit, coef = sex_col)

  tt_age <- topTags(qlf_age, n = Inf, adjust.method = "BH")$table
  tt_age$gene <- rownames(tt_age)
  tt_sex <- topTags(qlf_sex, n = Inf, adjust.method = "BH")$table
  tt_sex$gene <- rownames(tt_sex)

  unit_tag <- gsub("[^A-Za-z0-9]+", "_", u)
  write.csv(tt_age, file.path(out_dir, paste0(unit_tag, "_Age_results.csv")), row.names = FALSE)
  write.csv(tt_sex, file.path(out_dir, paste0(unit_tag, "_Sex_results.csv")), row.names = FALSE)

  logcpm <- cpm(y, log = TRUE)
  saveRDS(logcpm, file.path(out_dir, paste0(unit_tag, "_logCPM.rds")))

  n_sig_age <- sum(tt_age$FDR < 0.05)
  n_sig_sex <- sum(tt_sex$FDR < 0.05)

  cat(sprintf("[Done] %s: %d donors, %d genes passed the expression filter, Age significant (FDR<0.05)=%d, Sex significant (FDR<0.05)=%d\n",
              u, nrow(dm2), nrow(y), n_sig_age, n_sig_sex))

  summary_rows[[u]] <- data.frame(
    analysis_unit = u, n_donors = nrow(dm2), n_genes_tested = nrow(y),
    n_sig_age_fdr05 = n_sig_age, n_sig_sex_fdr05 = n_sig_sex
  )
}

summary_tbl <- do.call(rbind, summary_rows)
summary_tbl <- summary_tbl[order(-summary_tbl$n_donors), ]
write.csv(summary_tbl, file.path(out_dir, "DE_summary_by_unit.csv"), row.names = FALSE)

if (length(skip_rows) > 0) {
  skip_tbl <- do.call(rbind, skip_rows)
  write.csv(skip_tbl, file.path(out_dir, "DE_skipped_units.csv"), row.names = FALSE)
  cat("\n=== Skipped subtypes ===\n")
  print(skip_tbl, row.names = FALSE)
}

cat("\n=== Test summary per subtype ===\n")
print(summary_tbl, row.names = FALSE)

cat("\nSaved to:", out_dir, "\n")
cat("Done.\n")
