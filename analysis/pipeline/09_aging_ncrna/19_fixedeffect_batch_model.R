# Stage 8 step 2 (revised per expert opinion): main model with batch fixed effects, replacing the earlier Option A (dream random effects)
# and Option B (batch-subset dropping).
# Model: expression ~ age_centered + Sex + exp_names (batch fixed effect), using all qualifying donors.
# Mathematically equivalent to regressing on "within-batch centered age" (expert 1's age_within idea):
# the batch fixed effects absorb each batch's intercept difference, so the age coefficient is determined only by within-batch age variation,
# donors in batches with zero within-batch age variance contribute no age-slope information but are not artificially removed (unlike Option B).
# The core edgeR algorithms (TMM/tagwise dispersion/glmQLFit) are all deterministic with no random optimization,
# so no double-run determinism test like the one for dream() is needed.

# Data root (original workspace with the rds files and results/) is set by the AGENCRNA_ROOT environment variable; see configs/paths.example.env
PROJECT_ROOT <- Sys.getenv("AGENCRNA_ROOT")
if (!nzchar(PROJECT_ROOT)) stop("Please set the AGENCRNA_ROOT environment variable first")

library(edgeR)
library(dplyr)

MIN_DONORS <- 10
MIN_CELLS_PER_DONOR <- 20
MIN_RESIDUAL_DF <- 5  # If residual degrees of freedom fall below this value, the model is unreliable; skip

raw <- readRDS(file.path(PROJECT_ROOT, "rerun/09_aging_ncRNA/results/pseudobulk/pseudobulk_all.rds"))
pseudobulk_list <- raw$pseudobulk
donor_meta_list <- raw$donor_meta

out_dir <- file.path(PROJECT_ROOT, "rerun/09_aging_ncRNA/results/DE_fixedeffect_batch")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

units <- names(pseudobulk_list)
summary_rows <- list()
skip_rows <- list()

for (u in units) {
  pb <- pseudobulk_list[[u]]
  dm <- donor_meta_list[[u]]
  keep <- dm$gender %in% c("F", "M") & dm$n_cells >= MIN_CELLS_PER_DONOR
  dm2 <- dm[keep, ]
  n_batches <- length(unique(dm2$exp_names))
  residual_df <- nrow(dm2) - (n_batches - 1) - 1 - 1 - 1  # Subtract batch dummies, Sex, Age, intercept

  if (nrow(dm2) < MIN_DONORS || residual_df < MIN_RESIDUAL_DF) {
    cat(sprintf("[Skipped] %s: %d qualifying donors, %d batches involved, residual df=%d (need >=%d)\n",
                u, nrow(dm2), n_batches, residual_df, MIN_RESIDUAL_DF))
    skip_rows[[u]] <- data.frame(analysis_unit = u, n_donors = nrow(dm2), n_batches = n_batches,
                                  residual_df = residual_df, reason = "Insufficient sample size or residual degrees of freedom")
    next
  }

  dm2$Sex <- factor(dm2$gender, levels = c("F", "M"))
  dm2$age_c <- dm2$age - mean(dm2$age)
  dm2$exp_names <- factor(dm2$exp_names)
  pb2 <- pb[, dm2$personid, drop = FALSE]

  y <- DGEList(counts = pb2, samples = dm2)
  design <- model.matrix(~ age_c + Sex + exp_names, data = dm2)
  keep_genes <- filterByExpr(y, design = design)
  y <- y[keep_genes, , keep.lib.sizes = FALSE]
  y <- calcNormFactors(y, method = "TMM")
  y <- estimateDisp(y, design)
  fit <- glmQLFit(y, design)

  age_col <- grep("^age_c$", colnames(design), value = TRUE)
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

  n_sig_age <- sum(tt_age$FDR < 0.05)
  n_sig_sex <- sum(tt_sex$FDR < 0.05)

  cat(sprintf("[Done] %s: %d donors (%d batches, residual df=%d), %d genes, Age significant (FDR<0.05)=%d(%.2f%%), Sex significant=%d\n",
              u, nrow(dm2), n_batches, residual_df, nrow(y), n_sig_age, 100*n_sig_age/nrow(y), n_sig_sex))

  summary_rows[[u]] <- data.frame(analysis_unit = u, n_donors = nrow(dm2), n_batches = n_batches,
                                   residual_df = residual_df, n_genes_tested = nrow(y),
                                   n_sig_age_fdr05 = n_sig_age, pct_sig_age = round(100*n_sig_age/nrow(y), 2),
                                   n_sig_sex_fdr05 = n_sig_sex)
}

summary_tbl <- do.call(rbind, summary_rows)
if (!is.null(summary_tbl)) {
  summary_tbl <- summary_tbl[order(-summary_tbl$n_donors), ]
  write.csv(summary_tbl, file.path(out_dir, "fixedeffect_summary_by_unit.csv"), row.names = FALSE)
}
if (length(skip_rows) > 0) {
  skip_tbl <- do.call(rbind, skip_rows)
  write.csv(skip_tbl, file.path(out_dir, "fixedeffect_skipped_units.csv"), row.names = FALSE)
}

cat("\n=== Batch fixed-effect main model summary ===\n")
print(summary_tbl, row.names = FALSE)
cat("\nDone.\n")
