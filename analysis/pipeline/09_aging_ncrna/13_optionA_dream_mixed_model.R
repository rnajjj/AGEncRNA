# Option A: variancePartition::dream() mixed-effects model with exp_names as a random intercept,
# estimate the age effect using only within-batch age variation while keeping all qualifying donors (zero-variance batches contribute to random-intercept estimation,
# provide no information for the age slope but are not forcibly excluded). Age is centered to help model convergence.

# Data root (original workspace with the rds files and results/) is set by the AGENCRNA_ROOT environment variable; see configs/paths.example.env
PROJECT_ROOT <- Sys.getenv("AGENCRNA_ROOT")
if (!nzchar(PROJECT_ROOT)) stop("Please set the AGENCRNA_ROOT environment variable first")

suppressPackageStartupMessages({
  library(edgeR)
  library(variancePartition)
  library(BiocParallel)
})

MIN_DONORS <- 10
MIN_CELLS_PER_DONOR <- 20

raw <- readRDS(file.path(PROJECT_ROOT, "rerun/09_aging_ncRNA/results/pseudobulk/pseudobulk_all.rds"))
pseudobulk_list <- raw$pseudobulk
donor_meta_list <- raw$donor_meta

out_dir <- file.path(PROJECT_ROOT, "rerun/09_aging_ncRNA/results/DE_optionA_dream")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

param <- SerialParam()

units <- names(pseudobulk_list)
summary_rows <- list()
skip_rows <- list()

for (u in units) {
  pb <- pseudobulk_list[[u]]
  dm <- donor_meta_list[[u]]
  keep <- dm$gender %in% c("F", "M") & dm$n_cells >= MIN_CELLS_PER_DONOR
  dm2 <- dm[keep, ]
  n_batches <- length(unique(dm2$exp_names))

  if (nrow(dm2) < MIN_DONORS || n_batches < 3) {
    cat(sprintf("[Skipped] %s: %d qualifying donors, %d batches involved (need >=%d donors and >=3 batches to estimate the random effect)\n",
                u, nrow(dm2), n_batches, MIN_DONORS))
    skip_rows[[u]] <- data.frame(analysis_unit = u, n_eligible_donors = nrow(dm2), n_batches = n_batches,
                                  reason = "Insufficient sample size or number of batches")
    next
  }

  dm2$Sex <- factor(dm2$gender, levels = c("F", "M"))
  dm2$age_c <- dm2$age - mean(dm2$age)
  dm2$exp_names <- factor(dm2$exp_names)
  rownames(dm2) <- dm2$personid
  pb2 <- pb[, dm2$personid, drop = FALSE]

  y <- DGEList(counts = pb2)
  design0 <- model.matrix(~ age_c + Sex, data = dm2)
  keep_genes <- filterByExpr(y, design = design0)
  y <- y[keep_genes, , keep.lib.sizes = FALSE]
  y <- calcNormFactors(y, method = "TMM")

  form <- ~ age_c + Sex + (1 | exp_names)

  fit_res <- tryCatch({
    v <- voomWithDreamWeights(y, form, dm2, BPPARAM = param, quiet = TRUE)
    fitmm <- dream(v, form, dm2, BPPARAM = param, quiet = TRUE)
    fitmm <- eBayes(fitmm)
    list(v = v, fit = fitmm)
  }, error = function(e) {
    cat(sprintf("[Error] %s: %s\n", u, conditionMessage(e)))
    NULL
  })

  if (is.null(fit_res)) {
    skip_rows[[u]] <- data.frame(analysis_unit = u, n_eligible_donors = nrow(dm2), n_batches = n_batches,
                                  reason = "dream() fitting error")
    next
  }

  tt_age <- topTable(fit_res$fit, coef = "age_c", number = Inf, sort.by = "P")
  tt_age$gene <- rownames(tt_age)
  tt_sex <- topTable(fit_res$fit, coef = "SexM", number = Inf, sort.by = "P")
  tt_sex$gene <- rownames(tt_sex)

  unit_tag <- gsub("[^A-Za-z0-9]+", "_", u)
  write.csv(tt_age, file.path(out_dir, paste0(unit_tag, "_Age_results.csv")), row.names = FALSE)
  write.csv(tt_sex, file.path(out_dir, paste0(unit_tag, "_Sex_results.csv")), row.names = FALSE)

  vp <- tryCatch(extractVarPart(fit_res$fit), error = function(e) NULL)
  if (!is.null(vp)) {
    write.csv(data.frame(gene = rownames(vp), vp), file.path(out_dir, paste0(unit_tag, "_varPart.csv")), row.names = FALSE)
  }

  n_sig_age <- sum(tt_age$adj.P.Val < 0.05, na.rm = TRUE)
  n_sig_sex <- sum(tt_sex$adj.P.Val < 0.05, na.rm = TRUE)
  mean_batch_var <- if (!is.null(vp) && "exp_names" %in% colnames(vp)) round(mean(vp$exp_names), 3) else NA

  cat(sprintf("[Done] %s: %d donors (%d batches), %d genes, Age significant (FDR<0.05)=%d, Sex significant=%d, mean variance explained by batch=%s\n",
              u, nrow(dm2), n_batches, nrow(y), n_sig_age, n_sig_sex, mean_batch_var))

  summary_rows[[u]] <- data.frame(analysis_unit = u, n_donors = nrow(dm2), n_batches = n_batches,
                                   n_genes_tested = nrow(y), n_sig_age_fdr05 = n_sig_age,
                                   n_sig_sex_fdr05 = n_sig_sex, mean_batch_variance_explained = mean_batch_var)
}

summary_tbl <- do.call(rbind, summary_rows)
if (!is.null(summary_tbl)) {
  summary_tbl <- summary_tbl[order(-summary_tbl$n_donors), ]
  write.csv(summary_tbl, file.path(out_dir, "dream_summary_by_unit.csv"), row.names = FALSE)
}
if (length(skip_rows) > 0) {
  skip_tbl <- do.call(rbind, skip_rows)
  write.csv(skip_tbl, file.path(out_dir, "dream_skipped_units.csv"), row.names = FALSE)
}

cat("\n=== dream() mixed-model summary ===\n")
print(summary_tbl, row.names = FALSE)
cat("\nDone.\n")
