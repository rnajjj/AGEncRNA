# Without looking at FDR-corrected results, look directly at the raw PValue distribution: number of genes with p<0.1 and p<0.05 per subtype.
# Also give the proportion expected under a pure null (no true signal) as a reference (p<0.1 about 10%, p<0.05 about 5%),
# to judge whether the observed counts clearly exceed random noise.

# Data root (original workspace with the rds files and results/) is set by the AGENCRNA_ROOT environment variable; see configs/paths.example.env
PROJECT_ROOT <- Sys.getenv("AGENCRNA_ROOT")
if (!nzchar(PROJECT_ROOT)) stop("Please set the AGENCRNA_ROOT environment variable first")

dir_path <- file.path(PROJECT_ROOT, "rerun/09_aging_ncRNA/results/DE_fixedeffect_batch")
files <- list.files(dir_path, pattern = "_Age_results\\.csv$", full.names = TRUE)

rows <- list()
for (f in files) {
  unit <- gsub("_Age_results\\.csv$", "", basename(f))
  df <- read.csv(f)
  n_total <- nrow(df)
  n_p01 <- sum(df$PValue < 0.1, na.rm = TRUE)
  n_p005 <- sum(df$PValue < 0.05, na.rm = TRUE)
  n_p001 <- sum(df$PValue < 0.01, na.rm = TRUE)
  rows[[f]] <- data.frame(
    analysis_unit = unit, n_genes_tested = n_total,
    n_p_lt_0.1 = n_p01, pct_p_lt_0.1 = round(100*n_p01/n_total, 2), expected_pct_if_null_0.1 = 10.0,
    n_p_lt_0.05 = n_p005, pct_p_lt_0.05 = round(100*n_p005/n_total, 2), expected_pct_if_null_0.05 = 5.0,
    n_p_lt_0.01 = n_p001, pct_p_lt_0.01 = round(100*n_p001/n_total, 2), expected_pct_if_null_0.01 = 1.0
  )
}

out <- do.call(rbind, rows)
out <- out[order(-out$n_genes_tested), ]
write.csv(out, file.path(PROJECT_ROOT, "rerun/09_aging_ncRNA/results/DE_fixedeffect_batch/raw_pvalue_counts_by_unit.csv"), row.names = FALSE)
print(out, row.names = FALSE)
