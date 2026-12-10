# Stage 8 ncRNA-specific analysis step 2: from the raw p-values of the batch fixed-effect model (script 19),
# take only the ncRNA subset (5045 genes identified by script 25) and redo BH-FDR correction separately.
# The p-values themselves are not recomputed (reusing the whole-genome fit; rationale in the discussion: empirical Bayes dispersion estimates
# are more stable using whole-genome data); only the FDR step is recomputed within the subset.

# Data root (original workspace with the rds files and results/) is set by the AGENCRNA_ROOT environment variable; see configs/paths.example.env
PROJECT_ROOT <- Sys.getenv("AGENCRNA_ROOT")
if (!nzchar(PROJECT_ROOT)) stop("Please set the AGENCRNA_ROOT environment variable first")

ncrna_list <- read.csv(file.path(PROJECT_ROOT, "rerun/09_aging_ncRNA/results/ncRNA_annotation/ncRNA_gene_list.csv"))
ncrna_genes <- unique(ncrna_list$query_gene)
cat("Number of ncRNA genes in the list:", length(ncrna_genes), "\n\n")

dir_path <- file.path(PROJECT_ROOT, "rerun/09_aging_ncRNA/results/DE_fixedeffect_batch")
files <- list.files(dir_path, pattern = "_Age_results\\.csv$", full.names = TRUE)

out_dir <- file.path(PROJECT_ROOT, "rerun/09_aging_ncRNA/results/ncRNA_subset_DE")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

summary_rows <- list()
for (f in files) {
  unit <- gsub("_Age_results\\.csv$", "", basename(f))
  df <- read.csv(f)
  sub <- df[df$gene %in% ncrna_genes, ]
  if (nrow(sub) == 0) next

  sub$FDR_ncRNA_subset <- p.adjust(sub$PValue, method = "BH")
  sub <- sub[order(sub$PValue), c("gene","logFC","logCPM","F","PValue","FDR_ncRNA_subset")]

  write.csv(sub, file.path(out_dir, paste0(unit, "_ncRNA_subset_results.csv")), row.names = FALSE)

  n_genes <- nrow(sub)
  n_p005 <- sum(sub$PValue < 0.05)
  n_p01 <- sum(sub$PValue < 0.1)
  n_fdr005 <- sum(sub$FDR_ncRNA_subset < 0.05)
  n_fdr01 <- sum(sub$FDR_ncRNA_subset < 0.1)
  n_fdr025 <- sum(sub$FDR_ncRNA_subset < 0.25)

  cat(sprintf("[%s] ncRNA subset genes=%d, p<0.05 observed=%d (expected %.0f), p<0.1 observed=%d (expected %.0f), FDR<0.05=%d, FDR<0.1=%d, FDR<0.25=%d\n",
              unit, n_genes, n_p005, n_genes*0.05, n_p01, n_genes*0.1, n_fdr005, n_fdr01, n_fdr025))

  summary_rows[[unit]] <- data.frame(
    analysis_unit = unit, n_ncRNA_genes = n_genes,
    n_p_lt_0.05 = n_p005, expected_p_lt_0.05 = round(n_genes*0.05,1),
    n_p_lt_0.1 = n_p01, expected_p_lt_0.1 = round(n_genes*0.1,1),
    n_FDR_lt_0.05 = n_fdr005, n_FDR_lt_0.1 = n_fdr01, n_FDR_lt_0.25 = n_fdr025
  )
}

summary_tbl <- do.call(rbind, summary_rows)
write.csv(summary_tbl, file.path(out_dir, "ncRNA_subset_FDR_summary.csv"), row.names = FALSE)
cat("\n=== ncRNA subset FDR correction summary ===\n")
print(summary_tbl, row.names = FALSE)
cat("\nDone.\n")
