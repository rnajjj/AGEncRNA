# Step 12: test the alternative explanation of "abundance/statistical power" -- whether broad significance (high n_pathways_robust) is
# simply because the lncRNA itself is highly expressed, highly detected, and measured precisely, rather than any specific biological mechanism
# (the snoRNA host hypothesis has already been refuted by Tasks 1/2/4; this is the last candidate explanation to rule out before wrapping up).
#
# Method: for all lncRNAs that were tested (not just the 1592 with robust records; those with no robust pathway at all
# also count as n_pathways_robust=0 and are included), compute:
#   (a) mean logCPM expression (averaged across all units and all donors in which the gene appeared)
#   (b) mean detection rate (averaged across all units in which the gene appeared; detection rate defined as in script 03:
#       the proportion of donors with raw count>0)
#   (c) number of units it appears in (n_units_tested) -- itself an important structural covariate,
#       because n_pathways_robust requires the same pathway to be significant in >=2 different cell types; an lncRNA that
#       appears in only 1 unit cannot have a robust record no matter how strong the real signal, so it must be reported together
# Compute the Spearman correlation with n_pathways_robust (overall, and partial correlation after controlling for n_units_tested).

# Data root (original workspace with the rds files and results/) is set by the AGENCRNA_ROOT environment variable; see configs/paths.example.env
PROJECT_ROOT <- Sys.getenv("AGENCRNA_ROOT")
if (!nzchar(PROJECT_ROOT)) stop("Please set the AGENCRNA_ROOT environment variable first")

suppressPackageStartupMessages({
  library(edgeR)
  library(dplyr)
})

PROGRESS_FILE <- file.path(PROJECT_ROOT, "corre_test/logs/12_progress.txt")
write_progress <- function(msg) {
  cat(sprintf("[%s] %s\n", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), msg),
      file = PROGRESS_FILE, append = TRUE)
}
cat("", file = PROGRESS_FILE)
write_progress("Script started")

res_dir <- file.path(PROJECT_ROOT, "corre_test/results/clean_residuals")
out_dir <- file.path(PROJECT_ROOT, "corre_test/results/pathway_correlation")
units_summary <- read.csv(file.path(PROJECT_ROOT, "corre_test/results/clean_residuals_summary.csv"))
units <- units_summary$analysis_unit

raw <- readRDS(file.path(PROJECT_ROOT, "rerun/09_aging_ncRNA/results/pseudobulk/pseudobulk_all.rds"))

per_unit_rows <- list()
for (u_i in seq_along(units)) {
  u <- units[u_i]
  unit_tag <- gsub("[^A-Za-z0-9]+", "_", u)
  gl <- readRDS(file.path(res_dir, paste0(unit_tag, "_gene_lists.rds")))
  lncrna_genes <- gl$lncrna_genes
  dm2 <- gl$donor_meta

  pb2 <- raw$pseudobulk[[u]][, dm2$personid, drop = FALSE]
  y <- DGEList(counts = pb2, samples = dm2)
  keep_g <- rownames(pb2) %in% lncrna_genes
  y <- y[keep_g, , keep.lib.sizes = FALSE]
  y <- calcNormFactors(y, method = "TMM")
  logcpm <- cpm(y, log = TRUE)
  detect_rate <- rowMeans(pb2[rownames(logcpm), , drop = FALSE] > 0)

  per_unit_rows[[u]] <- data.frame(
    lncRNA_gene = rownames(logcpm), analysis_unit = u,
    mean_logcpm = rowMeans(logcpm), detect_rate = detect_rate
  )
  write_progress(sprintf("Finished unit %d/%d: %s (%d lncRNAs)", u_i, length(units), u, nrow(logcpm)))
}
per_unit_tbl <- do.call(rbind, per_unit_rows)

# Aggregate across units to one row per lncRNA
gene_summary <- per_unit_tbl %>%
  group_by(lncRNA_gene) %>%
  summarise(
    n_units_tested = n(),
    mean_logcpm = mean(mean_logcpm),
    mean_detect_rate = mean(detect_rate),
    .groups = "drop"
  )
write_progress(sprintf("Aggregation complete, %d distinct lncRNAs (union across all units)", nrow(gene_summary)))

# Merge in n_pathways_robust (fill 0 for those without robust records)
by_lnc <- read.csv(file.path(out_dir, "crosscell_replication_by_lncRNA.csv"))
gene_summary <- merge(gene_summary, by_lnc[, c("lncRNA_gene", "n_pathways_robust", "max_celltypes")],
                       by = "lncRNA_gene", all.x = TRUE)
gene_summary$n_pathways_robust[is.na(gene_summary$n_pathways_robust)] <- 0
gene_summary$max_celltypes[is.na(gene_summary$max_celltypes)] <- 0

write.csv(gene_summary, file.path(out_dir, "abundance_confound_check_data.csv"), row.names = FALSE)

# Overall Spearman correlation
ct_logcpm <- cor.test(gene_summary$mean_logcpm, gene_summary$n_pathways_robust, method = "spearman", exact = FALSE)
ct_detect <- cor.test(gene_summary$mean_detect_rate, gene_summary$n_pathways_robust, method = "spearman", exact = FALSE)
ct_nunits <- cor.test(gene_summary$n_units_tested, gene_summary$n_pathways_robust, method = "spearman", exact = FALSE)

# Partial correlation after controlling for n_units_tested (linear regression residual method, same treatment as scripts 09/10)
resid_out <- function(v, covar) as.numeric(residuals(lm(v ~ covar)))
logcpm_adj <- resid_out(gene_summary$mean_logcpm, gene_summary$n_units_tested)
robust_adj <- resid_out(gene_summary$n_pathways_robust, gene_summary$n_units_tested)
ct_logcpm_adj <- cor.test(logcpm_adj, robust_adj, method = "spearman", exact = FALSE)

detect_adj <- resid_out(gene_summary$mean_detect_rate, gene_summary$n_units_tested)
ct_detect_adj <- cor.test(detect_adj, robust_adj, method = "spearman", exact = FALSE)

result_tbl <- data.frame(
  test = c("logCPM vs n_pathways_robust (overall)",
           "detection rate vs n_pathways_robust (overall)",
           "n_units_tested vs n_pathways_robust (overall, structural covariate)",
           "logCPM vs n_pathways_robust (after controlling for n_units_tested)",
           "detection rate vs n_pathways_robust (after controlling for n_units_tested)"),
  n = nrow(gene_summary),
  spearman_rho = c(unname(ct_logcpm$estimate), unname(ct_detect$estimate), unname(ct_nunits$estimate),
                    unname(ct_logcpm_adj$estimate), unname(ct_detect_adj$estimate)),
  p_value = c(ct_logcpm$p.value, ct_detect$p.value, ct_nunits$p.value, ct_logcpm_adj$p.value, ct_detect_adj$p.value)
)
write.csv(result_tbl, file.path(out_dir, "abundance_confound_check_results.csv"), row.names = FALSE)

# Specific positions of the 9 target lncRNAs within this background distribution (percentiles given directly, for comparison with conclusions of earlier steps)
TARGET_LNCRNA <- c("ZFAS1", "SNHG6", "SNHG7", "DANCR", "GAS5", "NEAT1", "SNHG3", "SNHG5", "SNHG12")
gene_summary$logcpm_percentile <- round(100 * rank(gene_summary$mean_logcpm) / nrow(gene_summary), 1)
gene_summary$robust_percentile <- round(100 * rank(gene_summary$n_pathways_robust) / nrow(gene_summary), 1)
target_tbl <- gene_summary[gene_summary$lncRNA_gene %in% TARGET_LNCRNA, ]
target_tbl <- target_tbl[order(-target_tbl$n_pathways_robust), ]
write.csv(target_tbl, file.path(out_dir, "abundance_confound_check_targets.csv"), row.names = FALSE)

write_progress("All done")

summary_txt <- file.path(out_dir, "abundance_confound_check_summary_readable.txt")
sink(summary_txt, split = TRUE)
cat("=== Abundance/detection rate vs n_pathways_robust (degree of broad significance) ===\n\n")
print(result_tbl, row.names = FALSE)
cat(sprintf("\nBackground: %d lncRNAs in total (union across all units) included in the test\n", nrow(gene_summary)))
cat("\nPercentile positions of the 9 target lncRNAs in terms of abundance/degree of broad significance:\n")
print(target_tbl[, c("lncRNA_gene","n_units_tested","mean_logcpm","logcpm_percentile",
                      "n_pathways_robust","robust_percentile")], row.names = FALSE)
cat("\nDone.\n")
sink()
