# Step 9: diagnose whether the "broad significance" across pathways of the top lncRNAs (ZFAS1/SNHG6/SNHG7/DANCR/GAS5/NEAT1)
# is hijacked by global library-complexity covariates such as total UMI count/number of detected genes, or is a genuine broad regulator.
#
# Background: the summary of script 08 found that, when ranking by "how many pathways replicate stably", the top lncRNAs span 44-48 of 50
# Hallmark pathways as "significant"; such a wide span does not look like specific regulation, and we suspect it is a proxy for global covariates such as library
# complexity. Such disputes (similar to trans-eQTL hotspots) have no widely accepted clean solution in the literature; the only option is to run a
# concrete diagnosis with this data: regress out total UMI count and number of detected genes as covariates, and see whether the broad
# significance of these top lncRNAs across pathways vanishes/shrinks substantially, or stays basically unchanged.
#
# Method: for each analysis unit, compute each donor's total UMI count (library size) from the raw pseudobulk counts
# and number of detected genes (genes with count>0) as covariates. For the expression residuals of the target lncRNA and for each pathway score,
# separately regress on these two covariates and take the residuals, then redo the Spearman correlation with the residuals on both sides,
# and compare the change in the FDR<0.05 fraction against the original result without covariate control.
#
# If the FDR<0.05 fraction shrinks substantially after control: the broad significance is a covariate proxy, not a genuine broad regulator,
#   and should be removed from the "top ranking", without affecting the validated conclusions with strong pathway specificity (ZFAS1-OXPHOS etc.)
# If it remains broadly significant after control: it may be a genuine broad regulator, but more careful checking is needed on whether the covariates were controlled thoroughly

# Data root (original workspace with the rds files and results/) is set by the AGENCRNA_ROOT environment variable; see configs/paths.example.env
PROJECT_ROOT <- Sys.getenv("AGENCRNA_ROOT")
if (!nzchar(PROJECT_ROOT)) stop("Please set the AGENCRNA_ROOT environment variable first")

suppressPackageStartupMessages({
  library(msigdbr)
  library(dplyr)
})

TARGET_LNCRNA <- c("ZFAS1", "SNHG6", "SNHG7", "DANCR", "GAS5", "NEAT1")
MIN_PATHWAY_GENES <- 5

PROGRESS_FILE <- file.path(PROJECT_ROOT, "corre_test/logs/09_progress.txt")
write_progress <- function(msg) {
  cat(sprintf("[%s] %s\n", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), msg),
      file = PROGRESS_FILE, append = TRUE)
}
cat("", file = PROGRESS_FILE)
write_progress("Script started")

hallmark <- msigdbr(species = "Homo sapiens", collection = "H")
pathway_list <- split(hallmark$gene_symbol, hallmark$gs_name)
write_progress(sprintf("Hallmark pathway sets loaded, %d pathways in total", length(pathway_list)))

res_dir <- file.path(PROJECT_ROOT, "corre_test/results/clean_residuals")
out_dir <- file.path(PROJECT_ROOT, "corre_test/results/covariate_check")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

units_summary <- read.csv(file.path(PROJECT_ROOT, "corre_test/results/clean_residuals_summary.csv"))
units <- units_summary$analysis_unit

raw <- readRDS(file.path(PROJECT_ROOT, "rerun/09_aging_ncRNA/results/pseudobulk/pseudobulk_all.rds"))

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

resid_out <- function(v, covar_df) {
  fit <- lm(v ~ log_umi + n_genes, data = covar_df)
  as.numeric(residuals(fit))
}

all_results <- list()

for (u_i in seq_along(units)) {
  u <- units[u_i]
  unit_tag <- gsub("[^A-Za-z0-9]+", "_", u)

  gl <- readRDS(file.path(res_dir, paste0(unit_tag, "_gene_lists.rds")))
  lncrna_genes <- gl$lncrna_genes
  targets_here <- intersect(TARGET_LNCRNA, lncrna_genes)
  if (length(targets_here) == 0) {
    write_progress(sprintf("%s: none of the target lncRNAs is in this unit, skipping", u))
    next
  }

  resid_mat <- readRDS(file.path(res_dir, paste0(unit_tag, "_residuals.rds")))
  mrna_genes <- gl$mrna_genes
  dm2 <- gl$donor_meta

  pb_raw <- raw$pseudobulk[[u]][, dm2$personid, drop = FALSE]
  total_umi <- colSums(pb_raw)
  n_genes_detected <- colSums(pb_raw > 0)
  covar_df <- data.frame(log_umi = log2(total_umi), n_genes = n_genes_detected,
                          row.names = dm2$personid)
  covar_df <- covar_df[colnames(resid_mat), , drop = FALSE]

  score_mat <- score_pathways(resid_mat, mrna_genes, pathway_list)
  if (nrow(score_mat) < 5) {
    write_progress(sprintf("%s: too few pathways, skipping", u))
    next
  }

  score_mat_adj <- t(apply(score_mat, 1, resid_out, covar_df = covar_df))
  colnames(score_mat_adj) <- colnames(score_mat)

  for (g in targets_here) {
    y_vec <- resid_mat[g, rownames(covar_df)]
    y_adj <- resid_out(y_vec, covar_df)

    for (p_i in seq_len(nrow(score_mat))) {
      p <- rownames(score_mat)[p_i]
      ct_raw <- cor.test(y_vec, score_mat[p_i, ], method = "spearman", exact = FALSE)
      ct_adj <- cor.test(y_adj, score_mat_adj[p_i, ], method = "spearman", exact = FALSE)

      all_results[[length(all_results) + 1]] <- data.frame(
        analysis_unit = u, lncRNA_gene = g, pathway = p,
        r_raw = unname(ct_raw$estimate), p_raw = ct_raw$p.value,
        r_adj = unname(ct_adj$estimate), p_adj = ct_adj$p.value
      )
    }
  }
  write_progress(sprintf("Finished unit %d/%d: %s (target lncRNA: %s)",
                          u_i, length(units), u, paste(targets_here, collapse = ",")))
}

res_tbl <- do.call(rbind, all_results)
res_tbl$FDR_raw <- p.adjust(res_tbl$p_raw, method = "BH")
res_tbl$FDR_adj <- p.adjust(res_tbl$p_adj, method = "BH")
write.csv(res_tbl, file.path(out_dir, "broad_lncRNA_covariate_check.csv"), row.names = FALSE)

summary_tbl <- res_tbl %>%
  group_by(lncRNA_gene) %>%
  summarise(
    n_tests = n(),
    n_units = length(unique(analysis_unit)),
    pct_FDR_raw_sig = round(100 * mean(FDR_raw < 0.05), 1),
    pct_FDR_adj_sig = round(100 * mean(FDR_adj < 0.05), 1),
    median_abs_r_raw = round(median(abs(r_raw)), 3),
    median_abs_r_adj = round(median(abs(r_adj)), 3),
    .groups = "drop"
  ) %>%
  arrange(desc(pct_FDR_raw_sig))

write.csv(summary_tbl, file.path(out_dir, "broad_lncRNA_covariate_check_summary.csv"), row.names = FALSE)
write_progress("All done")

summary_txt <- file.path(out_dir, "summary_readable.txt")
sink(summary_txt, split = TRUE)
cat("=== Top lncRNAs: comparison before vs after controlling covariates (total UMI count + number of detected genes) ===\n")
print(summary_tbl, row.names = FALSE)
cat("\nDone.\n")
sink()
