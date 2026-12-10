# MVP plan, steps 3/4: use predefined pathway sets (Hallmark, ~50) in place of single-gene trans analysis.
#
# Background: single-gene trans analysis (script 04) has thousands to tens of thousands of candidates, and the "pick the strongest one" operation suffers
# from severe winner's curse for sample sizes of n=16-58, so the real analysis and the negative control cannot be distinguished (see the investigation records in change_test.log).
# The cis positive control (script 06) proved that the data themselves have the ability to detect real signals, as long as the number of candidates
# is brought down. This script reduces candidates from thousands of mRNA genes to ~50 Hallmark pathways, and **no longer "picks the strongest one";
# instead every lncRNA x every pathway is tested separately** (not selecting the best out of K pathways, but testing each of the K pathways
# independently), which is a standard, well-calibrated multiple-testing framework and no longer needs a permutation test to correct for the inflation
# brought by "picking the best" (the null distribution of the permutation test was itself diagnosed as problematic on this data; see the earlier
# SVA/cis investigation records).
#
# Pathway scoring: use the mean z-score of the Hallmark gene set member genes in the residual matrix (a simplified module score;
# the GSVA package is not installed, so this faster and more transparent approach is used for the MVP version, which is sufficient; if results turn out ambiguous later,
# GSVA/ssGSEA can be used for a more rigorous version for comparison).
#
# Negative control: shuffle the donor order of the pathway score matrix (breaking the real lncRNA-pathway correspondence while keeping
# each one's internal structure), and rerun the same testing workflow as an honest null reference.

# Data root (original workspace with the rds files and results/) is set by the AGENCRNA_ROOT environment variable; see configs/paths.example.env
PROJECT_ROOT <- Sys.getenv("AGENCRNA_ROOT")
if (!nzchar(PROJECT_ROOT)) stop("Please set the AGENCRNA_ROOT environment variable first")

suppressPackageStartupMessages({
  library(msigdbr)
  library(dplyr)
})

set.seed(20260902)
MIN_PATHWAY_GENES <- 5  # minimum overlap of pathway member genes with this unit's mRNA background pool; pathways with too few are not scored

PROGRESS_FILE <- file.path(PROJECT_ROOT, "corre_test/logs/07_progress.txt")
write_progress <- function(msg) {
  cat(sprintf("[%s] %s\n", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), msg),
      file = PROGRESS_FILE, append = TRUE)
}
cat("", file = PROGRESS_FILE)
write_progress("Script started")

# Hallmark gene sets (human)
hallmark <- msigdbr(species = "Homo sapiens", collection = "H")
pathway_list <- split(hallmark$gene_symbol, hallmark$gs_name)
write_progress(sprintf("Hallmark pathway sets loaded, %d pathways in total", length(pathway_list)))

res_dir <- file.path(PROJECT_ROOT, "corre_test/results/clean_residuals")
out_dir <- file.path(PROJECT_ROOT, "corre_test/results/pathway_correlation")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

units_summary <- read.csv(file.path(PROJECT_ROOT, "corre_test/results/clean_residuals_summary.csv"))
units <- units_summary$analysis_unit

# Pathway scoring: z-score the member genes, then take the mean (donor x pathway matrix)
score_pathways <- function(resid_mat, mrna_genes, pathway_list) {
  z <- t(scale(t(resid_mat[mrna_genes, , drop = FALSE])))  # z-score each gene across donors
  scores <- list()
  kept_pathways <- character(0)
  for (pname in names(pathway_list)) {
    genes_in_bg <- intersect(pathway_list[[pname]], mrna_genes)
    if (length(genes_in_bg) < MIN_PATHWAY_GENES) next
    scores[[pname]] <- colMeans(z[genes_in_bg, , drop = FALSE], na.rm = TRUE)
    kept_pathways <- c(kept_pathways, pname)
  }
  score_mat <- do.call(rbind, scores)  # pathway x donor
  rownames(score_mat) <- kept_pathways
  score_mat
}

test_lncrna_vs_pathway <- function(resid_mat, lncrna_genes, score_mat) {
  rows <- list()
  for (g in lncrna_genes) {
    y_vec <- resid_mat[g, ]
    for (p in rownames(score_mat)) {
      ct <- cor.test(y_vec, score_mat[p, ], method = "spearman", exact = FALSE)
      rows[[length(rows) + 1]] <- data.frame(
        lncRNA_gene = g, pathway = p, spearman_r = ct$estimate, p_value = ct$p.value
      )
    }
  }
  tbl <- do.call(rbind, rows)
  tbl$FDR <- p.adjust(tbl$p_value, method = "BH")
  tbl
}

master_rows <- list()

for (u_i in seq_along(units)) {
  u <- units[u_i]
  unit_tag <- gsub("[^A-Za-z0-9]+", "_", u)
  write_progress(sprintf("===== Starting unit %d/%d: %s =====", u_i, length(units), u))
  t0 <- Sys.time()

  resid_mat <- readRDS(file.path(res_dir, paste0(unit_tag, "_residuals.rds")))
  gl <- readRDS(file.path(res_dir, paste0(unit_tag, "_gene_lists.rds")))
  mrna_genes <- gl$mrna_genes
  lncrna_genes <- gl$lncrna_genes
  n_donors <- ncol(resid_mat)

  score_mat <- score_pathways(resid_mat, mrna_genes, pathway_list)
  if (nrow(score_mat) < 5) {
    write_progress(sprintf("%s: too few pathways (%d), skipping", u, nrow(score_mat)))
    next
  }

  # Real analysis
  real_tbl <- test_lncrna_vs_pathway(resid_mat, lncrna_genes, score_mat)
  real_tbl$analysis_unit <- u
  write.csv(real_tbl, file.path(out_dir, paste0(unit_tag, "_real_lncRNA_pathway.csv")), row.names = FALSE)

  # Negative control: shuffle the donor order of the pathway score matrix
  score_mat_shuffled <- score_mat[, sample(ncol(score_mat)), drop = FALSE]
  colnames(score_mat_shuffled) <- colnames(score_mat)  # keep column names (donor id) unchanged, but contents are now misaligned
  neg_tbl <- test_lncrna_vs_pathway(resid_mat, lncrna_genes, score_mat_shuffled)
  neg_tbl$analysis_unit <- u
  write.csv(neg_tbl, file.path(out_dir, paste0(unit_tag, "_negctrl_lncRNA_pathway.csv")), row.names = FALSE)

  n_fdr_real <- sum(real_tbl$FDR < 0.05)
  n_fdr_neg <- sum(neg_tbl$FDR < 0.05)
  wilcox_p <- tryCatch(wilcox.test(abs(real_tbl$spearman_r), abs(neg_tbl$spearman_r))$p.value, error = function(e) NA)
  elapsed <- round(as.numeric(difftime(Sys.time(), t0, units = "secs")), 1)

  write_progress(sprintf("===== Finished unit %d/%d: %s (%.1fs) | pathways=%d, lncRNA=%d, tests=%d | real FDR<0.05=%d(%.1f%%) median |r|=%.3f | control FDR<0.05=%d(%.1f%%) median |r|=%.3f | Wilcoxon p=%.2e =====",
                          u_i, length(units), u, elapsed, nrow(score_mat), length(lncrna_genes), nrow(real_tbl),
                          n_fdr_real, 100 * n_fdr_real / nrow(real_tbl), median(abs(real_tbl$spearman_r)),
                          n_fdr_neg, 100 * n_fdr_neg / nrow(neg_tbl), median(abs(neg_tbl$spearman_r)), wilcox_p))

  master_rows[[u]] <- data.frame(
    analysis_unit = u, n_donors = n_donors, n_pathways = nrow(score_mat), n_lncRNA = length(lncrna_genes),
    n_pairs = nrow(real_tbl),
    real_pct_FDR_lt_0.05 = round(100 * n_fdr_real / nrow(real_tbl), 2),
    real_median_abs_r = round(median(abs(real_tbl$spearman_r)), 3),
    negctrl_pct_FDR_lt_0.05 = round(100 * n_fdr_neg / nrow(neg_tbl), 2),
    negctrl_median_abs_r = round(median(abs(neg_tbl$spearman_r)), 3),
    wilcox_p = wilcox_p
  )
}

master_tbl <- do.call(rbind, master_rows)
write.csv(master_tbl, file.path(out_dir, "master_summary_pathway.csv"), row.names = FALSE)
write_progress("All done")

summary_txt <- file.path(out_dir, "master_summary_readable.txt")
sink(summary_txt, split = TRUE)
cat("=== lncRNA-pathway correlation: real vs negative control summary ===\n")
print(master_tbl, row.names = FALSE)
cat("\nDone.\n")
sink()
