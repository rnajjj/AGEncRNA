# Stage 9 (new project: predict lncRNA expression from mRNA expression), step 1: lncRNA-mRNA correlation test, done separately per cell type.
# Background: see <AGENCRNA_ROOT>/expert_consultation_mRNA_predict_lncRNA.md.
#
# Methodology notes (uses the same donor-level pseudobulk data as Stage 8, but no age association test here,
# only the mRNA-lncRNA co-expression relationship itself is measured):
# 1. Analysis unit = cell type/subtype, computed independently one by one, not pooled across types (to avoid Simpson's-paradox-style spurious correlation,
#    see the literature cited in section 3 of expert_consultation_mRNA_predict_lncRNA.md). Exclude the 3 "pending_review"
#    low-confidence/undetermined clusters (not formal cell types) and rare subtypes with donor count <15 (Naive CD8 T cell/
#    GZMK+ effector memory CD8 T, etc. have only 1 donor, so cross-donor correlation cannot be computed).
# 2. mRNA background pool = protein_coding genes, excluding XIST+chrY genes (following the sex-confounding handling of script 27,
#    so that the observed "correlation" is not merely the binary sex structure).
# 3. lncRNA target set = long non-coding RNA definition (lincRNA/antisense/processed_transcript/sense_intronic/
#    sense_overlapping/3prime_overlapping_ncRNA/bidirectional_promoter_lncRNA/macro_lncRNA/
#    non_coding), excluding small ncRNAs such as miRNA/snRNA/snoRNA (those are a subset of is_ncRNA in script 25,
#    but biologically not "lncRNA"), and also **not pre-filtered by any significance**; script 27 only tested the candidate ncRNAs with significant age association
#    (79 of them), whereas this script tests all lncRNAs retained after filterByExpr in that cell type, avoiding selection bias.
# 4. Batch correction: after TMM-normalized logCPM, use limma::removeBatchEffect(batch=exp_names, batch2=Sex,
#    design=model.matrix(~age_c)) to remove batch + sex confounding; **the design argument must be passed**; this is the pitfall script 27
#    2026-09-01 (3rd fix) ran into: removeBatchEffect without design defaults to an intercept-only design,
#    equivalent to assuming batch is orthogonal to all other variables; in this dataset batch-age R²=0.956, so omitting design makes
#    the batch coefficient absorb and delete the age variation collinear with batch as noise (the script 27 diagnostic shows that in the no_design version
#    the age signal R² in residuals plunges from 0.26~0.72 in the raw data to 0.003~0.046, almost completely removed). Although this script's goal
#    is not to test age effects, age is the only recorded biological covariate in this dataset that could drive real mRNA-lncRNA cross-donor
#    co-variation (sex is already removed as batch2 by convention); without protecting it the same signal loss occurs,
#    making the correlation analysis systematically underpowered (real age-driven co-expression is also deleted as batch noise). The method is consistent with script 27
#    after its fix; see the change.log 2026-09-01 entry "external expert review found a deeper bug".
# 5. Correlation: Spearman, implemented by "ranking each gene's expression values first, then computing Pearson correlation on the ranks"
#    (equivalent to Spearman, but the full mRNA x lncRNA correlation matrix can be computed in batch with matrix multiplication crossprod,
#    several orders of magnitude faster than calling cor.test pair by pair, which is what makes hundreds of permutation loops feasible).
# 6. Significance: the raw p-value of each lncRNA's "strongest mRNA correlation" (the one with the largest |r|) is systematically inflated because it is "picked as the strongest out of
#    tens of thousands of mRNAs" (multiple comparisons + selection bias), so the p-value of cor.test cannot be used directly. A permutation test is used instead:
#    shuffle the lncRNA expression matrix of this cell type as a whole across donors (preserving the correlation structure between genes, only breaking the
#    mRNA-lncRNA correspondence), recompute "the strongest correlation per lncRNA", repeat N_PERM times,
#    to get an empirical null distribution; the quantile of the true value in the null distribution is converted into an empirical p-value, then, within the same cell type,
#    BH FDR correction is applied. The method follows the standard WGCNA practice of building the null distribution by permutation and the methodological literature on permutation-based FDR
#    (see section 6 of expert_consultation_mRNA_predict_lncRNA.md).
# 7. N_PERM is first set to 200 for a first-pass scan (empirical p-value resolution of 0.005, enough to judge "whether there is any signal";
#    if a cell type shows a strong signal and needs a more precise p-value, it can later be rerun alone with N_PERM raised to 1000+,
#    there is no need to run a large number of permutations on all 19 analysis units).

# Data root (original workspace with the rds files and results/) is set by the AGENCRNA_ROOT environment variable; see configs/paths.example.env
PROJECT_ROOT <- Sys.getenv("AGENCRNA_ROOT")
if (!nzchar(PROJECT_ROOT)) stop("Please set the AGENCRNA_ROOT environment variable first")

suppressPackageStartupMessages({
  library(edgeR)
  library(limma)
  library(dplyr)
})

set.seed(20260901)

MIN_CELLS_PER_DONOR <- 20
MIN_DONORS_PER_UNIT <- 15
N_PERM <- 200
TOP_N_PARTNERS_SAVE <- 20
FDR_SAVE_PARTNERS <- 0.25

annot_dir <- file.path(PROJECT_ROOT, "rerun/09_aging_ncRNA/results/ncRNA_annotation")
annot <- read.csv(file.path(annot_dir, "gene_biotype_annotation_full.csv"))

LNCRNA_BIOTYPES <- c("lincRNA", "antisense", "processed_transcript", "sense_intronic",
                      "sense_overlapping", "3prime_overlapping_ncRNA",
                      "bidirectional_promoter_lncRNA", "macro_lncRNA", "non_coding")
lncrna_genes_raw <- unique(annot$query_gene[annot$gene_biotype %in% LNCRNA_BIOTYPES])
protein_coding_genes <- unique(annot$query_gene[annot$gene_biotype == "protein_coding"])

# **Key deduplication step (added after a problem was found on the first run on 2026-09-01)**: the biotype annotation of script 25 matches EnsDb by gene
# symbol, and one symbol may correspond to several different Ensembl loci (same name but different ENSG IDs),
# one of which is protein_coding and another happens to fall in this project's lncRNA biotype list (e.g. CYB561D2:
# ENSG00000114395=protein_coding + ENSG00000271858=antisense; the same holds for MEIOB/DAXX/PSMB1,
# each also has a processed_transcript record). Yet the expression matrix has only one column per name (CellRanger keeps just one locus for
# each symbol), so without handling, such "dual identity" symbols appear in both the mRNA background pool
# and the lncRNA target set - when computing the "strongest mRNA partner" for such a lncRNA, it is itself in the mRNA candidate pool,
# so its correlation with itself = 1.000 is computed, creating a spurious "perfect correlation" that is judged the most significant and ranked at the very top of
# the result table (on the first run, the top-FDR candidates in several units such as cDC2/Whole_PBMC were all this self-correlation,
# e.g. when lncRNA_gene=="CYB561D2", best_mRNA_partner is also "CYB561D2" itself).
# Handling: any symbol that appears in both the protein_coding and lncRNA candidate lists is always
# removed from the lncRNA target set (judged as unclean dual annotation; better to test fewer than to introduce self-correlation contamination; kept in the mRNA background pool because
# that column of the expression matrix more likely corresponds to the protein_coding locus, the default choice of the CellRanger reference genome).
ambiguous_symbols <- intersect(protein_coding_genes, lncrna_genes_raw)
lncrna_genes <- setdiff(lncrna_genes_raw, ambiguous_symbols)
cat("lncRNA target set (whole-genome annotation definition, not filtered by in-dataset expression):", length(lncrna_genes_raw), "genes\n")
cat("Of these, genes sharing a symbol with a protein_coding gene, judged as dual-annotation contamination and removed:", length(ambiguous_symbols), "genes\n")
cat("lncRNA target set after removal:", length(lncrna_genes), "genes\n")

sexchr <- read.csv(file.path(annot_dir, "sex_chromosome_genes.csv"))
chrY_genes <- unique(sexchr$gene_name[sexchr$seqnames == "Y"])
SEX_MARKER_EXCLUDE <- unique(c("XIST", chrY_genes))
n_before_exclude <- length(protein_coding_genes)
protein_coding_genes <- setdiff(protein_coding_genes, SEX_MARKER_EXCLUDE)
cat("mRNA background pool: sex-marker genes removed (XIST+chrY):", n_before_exclude - length(protein_coding_genes), "genes\n")
cat("protein_coding gene count (mRNA background pool, after removal):", length(protein_coding_genes), "\n\n")

raw <- readRDS(file.path(PROJECT_ROOT, "rerun/09_aging_ncRNA/results/pseudobulk/pseudobulk_all.rds"))
pseudobulk_list <- raw$pseudobulk
donor_meta_list <- raw$donor_meta

EXCLUDE_UNITS <- c("Low_confidence_pending_review",
                    "Low_confidence_NK_leaning_pending_review",
                    "Mixed_CD4CD8_cytotoxic_pending_review")
units <- setdiff(names(pseudobulk_list), EXCLUDE_UNITS)
cat("Number of candidate analysis units (3 pending_review buckets already removed):", length(units), "\n\n")

out_dir <- file.path(PROJECT_ROOT, "rerun/09_aging_ncRNA/results/lncRNA_mRNA_correlation")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# Efficient matrix implementation of Spearman correlation: rank each column and standardize, then crossprod computes the whole mRNA x lncRNA
# correlation matrix at once; a permutation test only needs to re-standardize the shuffled lncRNA matrix and run crossprod once more.
spearman_matrix <- function(X_ranked_scaled, Y_ranked_scaled, n) {
  crossprod(X_ranked_scaled, Y_ranked_scaled) / (n - 1)
}
rank_scale <- function(mat) {
  r <- apply(mat, 2, rank)
  s <- scale(r)
  s[is.na(s)] <- 0
  s
}

master_rows <- list()
t_start_all <- Sys.time()

for (u in units) {
  t0 <- Sys.time()
  dm <- donor_meta_list[[u]]
  keep <- dm$gender %in% c("F", "M") & dm$n_cells >= MIN_CELLS_PER_DONOR
  dm2 <- dm[keep, ]
  if (nrow(dm2) < MIN_DONORS_PER_UNIT) {
    cat(sprintf("[skipped] %s: only %d qualifying donors (<%d threshold)\n", u, nrow(dm2), MIN_DONORS_PER_UNIT))
    next
  }
  dm2$Sex <- factor(dm2$gender, levels = c("F", "M"))
  dm2$exp_names <- factor(dm2$exp_names)
  dm2$age_c <- dm2$age - mean(dm2$age)

  pb <- pseudobulk_list[[u]]
  pb2 <- pb[, dm2$personid, drop = FALSE]

  y <- DGEList(counts = pb2, samples = dm2)
  design <- model.matrix(~ age_c + Sex + exp_names, data = dm2)
  keep_genes <- filterByExpr(y, design = design)
  y <- y[keep_genes, , keep.lib.sizes = FALSE]
  y <- calcNormFactors(y, method = "TMM")
  logcpm <- cpm(y, log = TRUE)
  logcpm_resid <- removeBatchEffect(logcpm, batch = dm2$exp_names, batch2 = dm2$Sex,
                                     design = model.matrix(~ age_c, data = dm2))

  mrna_bg <- intersect(rownames(logcpm_resid), protein_coding_genes)
  lnc_target <- intersect(rownames(logcpm_resid), lncrna_genes)

  if (length(mrna_bg) < 50 || length(lnc_target) < 5) {
    cat(sprintf("[skipped] %s: mRNA background pool=%d, lncRNA target set=%d (after filterByExpr), too small to analyze\n",
                u, length(mrna_bg), length(lnc_target)))
    next
  }

  X <- t(logcpm_resid[mrna_bg, , drop = FALSE])   # donor x mRNA
  Y <- t(logcpm_resid[lnc_target, , drop = FALSE]) # donor x lncRNA
  n <- nrow(X)

  Xs <- rank_scale(X)
  Ys <- rank_scale(Y)

  R_obs <- spearman_matrix(Xs, Ys, n)  # mRNA x lncRNA

  best_idx <- apply(R_obs, 2, function(col) which.max(abs(col)))
  best_r <- R_obs[cbind(best_idx, seq_along(best_idx))]
  best_mrna <- mrna_bg[best_idx]

  perm_maxr <- matrix(NA_real_, nrow = N_PERM, ncol = ncol(Ys))
  for (p in seq_len(N_PERM)) {
    perm_idx <- sample(n)
    Rp <- spearman_matrix(Xs, Ys[perm_idx, , drop = FALSE], n)
    perm_maxr[p, ] <- apply(abs(Rp), 2, max)
  }

  emp_p <- vapply(seq_along(best_r), function(i) {
    (1 + sum(perm_maxr[, i] >= abs(best_r[i]))) / (N_PERM + 1)
  }, numeric(1))
  fdr <- p.adjust(emp_p, method = "BH")

  summary_tbl <- data.frame(
    analysis_unit = u,
    lncRNA_gene = lnc_target,
    best_mRNA_partner = best_mrna,
    spearman_r = as.numeric(best_r),
    abs_r = abs(as.numeric(best_r)),
    empirical_p = emp_p,
    FDR_within_unit = fdr,
    n_donors = n,
    n_mRNA_background = length(mrna_bg),
    n_lncRNA_tested = length(lnc_target)
  )
  summary_tbl <- summary_tbl[order(summary_tbl$FDR_within_unit, -summary_tbl$abs_r), ]

  unit_tag <- gsub("[^A-Za-z0-9]+", "_", u)
  write.csv(summary_tbl, file.path(out_dir, paste0(unit_tag, "_lncRNA_correlation_summary.csv")), row.names = FALSE)

  sig_lnc <- summary_tbl$lncRNA_gene[summary_tbl$FDR_within_unit < FDR_SAVE_PARTNERS]
  if (length(sig_lnc) > 0) {
    partner_rows <- list()
    for (g in sig_lnc) {
      col_idx <- match(g, lnc_target)
      r_vec <- R_obs[, col_idx]
      ord <- order(-abs(r_vec))
      topn <- min(TOP_N_PARTNERS_SAVE, length(r_vec))
      partner_rows[[g]] <- data.frame(
        analysis_unit = u, lncRNA_gene = g, mRNA_gene = mrna_bg[ord][seq_len(topn)],
        spearman_r = r_vec[ord][seq_len(topn)], rank = seq_len(topn)
      )
    }
    write.csv(do.call(rbind, partner_rows),
              file.path(out_dir, paste0(unit_tag, "_top", TOP_N_PARTNERS_SAVE, "_partners_FDRlt", FDR_SAVE_PARTNERS, ".csv")),
              row.names = FALSE)
  }

  n_fdr05 <- sum(summary_tbl$FDR_within_unit < 0.05)
  n_fdr25 <- sum(summary_tbl$FDR_within_unit < 0.25)
  elapsed <- round(as.numeric(difftime(Sys.time(), t0, units = "secs")), 1)
  cat(sprintf("[done] %s (%.1fs): n_donors=%d, mRNA background=%d, lncRNA tested=%d, FDR<0.05=%d(%.1f%%), FDR<0.25=%d(%.1f%%), best|r| median=%.3f, max=%.3f\n",
              u, elapsed, n, length(mrna_bg), length(lnc_target), n_fdr05, 100 * n_fdr05 / length(lnc_target),
              n_fdr25, 100 * n_fdr25 / length(lnc_target), median(summary_tbl$abs_r), max(summary_tbl$abs_r)))

  master_rows[[u]] <- data.frame(
    analysis_unit = u, n_donors = n, n_mRNA_background = length(mrna_bg), n_lncRNA_tested = length(lnc_target),
    n_FDR_lt_0.05 = n_fdr05, pct_FDR_lt_0.05 = round(100 * n_fdr05 / length(lnc_target), 2),
    n_FDR_lt_0.25 = n_fdr25, pct_FDR_lt_0.25 = round(100 * n_fdr25 / length(lnc_target), 2),
    median_best_abs_r = round(median(summary_tbl$abs_r), 3),
    max_best_abs_r = round(max(summary_tbl$abs_r), 3)
  )
}

master_tbl <- do.call(rbind, master_rows)
master_tbl <- master_tbl[order(-master_tbl$pct_FDR_lt_0.05), ]
write.csv(master_tbl, file.path(out_dir, "master_summary_by_celltype.csv"), row.names = FALSE)

total_elapsed <- round(as.numeric(difftime(Sys.time(), t_start_all, units = "mins")), 1)
cat(sprintf("\n=== All analysis units finished, total time %.1f minutes ===\n", total_elapsed))
cat("\n=== lncRNA-mRNA correlation summary per cell type (sorted by FDR<0.05 fraction, descending) ===\n")
print(master_tbl, row.names = FALSE)
cat("\nSaved to:", out_dir, "\nDone.\n")
