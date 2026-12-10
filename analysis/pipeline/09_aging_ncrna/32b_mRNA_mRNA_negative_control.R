# Stage 9.1 troubleshooting of abnormal results: mRNA-mRNA negative control.
# Background: script 31 shows that in the 11 completed cell types, 96%-99.7% of lncRNAs find a partner with FDR<0.05
#   that is a significant mRNA; the median best |r| is generally 0.77-0.96, a proportion so high it is implausible, and the workflow is highly similar to script 27, which already had problems twice
#   today (XIST sex confounding, removeBatchEffect absorbing the age signal), so it needs to be checked
#   whether it is some global confounding artifact rather than a real lncRNA-specific co-expression signal.
# Approach: replace the "lncRNA target set" with "a randomly drawn set of protein_coding genes of similar size from the mRNA background pool",
#   keep the rest of the workflow (same filterByExpr/TMM/removeBatchEffect residuals, same mRNA background pool, same set of
#   Spearman+permutation-test FDR) completely unchanged, and run a negative control of "mRNA finds mRNA partner".
# Logic: if the control group (mRNA finds mRNA) also shows a similarly high proportion of "significant" results as script 31 (mRNA finds lncRNA),
#   this indicates the problem is not in lncRNA itself but in this workflow with a small sample size (n=16-58) + a huge number of candidate genes (5000-15000),
#   which itself has a calibration failure at the "pick the strongest one" step, so almost any gene can find a seemingly significant partner
#   so the results of script 31 cannot be interpreted as evidence of "strong lncRNA predictability".
# Naming follows the negative-control naming habit of project script 18 (negative_control_sex_check).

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

annot_dir <- file.path(PROJECT_ROOT, "rerun/09_aging_ncRNA/results/ncRNA_annotation")
annot <- read.csv(file.path(annot_dir, "gene_biotype_annotation_full.csv"))
protein_coding_genes <- unique(annot$query_gene[annot$gene_biotype == "protein_coding"])

sexchr <- read.csv(file.path(annot_dir, "sex_chromosome_genes.csv"))
chrY_genes <- unique(sexchr$gene_name[sexchr$seqnames == "Y"])
SEX_MARKER_EXCLUDE <- unique(c("XIST", chrY_genes))
protein_coding_genes <- setdiff(protein_coding_genes, SEX_MARKER_EXCLUDE)

raw <- readRDS(file.path(PROJECT_ROOT, "rerun/09_aging_ncRNA/results/pseudobulk/pseudobulk_all.rds"))
pseudobulk_list <- raw$pseudobulk
donor_meta_list <- raw$donor_meta

# Run controls only on the 11 units that actually produced results in script 31; the number of target genes is aligned with that unit's
# n_lncRNA_tested (read from master_summary_by_celltype.csv)
master31 <- read.csv(file.path(PROJECT_ROOT, "rerun/09_aging_ncRNA/results/lncRNA_mRNA_correlation/master_summary_by_celltype.csv"))

out_dir <- file.path(PROJECT_ROOT, "rerun/09_aging_ncRNA/results/lncRNA_mRNA_correlation_negctrl")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

rank_scale <- function(mat) {
  r <- apply(mat, 2, rank)
  s <- scale(r)
  s[is.na(s)] <- 0
  s
}
spearman_matrix <- function(Xs, Ys, n) crossprod(Xs, Ys) / (n - 1)

master_rows <- list()
t_start_all <- Sys.time()

for (i in seq_len(nrow(master31))) {
  u <- master31$analysis_unit[i]
  n_target <- master31$n_lncRNA_tested[i]
  t0 <- Sys.time()

  dm <- donor_meta_list[[u]]
  keep <- dm$gender %in% c("F", "M") & dm$n_cells >= MIN_CELLS_PER_DONOR
  dm2 <- dm[keep, ]
  if (nrow(dm2) < MIN_DONORS_PER_UNIT) next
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

  mrna_all <- intersect(rownames(logcpm_resid), protein_coding_genes)
  if (length(mrna_all) < n_target + 50) next

  # Randomly draw n_target mRNA genes as "fake targets", the rest serve as the background pool (aligned with the size of the mRNA background pool in script 31)
  fake_target <- sample(mrna_all, n_target)
  mrna_bg <- setdiff(mrna_all, fake_target)

  X <- t(logcpm_resid[mrna_bg, , drop = FALSE])
  Y <- t(logcpm_resid[fake_target, , drop = FALSE])
  n <- nrow(X)

  Xs <- rank_scale(X)
  Ys <- rank_scale(Y)
  R_obs <- spearman_matrix(Xs, Ys, n)

  best_idx <- apply(R_obs, 2, function(col) which.max(abs(col)))
  best_r <- R_obs[cbind(best_idx, seq_along(best_idx))]

  perm_maxr <- matrix(NA_real_, nrow = N_PERM, ncol = ncol(Ys))
  for (p in seq_len(N_PERM)) {
    perm_idx <- sample(n)
    Rp <- spearman_matrix(Xs, Ys[perm_idx, , drop = FALSE], n)
    perm_maxr[p, ] <- apply(abs(Rp), 2, max)
  }

  emp_p <- vapply(seq_along(best_r), function(k) {
    (1 + sum(perm_maxr[, k] >= abs(best_r[k]))) / (N_PERM + 1)
  }, numeric(1))
  fdr <- p.adjust(emp_p, method = "BH")

  n_fdr05 <- sum(fdr < 0.05)
  n_fdr25 <- sum(fdr < 0.25)
  elapsed <- round(as.numeric(difftime(Sys.time(), t0, units = "secs")), 1)
  cat(sprintf("[done] %s (%.1fs, negative control): n_donors=%d, mRNA background=%d, fake targets=%d, FDR<0.05=%d(%.1f%%), FDR<0.25=%d(%.1f%%), best|r| median=%.3f, max=%.3f\n",
              u, elapsed, n, length(mrna_bg), length(fake_target), n_fdr05, 100 * n_fdr05 / length(fake_target),
              n_fdr25, 100 * n_fdr25 / length(fake_target), median(abs(best_r)), max(abs(best_r))))

  master_rows[[u]] <- data.frame(
    analysis_unit = u, n_donors = n, n_mRNA_background = length(mrna_bg), n_fake_target = length(fake_target),
    n_FDR_lt_0.05 = n_fdr05, pct_FDR_lt_0.05 = round(100 * n_fdr05 / length(fake_target), 2),
    n_FDR_lt_0.25 = n_fdr25, pct_FDR_lt_0.25 = round(100 * n_fdr25 / length(fake_target), 2),
    median_best_abs_r = round(median(abs(best_r)), 3),
    max_best_abs_r = round(max(abs(best_r)), 3)
  )
}

master_tbl <- do.call(rbind, master_rows)
write.csv(master_tbl, file.path(out_dir, "negctrl_master_summary_by_celltype.csv"), row.names = FALSE)

total_elapsed <- round(as.numeric(difftime(Sys.time(), t_start_all, units = "mins")), 1)
cat(sprintf("\n=== Negative control all finished, total time %.1f minutes ===\n", total_elapsed))
print(master_tbl, row.names = FALSE)
cat("\nDone.\n")
