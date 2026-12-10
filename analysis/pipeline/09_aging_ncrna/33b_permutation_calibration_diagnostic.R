# Troubleshooting the abnormal result of scripts 31/32 that "almost all genes are significant": the negative control (script 32, mRNA finds mRNA,
# target/background strictly mutually exclusive, unaffected by self-correlation contamination) shows that 94%-100% of fake target genes can also
# find an FDR<0.05 "significant" mRNA partner within that cell type, versus the proportion of script 31 (lncRNA finds mRNA) before its fix
# which is almost as high - indicating the problem is not (only) self-correlation contamination; the whole workflow of "picking the strongest from K candidates, deciding significance by permutation test"
# itself may have a calibration problem in the setting of small sample size (n=16-58) + a huge number of candidate genes (5000-15000).
# This script uses cDC2 (the smallest unit, n=24, fastest to run) for two checks:
# (a) Verify that the Spearman correlation computed by the "rank transform + crossprod matrix multiplication" implementation matches the R built-in cor(method="spearman")
#     exactly (ruling out the possibility of a computation error in the self-written "speed-up" implementation).
# (b) Fix one randomly drawn set of "fake target" genes, run the permutation test with N_PERM=200 (current setting) and N_PERM=3000,
#     and compare the quantiles of the empirical null distribution of the "strongest correlation" and whether the FDR<0.05 fraction, as N_PERM increases,
#     drops markedly. Used to judge: if the fraction drops sharply when N_PERM goes 200→3000, the main cause is too few permutations
#     and the tail estimate of the null distribution is unstable; if the fraction barely changes (still 90%+), it is a more fundamental statistical
#     phenomenon - with small n and a huge number of candidate genes, the true null distribution of the "strongest correlation" itself (no matter how many permutations)
#     has a high expected value (extreme-value statistics: the max of n iid normal quantities, whose mean grows with the log of the number of candidates K), not an
#     implementation or permutation-count problem; a more conservative decision framework is needed (e.g. limiting the number of candidate genes, requiring cross-validation
#     replication, or using shrinkage estimation methods) to solve it.

# Data root (original workspace with the rds files and results/) is set by the AGENCRNA_ROOT environment variable; see configs/paths.example.env
PROJECT_ROOT <- Sys.getenv("AGENCRNA_ROOT")
if (!nzchar(PROJECT_ROOT)) stop("Please set the AGENCRNA_ROOT environment variable first")

suppressPackageStartupMessages({
  library(edgeR)
  library(limma)
  library(dplyr)
})

set.seed(20260901)

# conda run wrapper crashes with a cp1252 encoding error on Chinese characters when printing the captured child-process stdout
# (a known project issue, see change.log 2026-08-19); this script has no CSV output and relies entirely on console printing,
# so the previous run (task b4h2igbdw) lost all diagnostic results. sink() is now used to let R write the output directly to a file,
# bypassing the secondary capture/printing step of conda on stdout.
out_txt <- file.path(PROJECT_ROOT, "rerun/09_aging_ncRNA/results/lncRNA_mRNA_correlation_negctrl/permutation_calibration_diagnostic_output.txt")
sink(out_txt, split = TRUE)

annot_dir <- file.path(PROJECT_ROOT, "rerun/09_aging_ncRNA/results/ncRNA_annotation")
annot <- read.csv(file.path(annot_dir, "gene_biotype_annotation_full.csv"))
protein_coding_genes <- unique(annot$query_gene[annot$gene_biotype == "protein_coding"])
sexchr <- read.csv(file.path(annot_dir, "sex_chromosome_genes.csv"))
chrY_genes <- unique(sexchr$gene_name[sexchr$seqnames == "Y"])
protein_coding_genes <- setdiff(protein_coding_genes, unique(c("XIST", chrY_genes)))

raw <- readRDS(file.path(PROJECT_ROOT, "rerun/09_aging_ncRNA/results/pseudobulk/pseudobulk_all.rds"))
u <- "cDC2"
dm <- raw$donor_meta[[u]]
keep <- dm$gender %in% c("F", "M") & dm$n_cells >= 20
dm2 <- dm[keep, ]
dm2$Sex <- factor(dm2$gender, levels = c("F", "M"))
dm2$exp_names <- factor(dm2$exp_names)
dm2$age_c <- dm2$age - mean(dm2$age)

pb2 <- raw$pseudobulk[[u]][, dm2$personid, drop = FALSE]
y <- DGEList(counts = pb2, samples = dm2)
design <- model.matrix(~ age_c + Sex + exp_names, data = dm2)
y <- y[filterByExpr(y, design = design), , keep.lib.sizes = FALSE]
y <- calcNormFactors(y, method = "TMM")
logcpm <- cpm(y, log = TRUE)
logcpm_resid <- removeBatchEffect(logcpm, batch = dm2$exp_names, batch2 = dm2$Sex,
                                   design = model.matrix(~ age_c, data = dm2))

mrna_all <- intersect(rownames(logcpm_resid), protein_coding_genes)
cat(sprintf("cDC2: n_donors=%d, mRNA candidate pool=%d\n\n", nrow(dm2), length(mrna_all)))

fake_target <- sample(mrna_all, 359)  # aligned with the number of targets of cDC2 in scripts 31/32
mrna_bg <- setdiff(mrna_all, fake_target)

X <- t(logcpm_resid[mrna_bg, , drop = FALSE])
Y <- t(logcpm_resid[fake_target, , drop = FALSE])
n <- nrow(X)

rank_scale <- function(mat) {
  r <- apply(mat, 2, rank)
  s <- scale(r)
  s[is.na(s)] <- 0
  s
}
Xs <- rank_scale(X)
Ys <- rank_scale(Y)
R_obs <- crossprod(Xs, Ys) / (n - 1)

# --- (a) Correctness check: draw 5 random gene pairs, compare fast implementation vs R built-in cor(method="spearman") ---
cat("=== (a) Spearman implementation correctness check (5 random gene pairs) ===\n")
set.seed(1)
check_i <- sample(seq_len(ncol(X)), 5)
check_j <- sample(seq_len(ncol(Y)), 5)
for (k in 1:5) {
  fast_r <- R_obs[check_i[k], check_j[k]]
  base_r <- cor(X[, check_i[k]], Y[, check_j[k]], method = "spearman")
  cat(sprintf("  %s vs %s: fast implementation r=%.6f, base R cor()=%.6f, difference=%.2e\n",
              mrna_bg[check_i[k]], fake_target[check_j[k]], fast_r, base_r, abs(fast_r - base_r)))
}

best_idx <- apply(R_obs, 2, function(col) which.max(abs(col)))
best_r <- R_obs[cbind(best_idx, seq_along(best_idx))]
cat(sprintf("\nObserved strongest correlation: median=%.3f, 10th percentile=%.3f, min=%.3f\n",
            median(abs(best_r)), quantile(abs(best_r), 0.10), min(abs(best_r))))

# --- (b) N_PERM=200 vs 3000 comparison ---
run_perm <- function(n_perm) {
  perm_maxr <- matrix(NA_real_, nrow = n_perm, ncol = ncol(Ys))
  set.seed(42)  # fixed seed; both permutation runs use the same prefix of random permutations, for a fair comparison
  for (p in seq_len(n_perm)) {
    perm_idx <- sample(n)
    Rp <- crossprod(Xs, Ys[perm_idx, , drop = FALSE]) / (n - 1)
    perm_maxr[p, ] <- apply(abs(Rp), 2, max)
  }
  emp_p <- vapply(seq_along(best_r), function(i) {
    (1 + sum(perm_maxr[, i] >= abs(best_r[i]))) / (n_perm + 1)
  }, numeric(1))
  fdr <- p.adjust(emp_p, method = "BH")
  list(perm_maxr = perm_maxr, emp_p = emp_p, fdr = fdr)
}

cat("\n=== (b) N_PERM=200 ===\n")
t0 <- Sys.time()
res200 <- run_perm(200)
cat(sprintf("Elapsed %.1fs\n", as.numeric(difftime(Sys.time(), t0, units = "secs"))))
cat(sprintf("Null distribution (strongest |r| of a single permutation) quantiles: 50%%=%.3f 90%%=%.3f 99%%=%.3f max=%.3f\n",
            quantile(res200$perm_maxr, 0.5), quantile(res200$perm_maxr, 0.9),
            quantile(res200$perm_maxr, 0.99), max(res200$perm_maxr)))
cat(sprintf("FDR<0.05 fraction: %.1f%% (%d/%d)\n", 100*mean(res200$fdr < 0.05), sum(res200$fdr < 0.05), length(res200$fdr)))
cat(sprintf("Number of genes whose empirical p-value hits the floor (=1/201=0.004975): %d/%d\n", sum(res200$emp_p < 0.005), length(res200$emp_p)))

cat("\n=== (b) N_PERM=3000 ===\n")
t0 <- Sys.time()
res3000 <- run_perm(3000)
cat(sprintf("Elapsed %.1fs\n", as.numeric(difftime(Sys.time(), t0, units = "secs"))))
cat(sprintf("Null distribution (strongest |r| of a single permutation) quantiles: 50%%=%.3f 90%%=%.3f 99%%=%.3f max=%.3f\n",
            quantile(res3000$perm_maxr, 0.5), quantile(res3000$perm_maxr, 0.9),
            quantile(res3000$perm_maxr, 0.99), max(res3000$perm_maxr)))
cat(sprintf("FDR<0.05 fraction: %.1f%% (%d/%d)\n", 100*mean(res3000$fdr < 0.05), sum(res3000$fdr < 0.05), length(res3000$fdr)))
cat(sprintf("Number of genes whose empirical p-value hits the floor (=1/3001=0.000333): %d/%d\n", sum(res3000$emp_p < 1/3001+1e-9), length(res3000$emp_p)))

cat("\n=== Conclusion ===\n")
cat(sprintf("FDR<0.05 fraction change: %.1f%% (N=200) -> %.1f%% (N=3000)\n",
            100*mean(res200$fdr < 0.05), 100*mean(res3000$fdr < 0.05)))
cat("If the fraction drops sharply (e.g. down to <50%), the main cause is too few permutations and an unstable estimate of the null distribution tail.\n")
cat("If the fraction barely changes (still >80%), it is an extreme-value statistics phenomenon (winner's curse) with small n and a huge number of candidate genes,\n")
cat("  not an implementation or permutation-count problem; a more conservative decision framework is needed rather than simply increasing N_PERM.\n")
cat("Done.\n")
sink()
