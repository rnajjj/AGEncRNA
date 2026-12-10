# Investigate the problem found midway through step 4: after removing the age-dominated confounding (script 02), the
# FDR<0.05 fractions of the real analysis and the negative control remain almost indistinguishable (unit 1 CD14monocyte: 92.2% vs 95.7%; unit 2 CD56dim NK
# cell: 98.8% vs 99.1%). The script 02 PCA shows that after age removal, PC2 (13.6%) / PC3 (10.7%) and other principal components have
# R² close to 0 with the known covariates (age/Sex/exp_names/n_cells), indicating an unknown "hidden factor" structure that continues to
# drive this pervasive false-positive pattern. This script uses SVA (surrogate variable analysis) on cDC2 (the smallest, fastest-running
# unit) for a quick diagnosis: estimate hidden factors in unsupervised mode (mod=mod0=~1, because this project has no "variable of
# interest" to protect; this is purely exploratory screening), regress out these hidden factors, then re-compare whether the real analysis
# vs negative control FDR<0.05 fractions can be separated.
# If they can be separated: the hidden factors are indeed the culprit, and it is worth extending the SVA workflow to all 11 units and rerunning step 4.
# If they cannot be separated: the problem is not removable confounding but an inherent statistical limitation under "large K, small n" (earlier
# the permutation-count sensitivity analysis of script 33 in rerun/09_aging_ncRNA already hinted at this possibility), and the strategy needs to change
# (e.g. move to multi-gene group analysis with far fewer candidates, rather than adding more at the single-gene level).

# Data root (original workspace with the rds files and results/) is set by the AGENCRNA_ROOT environment variable; see configs/paths.example.env
PROJECT_ROOT <- Sys.getenv("AGENCRNA_ROOT")
if (!nzchar(PROJECT_ROOT)) stop("Please set the AGENCRNA_ROOT environment variable first")

suppressPackageStartupMessages({
  library(edgeR)
  library(limma)
  library(sva)
})

set.seed(20260902)
N_PERM <- 500  # for diagnostics only, slightly fewer than the formal 1000; first check whether the direction is right

annot_dir <- file.path(PROJECT_ROOT, "rerun/09_aging_ncRNA/results/ncRNA_annotation")
annot <- read.csv(file.path(annot_dir, "gene_biotype_annotation_full.csv"))
LNCRNA_BIOTYPES <- c("lincRNA", "antisense", "processed_transcript", "sense_intronic",
                      "sense_overlapping", "3prime_overlapping_ncRNA",
                      "bidirectional_promoter_lncRNA", "macro_lncRNA", "non_coding")
lncrna_genes_raw <- unique(annot$query_gene[annot$gene_biotype %in% LNCRNA_BIOTYPES])
protein_coding_genes_raw <- unique(annot$query_gene[annot$gene_biotype == "protein_coding"])
ambiguous_symbols <- intersect(protein_coding_genes_raw, lncrna_genes_raw)
lncrna_genes_clean <- setdiff(lncrna_genes_raw, ambiguous_symbols)
sexchr <- read.csv(file.path(annot_dir, "sex_chromosome_genes.csv"))
chrY_genes <- unique(sexchr$gene_name[sexchr$seqnames == "Y"])
protein_coding_genes_clean <- setdiff(protein_coding_genes_raw, unique(c("XIST", chrY_genes)))

raw <- readRDS(file.path(PROJECT_ROOT, "rerun/09_aging_ncRNA/results/pseudobulk/pseudobulk_all.rds"))
u <- "cDC2"
dm <- raw$donor_meta[[u]]
keep <- dm$gender %in% c("F", "M") & dm$n_cells >= 20
dm2 <- dm[keep, ]
dm2$Sex <- factor(dm2$gender, levels = c("F", "M"))
dm2$exp_names <- factor(dm2$exp_names)

pb2 <- raw$pseudobulk[[u]][, dm2$personid, drop = FALSE]
y <- DGEList(counts = pb2, samples = dm2)
design_filt <- model.matrix(~ Sex + exp_names, data = dm2)
y <- y[filterByExpr(y, design = design_filt), , keep.lib.sizes = FALSE]
y <- calcNormFactors(y, method = "TMM")
logcpm <- cpm(y, log = TRUE)

# Defensive cleanup: the first attempt of sva() errored with "'x' contains missing values"; investigation showed that internal iterations
# were numerically unstable on extremely low-variance/anomalous genes, producing NA/Inf. Here we explicitly drop any gene rows containing NA/Inf or with zero variance,
# to prevent such edge-case genes from derailing the whole SVA estimation
n_before_clean <- nrow(logcpm)
has_bad <- apply(logcpm, 1, function(r) any(!is.finite(r))) | (apply(logcpm, 1, var) <= 0)
logcpm <- logcpm[!has_bad, , drop = FALSE]
cat(sprintf("Defensive cleanup: removed %d genes containing NA/Inf or with zero variance, %d remaining\n", n_before_clean - nrow(logcpm), nrow(logcpm)))

out_txt <- file.path(PROJECT_ROOT, "corre_test/results/sva_diagnostic_cDC2.txt")
err_txt <- file.path(PROJECT_ROOT, "corre_test/results/sva_diagnostic_cDC2_ERROR.txt")
sink(out_txt, split = TRUE)
# R-level errors/warnings are written to a file directly, not relying on the chain of the conda run wrapper printing subprocess output
# (that chain crashes and loses information on Chinese characters; recorded several times before)
options(error = function() {
  err_msg <- paste(capture.output(traceback(2)), collapse = "\n")
  cat(sprintf("R error occurred:\n%s\n\nlast error message: %s\n", err_msg, geterrmessage()),
      file = err_txt)
  sink()
  quit(status = 1)
})

cat(sprintf("cDC2: n_donors=%d, genes after filterByExpr=%d\n\n", nrow(dm2), nrow(logcpm)))

# Estimate the number of hidden factors in unsupervised mode (mod=mod0=intercept only, no variable of interest to protect)
mod1 <- model.matrix(~ 1, data = dm2)
mod0 <- model.matrix(~ 1, data = dm2)
n_sv <- num.sv(logcpm, mod1, method = "be")
cat(sprintf("Number of hidden factors estimated by num.sv(): %d\n", n_sv))
if (n_sv < 1) n_sv <- 3  # fall back to at least 3 to see the effect, avoiding an estimate of 0 that makes comparison impossible
sva_res <- tryCatch(
  sva(logcpm, mod1, mod0, n.sv = n_sv, method = "two-step"),
  error = function(e) {
    cat(sprintf("sva() call failed (two-step): %s\n", conditionMessage(e)), file = err_txt, append = TRUE)
    NULL
  }
)
if (is.null(sva_res)) {
  cat("sva() failed, script terminated; see the ERROR file for details\n")
  sink()
  quit(status = 1)
}
cat(sprintf("Number of hidden factors actually estimated: %d\n\n", sva_res$n.sv))

SV <- sva_res$sv
cat("=== Association of hidden factors (SV) with known covariates (R², rough check of whether the first 3 SVs correspond to the known age/batch structure) ===\n")
# Need numeric age (earlier code for this unit did not read age; added here)
age_vec <- dm2$age
for (i in seq_len(min(3, ncol(SV)))) {
  cat(sprintf("SV%d ~ age: R²=%.3f | ~Sex: R²=%.3f | ~exp_names: R²=%.3f\n", i,
              summary(lm(SV[,i] ~ age_vec))$r.squared,
              summary(lm(SV[,i] ~ dm2$Sex))$r.squared,
              summary(lm(SV[,i] ~ dm2$exp_names))$r.squared))
}

# Regress out all SVs (no additional removeBatchEffect for batch/Sex, because the unsupervised SVA with mod=mod0=~1
# itself already discovers batch/Sex-related structure and folds it into the SVs, so removing it again is unnecessary)
design_sv <- model.matrix(~ SV)
fit <- lmFit(logcpm, design_sv)
logcpm_resid_sva <- residuals(fit, logcpm)

cat("\n=== PCA after SVA correction: variance explained by the first 5 principal components + association with known covariates ===\n")
pca <- prcomp(t(logcpm_resid_sva), center = TRUE, scale. = FALSE)
var_explained <- (pca$sdev^2) / sum(pca$sdev^2)
for (i in 1:5) {
  cat(sprintf("PC%d: %.1f%% variance, ~age R²=%.3f, ~Sex R²=%.3f, ~exp_names R²=%.3f\n",
              i, 100 * var_explained[i],
              summary(lm(pca$x[,i] ~ age_vec))$r.squared,
              summary(lm(pca$x[,i] ~ dm2$Sex))$r.squared,
              summary(lm(pca$x[,i] ~ dm2$exp_names))$r.squared))
}

# Redo the "real vs negative control" comparison with the SVA-corrected residuals (cDC2 only; the lncRNA list after detection-rate filtering
# is reused directly from the results already computed by script 03, avoiding duplicate computation)
gl <- readRDS(file.path(PROJECT_ROOT, "corre_test/results/clean_residuals/cDC2_gene_lists.rds"))
mrna_genes <- intersect(gl$mrna_genes, rownames(logcpm_resid_sva))
lncrna_genes <- intersect(gl$lncrna_genes, rownames(logcpm_resid_sva))
cat(sprintf("\nmRNA background pool=%d, lncRNA targets=%d (intersection still in the gene lists after SVA correction)\n", length(mrna_genes), length(lncrna_genes)))

rank_scale <- function(mat) { r <- apply(mat, 2, rank); s <- scale(r); s[is.na(s)] <- 0; s }
spearman_matrix <- function(Xs, Ys, n) crossprod(Xs, Ys) / (n - 1)

run_one <- function(resid_mat, target_genes, bg_genes, n_perm) {
  X <- t(resid_mat[bg_genes, , drop = FALSE]); Y <- t(resid_mat[target_genes, , drop = FALSE])
  n <- nrow(X); Xs <- rank_scale(X); Ys <- rank_scale(Y)
  R_obs <- spearman_matrix(Xs, Ys, n)
  best_idx <- apply(R_obs, 2, function(col) which.max(abs(col)))
  best_r <- R_obs[cbind(best_idx, seq_along(best_idx))]
  perm_maxr <- matrix(NA_real_, nrow = n_perm, ncol = ncol(Ys))
  for (p in seq_len(n_perm)) {
    perm_idx <- sample(n)
    Rp <- spearman_matrix(Xs, Ys[perm_idx, , drop = FALSE], n)
    perm_maxr[p, ] <- apply(abs(Rp), 2, max)
  }
  emp_p <- vapply(seq_along(best_r), function(i) (1 + sum(perm_maxr[, i] >= abs(best_r[i]))) / (n_perm + 1), numeric(1))
  fdr <- p.adjust(emp_p, method = "BH")
  list(fdr = fdr, abs_r = abs(as.numeric(best_r)))
}

cat("\n=== After SVA correction: real analysis vs negative control ===\n")
res_real <- run_one(logcpm_resid_sva, lncrna_genes, mrna_genes, N_PERM)
fake_target <- sample(mrna_genes, length(lncrna_genes))
bg_neg <- setdiff(mrna_genes, fake_target)
res_neg <- run_one(logcpm_resid_sva, fake_target, bg_neg, N_PERM)

cat(sprintf("Real analysis: FDR<0.05 fraction=%.1f%%(%d/%d), best|r| median=%.3f\n",
            100 * mean(res_real$fdr < 0.05), sum(res_real$fdr < 0.05), length(res_real$fdr), median(res_real$abs_r)))
cat(sprintf("Negative control: FDR<0.05 fraction=%.1f%%(%d/%d), best|r| median=%.3f\n",
            100 * mean(res_neg$fdr < 0.05), sum(res_neg$fdr < 0.05), length(res_neg$fdr), median(res_neg$abs_r)))
cat(sprintf("\nReference: the cDC2 real/negative-control values before SVA correction (script 02 simple batch+Sex removal version) are in the formal results of script 04\n"))
cat("\nDone.\n")
sink()
