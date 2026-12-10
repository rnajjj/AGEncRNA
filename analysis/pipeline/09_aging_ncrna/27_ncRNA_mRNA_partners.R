# Stage 8 ncRNA-focused analysis, step 3(a): extract co-expressed mRNA partner genes for candidate ncRNAs.
# Candidate ncRNAs = ncRNAs with FDR<0.25 in script 26 (FDR recomputed within the ncRNA subset), labeled in two tiers by FDR:
#   High-confidence candidates (high_confidence): FDR<0.05
#   Exploratory candidates (exploratory): 0.05<=FDR<0.25
# Background mRNA genes = genes with gene_biotype=="protein_coding" in the biotype annotation of script 25,
#   and they must be genes actually retained by edgeR filterByExpr in that analysis unit and used in the batch fixed-effect model fit.
# Batch correction: in this dataset batch (exp_names) vs age has R²=0.956, a global confounder;
#   computing ncRNA-mRNA correlations directly on raw logCPM risks reintroducing "batch-driven spurious correlation" (the same pitfall as in the
#   baseline model at the start of this stage). Here limma::removeBatchEffect() removes the batch effect from logCPM by
#   exp_names, and Spearman correlation is then computed on the residuals (same batch variable in the design as the batch fixed-effect
#   model of script 19, keeping the method consistent).
# **Sex is also regressed out** (1st fix on 2026-09-01): the age-association model of script 19 includes Sex as a covariate,
#   if only batch is removed and sex is not, the "partner genes" of sex-marker ncRNAs such as XIST would be heavily polluted by
#   Y-chromosome genes (correlation with sex close to -1) instead of reflecting true age-related co-expression.
#   Use removeBatchEffect(batch=exp_names, batch2=Sex) to keep the covariate set consistent with script 19.
# **Exclude sex-chromosome genes** (2nd fix on 2026-09-01; the 1st fix was not enough): validation found that
#   removeBatchEffect(batch2=Sex) alone, which regresses out the sex mean, cannot remove the strong correlation between XIST and Y-chromosome genes
#   (the residual correlation is still -0.87~-0.96), because the expression of XIST/Y-chromosome genes is almost a
#   deterministic (nearly binary) function of sex; the weak residual variation within groups (within the same sex) still shares the same technical/measurement noise structure,
#   and linear mean removal is not enough to break this near-deterministic relationship. Instead, XIST and chrY genes are now removed directly from the mRNA background pool
#   (determined using the seqnames information of EnsDb.Hsapiens.v86, see results/ncRNA_annotation/
#   sex_chromosome_genes.csv), so that no candidate ncRNA's "partner genes" include such sex-marker genes,
#   rather than relying on residualization to "dilute" them. The remaining chrX genes (about 2399, most without significant sex-differential expression) are not removed,
#   to avoid over-removing real biological signal.
# **Fix missing design argument** (3rd fix on 2026-09-01, found in external expert review): removeBatchEffect()
#   when the design argument is not passed it defaults to design=matrix(1,ncol(x),1) (intercept only), equivalent to assuming batch/batch2 are orthogonal to
#   all other variables. In this dataset R²=0.956 for age~batch, so this assumption is severely violated; omitting design causes
#   the batch-effect estimate to also absorb the age variation collinear with batch. The PCA diagnostic in script 30 confirmed: without design,
#   the cumulative age_c R² of the first 5 PCs of the residual matrix drops to 0.003~0.046 (lower than the 0.26~0.72 of raw logCPM), and the age signal
#   is essentially wiped out; after passing design=model.matrix(~age_c) to protect the age signal, the cumulative R² recovers to 0.90~1.00.
#   Now changed to removeBatchEffect(batch=exp_names, batch2=Sex, design=model.matrix(~age_c)).
#   Note: this only fixes the code bug of "age signal wrongly removed during residualization"; it cannot, and does not try to, resolve the
#   design-level confounding of age~batch itself (this limitation is inherent to the data and is the same as that faced by script 19 with the batch fixed-effect model).
# Correlation: Spearman (rank-based, no linearity/normality assumed), computed within the same analysis unit (cell type),
#   not pooled across cell types.
# Partner genes: for each candidate ncRNA, always take the Top 200 mRNA genes with the largest |r| (user-confirmed parameter).
# Permutation test (added 2026-09-01, suggested by an external expert): for each candidate ncRNA, shuffle its sample (donor) labels
#   N_PERM times, recompute the Top200 |r| cutoff each time to get a null distribution; empirical p = proportion of null cutoffs >= observed cutoff
#   to judge whether the Top200 partner genes of the candidate ncRNA differ from pure noise.

# Data root (original workspace with the rds files and results/) is set by the AGENCRNA_ROOT environment variable; see configs/paths.example.env
PROJECT_ROOT <- Sys.getenv("AGENCRNA_ROOT")
if (!nzchar(PROJECT_ROOT)) stop("Please set the AGENCRNA_ROOT environment variable first")

suppressPackageStartupMessages({
  library(edgeR)
  library(limma)
  library(dplyr)
})

MIN_CELLS_PER_DONOR <- 20
FDR_EXPLORATORY <- 0.25
FDR_HIGH_CONFIDENCE <- 0.05
TOP_N_PARTNERS <- 200
N_PERM <- 1000
set.seed(20260901)

annot <- read.csv(file.path(PROJECT_ROOT, "rerun/09_aging_ncRNA/results/ncRNA_annotation/gene_biotype_annotation_full.csv"))
protein_coding_genes <- unique(annot$query_gene[annot$gene_biotype == "protein_coding"])

sexchr <- read.csv(file.path(PROJECT_ROOT, "rerun/09_aging_ncRNA/results/ncRNA_annotation/sex_chromosome_genes.csv"))
chrY_genes <- unique(sexchr$gene_name[sexchr$seqnames == "Y"])
SEX_MARKER_EXCLUDE <- unique(c("XIST", chrY_genes))
n_before_exclude <- length(protein_coding_genes)
protein_coding_genes <- setdiff(protein_coding_genes, SEX_MARKER_EXCLUDE)
cat("mRNA background pool: sex-marker genes removed (XIST+chrY):", n_before_exclude - length(protein_coding_genes), "genes\n")
cat("protein_coding gene count (mRNA background pool, after removal):", length(protein_coding_genes), "\n\n")

raw <- readRDS(file.path(PROJECT_ROOT, "rerun/09_aging_ncRNA/results/pseudobulk/pseudobulk_all.rds"))
pseudobulk_list <- raw$pseudobulk
donor_meta_list <- raw$donor_meta

subset_dir <- file.path(PROJECT_ROOT, "rerun/09_aging_ncRNA/results/ncRNA_subset_DE")
out_dir <- file.path(PROJECT_ROOT, "rerun/09_aging_ncRNA/results/ncRNA_mRNA_partners")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

units <- names(pseudobulk_list)
master_rows <- list()

for (u in units) {
  unit_tag <- gsub("[^A-Za-z0-9]+", "_", u)
  subset_f <- file.path(subset_dir, paste0(unit_tag, "_ncRNA_subset_results.csv"))
  if (!file.exists(subset_f)) next

  sub <- read.csv(subset_f)
  cand <- sub[sub$FDR_ncRNA_subset < FDR_EXPLORATORY, ]
  if (nrow(cand) == 0) next
  cand$tier <- ifelse(cand$FDR_ncRNA_subset < FDR_HIGH_CONFIDENCE, "high_confidence", "exploratory")

  pb <- pseudobulk_list[[u]]
  dm <- donor_meta_list[[u]]
  keep <- dm$gender %in% c("F", "M") & dm$n_cells >= MIN_CELLS_PER_DONOR
  dm2 <- dm[keep, ]
  dm2$Sex <- factor(dm2$gender, levels = c("F", "M"))
  dm2$age_c <- dm2$age - mean(dm2$age)
  dm2$exp_names <- factor(dm2$exp_names)
  pb2 <- pb[, dm2$personid, drop = FALSE]

  y <- DGEList(counts = pb2, samples = dm2)
  design <- model.matrix(~ age_c + Sex + exp_names, data = dm2)
  keep_genes <- filterByExpr(y, design = design)
  y <- y[keep_genes, , keep.lib.sizes = FALSE]
  y <- calcNormFactors(y, method = "TMM")
  logcpm <- cpm(y, log = TRUE)

  design_age <- model.matrix(~ age_c, data = dm2)
  logcpm_resid <- removeBatchEffect(logcpm, batch = dm2$exp_names, batch2 = dm2$Sex, design = design_age)

  mrna_bg <- intersect(rownames(logcpm_resid), protein_coding_genes)
  cand_in_data <- cand[cand$gene %in% rownames(logcpm_resid), ]

  if (nrow(cand_in_data) == 0 || length(mrna_bg) == 0) {
    cat(sprintf("[skipped] %s: candidate ncRNA or mRNA background pool is empty in the filtered expression matrix\n", u))
    next
  }

  X <- t(logcpm_resid[mrna_bg, , drop = FALSE])  # donor x mRNA gene

  unit_partner_rows <- list()
  for (i in seq_len(nrow(cand_in_data))) {
    g <- cand_in_data$gene[i]
    y_vec <- as.numeric(logcpm_resid[g, ])
    r_vec <- as.numeric(cor(X, y_vec, method = "spearman", use = "pairwise.complete.obs"))
    names(r_vec) <- mrna_bg
    r_vec <- r_vec[!is.na(r_vec)]
    ord <- order(-abs(r_vec))
    top_n <- min(TOP_N_PARTNERS, length(r_vec))
    top <- r_vec[ord][seq_len(top_n)]
    observed_cutoff <- abs(top[top_n])

    null_cutoff <- replicate(N_PERM, {
      y_perm <- sample(y_vec)
      r_perm <- as.numeric(cor(X, y_perm, method = "spearman", use = "pairwise.complete.obs"))
      r_perm <- r_perm[!is.na(r_perm)]
      sort(abs(r_perm), decreasing = TRUE)[top_n]
    })
    perm_p <- mean(null_cutoff >= observed_cutoff)

    unit_partner_rows[[g]] <- data.frame(
      analysis_unit = u, ncRNA_gene = g, tier = cand_in_data$tier[i],
      FDR_ncRNA_subset = cand_in_data$FDR_ncRNA_subset[i],
      mRNA_gene = names(top), spearman_r = as.numeric(top),
      rank = seq_len(top_n), observed_top200_cutoff = observed_cutoff,
      null_median_cutoff = median(null_cutoff), perm_p = perm_p
    )
  }
  unit_partner_tbl <- do.call(rbind, unit_partner_rows)
  write.csv(unit_partner_tbl, file.path(out_dir, paste0(unit_tag, "_partners_top", TOP_N_PARTNERS, ".csv")), row.names = FALSE)

  cat(sprintf("[done] %s: candidate ncRNAs=%d (high-confidence %d/exploratory %d), mRNA background pool=%d, Top%d partner genes extracted per candidate\n",
              u, nrow(cand_in_data), sum(cand_in_data$tier == "high_confidence"),
              sum(cand_in_data$tier == "exploratory"), length(mrna_bg), TOP_N_PARTNERS))

  master_rows[[u]] <- data.frame(
    analysis_unit = u, n_donors = nrow(dm2), n_candidate_ncRNA = nrow(cand_in_data),
    n_high_confidence = sum(cand_in_data$tier == "high_confidence"),
    n_exploratory = sum(cand_in_data$tier == "exploratory"),
    n_mRNA_background = length(mrna_bg)
  )
}

master_tbl <- do.call(rbind, master_rows)
write.csv(master_tbl, file.path(out_dir, "candidate_ncRNA_master_summary.csv"), row.names = FALSE)

# Summarize the permutation test results of each candidate ncRNA in a separate table (deduplicated, one row per candidate)
all_partner_files <- list.files(out_dir, pattern = paste0("_partners_top", TOP_N_PARTNERS, "\\.csv$"), full.names = TRUE)
perm_summary <- do.call(rbind, lapply(all_partner_files, function(f) {
  d <- read.csv(f)
  agg <- unique(d[, c("analysis_unit", "ncRNA_gene", "tier", "FDR_ncRNA_subset", "observed_top200_cutoff", "null_median_cutoff", "perm_p")])
  agg
}))
perm_summary <- perm_summary[order(perm_summary$perm_p), ]
write.csv(perm_summary, file.path(out_dir, "candidate_ncRNA_permutation_summary.csv"), row.names = FALSE)

cat("\n=== Summary of candidate ncRNAs and partner gene extraction ===\n")
print(master_tbl, row.names = FALSE)
cat("\n=== Permutation test results (top 20, sorted by perm_p; smaller means Top200 is less like pure noise) ===\n")
print(head(perm_summary, 20), row.names = FALSE)
cat("\nperm_p<0.05 candidate ncRNA count:", sum(perm_summary$perm_p < 0.05), "/", nrow(perm_summary), "\n")
cat("Done.\n")
