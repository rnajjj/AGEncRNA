# Step 3: extend the preprocessing validated in script 02 (do not protect age; directly remove batch+Sex as a whole) to all
# eligible analysis units, producing "clean residual matrices" as the common basis for the later single-gene correlation (script 04) and multi-gene group analyses
# (pathway scoring/WGCNA/Elastic Net, script 05 onward), avoiding duplicated preprocessing in the two lines of work and
# inconsistent definitions.
#
# Workflow (identical for every unit):
# 1. Donor filtering: gender known + n_cells>=20 (following the convention of script 31 in rerun/09_aging_ncRNA)
# 2. filterByExpr uses design=~Sex+exp_names to decide whether gene expression is high enough to retain (no longer includes an age term,
# because age is not modeled separately downstream)
# 3. TMM normalization + logCPM
# 4. removeBatchEffect(batch=exp_names, batch2=Sex), **without passing design** -- script 02 has verified
#    that this simple version also removes the age-dominated global confounding (PC1 variance down from 51.8% to 15.0%), with no need to
#    separately protect/estimate age
# 5. mRNA/lncRNA gene lists: reuse the "dual-annotation symbol removal" logic already fixed in script 31 v2 of rerun/09_aging_ncRNA
#    (when the same gene symbol belongs to both the protein_coding and lncRNA biotypes, it is removed from the lncRNA
#    target set to avoid autocorrelation contamination)
# 6. **New**: filter lncRNAs by detection rate -- require raw count>0 in >50% of eligible donors to retain,
#    to avoid zero inflation distorting the Spearman correlation coefficients through many tied values (ties) (this step was never done before).
#    mRNA is not filtered this way (protein_coding genes generally have high detection rates, and the filterByExpr CPM threshold
#    already serves as basic filtering).
#
# Outputs (one per unit):
#   results/clean_residuals/<unit>_residuals.rds  (gene x donor residual matrix, containing both mRNA and lncRNA)
#   results/clean_residuals/<unit>_gene_lists.rds (two vectors: mrna_genes, lncrna_genes)
# Summary table: results/clean_residuals_summary.csv

# Data root (original workspace with the rds files and results/) is set by the AGENCRNA_ROOT environment variable; see configs/paths.example.env
PROJECT_ROOT <- Sys.getenv("AGENCRNA_ROOT")
if (!nzchar(PROJECT_ROOT)) stop("Please set the AGENCRNA_ROOT environment variable first")

suppressPackageStartupMessages({
  library(edgeR)
  library(limma)
})

MIN_CELLS_PER_DONOR <- 20
MIN_DONORS_PER_UNIT <- 15
LNCRNA_DETECTION_RATE_MIN <- 0.5

annot_dir <- file.path(PROJECT_ROOT, "rerun/09_aging_ncRNA/results/ncRNA_annotation")
annot <- read.csv(file.path(annot_dir, "gene_biotype_annotation_full.csv"))

LNCRNA_BIOTYPES <- c("lincRNA", "antisense", "processed_transcript", "sense_intronic",
                      "sense_overlapping", "3prime_overlapping_ncRNA",
                      "bidirectional_promoter_lncRNA", "macro_lncRNA", "non_coding")
lncrna_genes_raw <- unique(annot$query_gene[annot$gene_biotype %in% LNCRNA_BIOTYPES])
protein_coding_genes_raw <- unique(annot$query_gene[annot$gene_biotype == "protein_coding"])

# Dual-annotation symbol removal (following the fix logic validated in script 31 v2)
ambiguous_symbols <- intersect(protein_coding_genes_raw, lncrna_genes_raw)
lncrna_genes_clean <- setdiff(lncrna_genes_raw, ambiguous_symbols)
cat(sprintf("lncRNA target set: %d genome-wide annotated, %d dual-annotation symbols removed, %d remaining\n\n",
            length(lncrna_genes_raw), length(ambiguous_symbols), length(lncrna_genes_clean)))

sexchr <- read.csv(file.path(annot_dir, "sex_chromosome_genes.csv"))
chrY_genes <- unique(sexchr$gene_name[sexchr$seqnames == "Y"])
SEX_MARKER_EXCLUDE <- unique(c("XIST", chrY_genes))
protein_coding_genes_clean <- setdiff(protein_coding_genes_raw, SEX_MARKER_EXCLUDE)
cat(sprintf("mRNA background pool: %d protein_coding, %d sex-marker genes removed, %d remaining\n\n",
            length(protein_coding_genes_raw), length(protein_coding_genes_raw) - length(protein_coding_genes_clean),
            length(protein_coding_genes_clean)))

raw <- readRDS(file.path(PROJECT_ROOT, "rerun/09_aging_ncRNA/results/pseudobulk/pseudobulk_all.rds"))
pseudobulk_list <- raw$pseudobulk
donor_meta_list <- raw$donor_meta

EXCLUDE_UNITS <- c("Low_confidence_pending_review",
                    "Low_confidence_NK_leaning_pending_review",
                    "Mixed_CD4CD8_cytotoxic_pending_review")
units <- setdiff(names(pseudobulk_list), EXCLUDE_UNITS)

out_dir <- file.path(PROJECT_ROOT, "corre_test/results/clean_residuals")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

summary_rows <- list()

for (u in units) {
  dm <- donor_meta_list[[u]]
  keep <- dm$gender %in% c("F", "M") & dm$n_cells >= MIN_CELLS_PER_DONOR
  dm2 <- dm[keep, ]
  if (nrow(dm2) < MIN_DONORS_PER_UNIT) {
    cat(sprintf("[skipped] %s: only %d eligible donors (< threshold %d)\n", u, nrow(dm2), MIN_DONORS_PER_UNIT))
    next
  }
  dm2$Sex <- factor(dm2$gender, levels = c("F", "M"))
  dm2$exp_names <- factor(dm2$exp_names)

  pb2_raw <- pseudobulk_list[[u]][, dm2$personid, drop = FALSE]

  y <- DGEList(counts = pb2_raw, samples = dm2)
  design_filt <- model.matrix(~ Sex + exp_names, data = dm2)
  keep_genes <- filterByExpr(y, design = design_filt)
  y <- y[keep_genes, , keep.lib.sizes = FALSE]
  y <- calcNormFactors(y, method = "TMM")
  logcpm <- cpm(y, log = TRUE)

  # Key step: do not pass design; directly remove batch+Sex as a whole (validated in script 02)
  logcpm_resid <- removeBatchEffect(logcpm, batch = dm2$exp_names, batch2 = dm2$Sex)

  mrna_genes <- intersect(rownames(logcpm_resid), protein_coding_genes_clean)
  lncrna_genes_pre_detect <- intersect(rownames(logcpm_resid), lncrna_genes_clean)

  # lncRNA detection-rate filter: compute the detection rate from the raw counts (rows corresponding to the post-filter gene subset)
  raw_counts_kept <- pb2_raw[rownames(logcpm_resid), , drop = FALSE]
  detect_rate <- rowMeans(raw_counts_kept[lncrna_genes_pre_detect, , drop = FALSE] > 0)
  lncrna_genes_final <- lncrna_genes_pre_detect[detect_rate >= LNCRNA_DETECTION_RATE_MIN]

  if (length(mrna_genes) < 50 || length(lncrna_genes_final) < 5) {
    cat(sprintf("[skipped] %s: mRNA=%d, lncRNA (after detection-rate filter)=%d, too small to analyze\n",
                u, length(mrna_genes), length(lncrna_genes_final)))
    next
  }

  unit_tag <- gsub("[^A-Za-z0-9]+", "_", u)
  saveRDS(logcpm_resid, file.path(out_dir, paste0(unit_tag, "_residuals.rds")))
  saveRDS(list(mrna_genes = mrna_genes, lncrna_genes = lncrna_genes_final,
               lncrna_genes_pre_detect_filter = lncrna_genes_pre_detect,
               donor_meta = dm2),
          file.path(out_dir, paste0(unit_tag, "_gene_lists.rds")))

  cat(sprintf("[done] %s: n_donors=%d, mRNA=%d, lncRNA before filter=%d, after detection rate>=%.0f%% filter=%d (%.1f%% retained)\n",
              u, nrow(dm2), length(mrna_genes), length(lncrna_genes_pre_detect),
              100 * LNCRNA_DETECTION_RATE_MIN, length(lncrna_genes_final),
              100 * length(lncrna_genes_final) / length(lncrna_genes_pre_detect)))

  summary_rows[[u]] <- data.frame(
    analysis_unit = u, n_donors = nrow(dm2), n_mRNA = length(mrna_genes),
    n_lncRNA_pre_detect_filter = length(lncrna_genes_pre_detect),
    n_lncRNA_final = length(lncrna_genes_final),
    pct_lncRNA_retained = round(100 * length(lncrna_genes_final) / length(lncrna_genes_pre_detect), 1)
  )
}

summary_tbl <- do.call(rbind, summary_rows)
write.csv(summary_tbl, file.path(PROJECT_ROOT, "corre_test/results/clean_residuals_summary.csv"), row.names = FALSE)

cat("\n=== Summary ===\n")
print(summary_tbl, row.names = FALSE)
cat("\nSaved to:", out_dir, "\nDone.\n")
