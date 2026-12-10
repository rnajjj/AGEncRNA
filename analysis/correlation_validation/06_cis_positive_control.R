# MVP plan, steps 0/1 (run together): cis positive control + an honest expression-matched negative control.
#
# Background: single-gene trans analysis (script 04) showed that the real analysis and the negative control are almost indistinguishable; after an expert-suggested investigation it
# was concluded that: (1) the null distribution of the permutation test is itself contaminated by "donor-level shared latent factors" and is not trustworthy; (2) the previous
# negative control (randomly drawing mRNAs as fake lncRNAs) did no expression matching, and the overall expression/detection rate of mRNAs is far higher than that of lncRNAs,
# so the control is inherently high and would create the false impression of "real < control".
#
# Purpose of this script: use cis relationships, whose candidate counts are naturally very small (mRNAs within ±1Mb upstream/downstream of an lncRNA), as a "health check",
# together with an honest expression-matched negative control (rather than a purely random control), to answer: with the current sample size, does this dataset
# have the power to detect any lncRNA-mRNA relationship at all?
# - If even cis shows no signal: the data at this sample size cannot answer this kind of question; report the limitation honestly
# - If cis shows signal: scenarios with strong prior relationships and few candidates can be detected, which provides a basis for the choice of methods in the later trans/pathway-level
#   analyses
#
# Methods:
# 1. Use EnsDb.Hsapiens.v86 to look up chromosomal positions (chr/start/end) of all genes
# 2. For each analysis unit and each lncRNA, find mRNA background genes on the same chromosome whose gene midpoint is within ±1Mb of the lncRNA midpoint
#    as cis candidates (expected to be single digits to a dozen, naturally far fewer than the thousands to tens of thousands in trans)
# 3. Expression-matched negative control: for each lncRNA, bin by quantiles of mean logCPM expression, and from mRNAs "with similar expression level
#    but not within the cis window" draw decoys equal in number to the cis candidates, as the trans control of that lncRNA
# 4. Because the number of candidates is already small (not a "pick the strongest one" winner's curse operation), switch to pairwise
#    Spearman correlation + theoretical p-values (cor.test), no longer needing the permutation test (the null distribution of the earlier permutation test itself
#    was contaminated; theoretical p-values are actually cleaner when candidates are few and there is no "pick the best"), with BH FDR
#    correction across all cis pairs
# 5. Compare: FDR<0.05 fraction / |r| distribution of cis candidates vs FDR<0.05 fraction / |r| distribution of expression-matched trans controls
#    (Wilcoxon test of whether the |r| distributions of the two groups differ significantly)

# Data root (original workspace with the rds files and results/) is set by the AGENCRNA_ROOT environment variable; see configs/paths.example.env
PROJECT_ROOT <- Sys.getenv("AGENCRNA_ROOT")
if (!nzchar(PROJECT_ROOT)) stop("Please set the AGENCRNA_ROOT environment variable first")

suppressPackageStartupMessages({
  library(EnsDb.Hsapiens.v86)
  library(edgeR)
  library(limma)
  library(dplyr)
})

set.seed(20260902)
CIS_WINDOW <- 1e6  # ±1Mb
N_EXPR_BINS <- 20
PROGRESS_FILE <- file.path(PROJECT_ROOT, "corre_test/logs/06_progress.txt")
write_progress <- function(msg) {
  cat(sprintf("[%s] %s\n", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), msg),
      file = PROGRESS_FILE, append = TRUE)
}
cat("", file = PROGRESS_FILE)
write_progress("Script started")

# 1. Gene coordinates
edb <- EnsDb.Hsapiens.v86
gr <- genes(edb, columns = c("gene_id", "gene_name"))
coord_df <- data.frame(
  gene_name = gr$gene_name, gene_id = gr$gene_id,
  chr = as.character(GenomicRanges::seqnames(gr)),
  start = GenomicRanges::start(gr), end = GenomicRanges::end(gr)
)
coord_df$mid <- (coord_df$start + coord_df$end) / 2
# When one symbol maps to multiple loci, the coordinates are themselves ambiguous; all are kept here, and matching treats it as "any locus falling in the window"
write_progress(sprintf("Gene coordinate lookup complete, %d records in total (including same-symbol multi-locus entries)", nrow(coord_df)))

res_dir <- file.path(PROJECT_ROOT, "corre_test/results/clean_residuals")
out_dir <- file.path(PROJECT_ROOT, "corre_test/results/cis_control")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

units_summary <- read.csv(file.path(PROJECT_ROOT, "corre_test/results/clean_residuals_summary.csv"))
units <- units_summary$analysis_unit

raw <- readRDS(file.path(PROJECT_ROOT, "rerun/09_aging_ncRNA/results/pseudobulk/pseudobulk_all.rds"))

master_rows <- list()

for (u_i in seq_along(units)) {
  u <- units[u_i]
  unit_tag <- gsub("[^A-Za-z0-9]+", "_", u)
  write_progress(sprintf("===== Starting unit %d/%d: %s =====", u_i, length(units), u))

  resid_mat <- readRDS(file.path(res_dir, paste0(unit_tag, "_residuals.rds")))
  gl <- readRDS(file.path(res_dir, paste0(unit_tag, "_gene_lists.rds")))
  mrna_genes <- gl$mrna_genes
  lncrna_genes <- gl$lncrna_genes
  dm2 <- gl$donor_meta

  # Recompute a version of mean logCPM (the filterByExpr output before the detection-rate filter did not keep the means; recomputed here in a lightweight way,
  # no permutation involved, so it is fast), used for expression-matched binning
  pb2 <- raw$pseudobulk[[u]][, dm2$personid, drop = FALSE]
  y <- DGEList(counts = pb2, samples = dm2)
  keep_g <- rownames(pb2) %in% rownames(resid_mat)
  y <- y[keep_g, , keep.lib.sizes = FALSE]
  y <- calcNormFactors(y, method = "TMM")
  mean_logcpm <- rowMeans(cpm(y, log = TRUE))

  mrna_expr <- mean_logcpm[mrna_genes]
  mrna_bin <- cut(rank(mrna_expr), breaks = N_EXPR_BINS, labels = FALSE)
  names(mrna_bin) <- mrna_genes

  cis_rows <- list()
  decoy_rows <- list()
  n_lncrna_with_cis <- 0

  for (g in lncrna_genes) {
    g_coord <- coord_df[coord_df$gene_name == g, ]
    if (nrow(g_coord) == 0) next

    cis_candidates <- character(0)
    for (k in seq_len(nrow(g_coord))) {
      same_chr <- coord_df$gene_name[coord_df$chr == g_coord$chr[k]]
      cand <- coord_df[coord_df$chr == g_coord$chr[k] &
                          abs(coord_df$mid - g_coord$mid[k]) <= CIS_WINDOW, "gene_name"]
      cis_candidates <- union(cis_candidates, cand)
    }
    cis_candidates <- intersect(cis_candidates, mrna_genes)
    cis_candidates <- setdiff(cis_candidates, g)
    if (length(cis_candidates) == 0) next
    n_lncrna_with_cis <- n_lncrna_with_cis + 1

    # Expression-matched decoys (revised version, 2026-09-02): the first version chose decoys by binning on the lncRNA's own expression,
    # which made decoys systematically biased toward low-expression/sparse mRNAs (because lncRNAs are generally less expressed than mRNAs), and sparse genes
    # tend to have inflated correlation coefficients among themselves because of many tied values (ties), regardless of whether the genes are close -- this would artificially
    # raise the decoy group and create the false impression of "decoy > cis" (the first-version results are void; see change_test.log).
    # Changed to find one expression-matched decoy separately for each cis candidate mRNA (instead of choosing by lncRNA expression),
    # ensuring the two groups compare "close vs randomly picked at the same expression level", removing expression level as a confounding dimension.
    decoy_set <- character(0)
    for (m in cis_candidates) {
      m_bin <- mrna_bin[m]
      pool <- setdiff(names(mrna_bin)[mrna_bin == m_bin], c(cis_candidates, decoy_set))
      if (length(pool) == 0) {
        pool <- setdiff(names(mrna_bin)[abs(mrna_bin - m_bin) <= 1], c(cis_candidates, decoy_set))
      }
      if (length(pool) == 0) next
      decoy_set <- c(decoy_set, sample(pool, 1))
    }
    if (length(decoy_set) < length(cis_candidates)) next  # in rare cases an equal number of decoys cannot be assembled; skip this lncRNA to keep the two groups' sample sizes strictly equal

    y_vec <- resid_mat[g, ]
    for (m in cis_candidates) {
      ct <- cor.test(y_vec, resid_mat[m, ], method = "spearman", exact = FALSE)
      cis_rows[[length(cis_rows) + 1]] <- data.frame(
        analysis_unit = u, lncRNA_gene = g, mRNA_gene = m,
        spearman_r = ct$estimate, p_value = ct$p.value, relation = "cis"
      )
    }
    for (m in decoy_set) {
      ct <- cor.test(y_vec, resid_mat[m, ], method = "spearman", exact = FALSE)
      decoy_rows[[length(decoy_rows) + 1]] <- data.frame(
        analysis_unit = u, lncRNA_gene = g, mRNA_gene = m,
        spearman_r = ct$estimate, p_value = ct$p.value, relation = "expr_matched_decoy"
      )
    }
  }

  if (length(cis_rows) == 0) {
    write_progress(sprintf("%s: no lncRNA found cis candidates, skipping", u))
    next
  }

  cis_tbl <- do.call(rbind, cis_rows)
  decoy_tbl <- do.call(rbind, decoy_rows)
  cis_tbl$FDR <- p.adjust(cis_tbl$p_value, method = "BH")
  decoy_tbl$FDR <- p.adjust(decoy_tbl$p_value, method = "BH")

  combined <- rbind(cis_tbl, decoy_tbl)
  write.csv(combined, file.path(out_dir, paste0(unit_tag, "_cis_vs_decoy.csv")), row.names = FALSE)

  wilcox_p <- tryCatch(
    wilcox.test(abs(cis_tbl$spearman_r), abs(decoy_tbl$spearman_r))$p.value,
    error = function(e) NA
  )

  n_fdr_cis <- sum(cis_tbl$FDR < 0.05)
  n_fdr_decoy <- sum(decoy_tbl$FDR < 0.05)

  write_progress(sprintf("===== Finished unit %d/%d: %s | %d lncRNAs with cis candidates, cis pairs=%d(FDR<0.05=%d, %.1f%%, median |r|=%.3f) | decoy pairs=%d(FDR<0.05=%d, %.1f%%, median |r|=%.3f) | Wilcoxon p=%.2e =====",
                          u_i, length(units), u, n_lncrna_with_cis,
                          nrow(cis_tbl), n_fdr_cis, 100 * n_fdr_cis / nrow(cis_tbl), median(abs(cis_tbl$spearman_r)),
                          nrow(decoy_tbl), n_fdr_decoy, 100 * n_fdr_decoy / nrow(decoy_tbl), median(abs(decoy_tbl$spearman_r)),
                          wilcox_p))

  master_rows[[u]] <- data.frame(
    analysis_unit = u, n_lncRNA_with_cis = n_lncrna_with_cis,
    n_cis_pairs = nrow(cis_tbl), cis_pct_FDR_lt_0.05 = round(100 * n_fdr_cis / nrow(cis_tbl), 2),
    cis_median_abs_r = round(median(abs(cis_tbl$spearman_r)), 3),
    n_decoy_pairs = nrow(decoy_tbl), decoy_pct_FDR_lt_0.05 = round(100 * n_fdr_decoy / nrow(decoy_tbl), 2),
    decoy_median_abs_r = round(median(abs(decoy_tbl$spearman_r)), 3),
    wilcox_p_cis_vs_decoy = wilcox_p
  )
}

master_tbl <- do.call(rbind, master_rows)
write.csv(master_tbl, file.path(out_dir, "master_summary_cis_vs_decoy.csv"), row.names = FALSE)
write_progress("All done")

summary_txt <- file.path(out_dir, "master_summary_readable.txt")
sink(summary_txt, split = TRUE)
cat("=== cis positive control vs expression-matched negative control summary ===\n")
print(master_tbl, row.names = FALSE)
cat("\nDone.\n")
sink()
