# Step 11 (Task 2/D): the same logic as Task 1, moved to the cell-type level -- if the intermediate variable of "ribosomal capacity"
# is at work, cell types with more active translation (e.g. plasma cells, secretory cells that synthesize large amounts of antibody)
# should show stronger association, and quiet cell types (e.g. naive cells) should show weaker association.
#
# Definition of translation activity: for each analysis unit (cell type), take the member genes of the GOBP_CYTOPLASMIC_TRANSLATION gene set
# (the same reference set as Task 1, keeping definitions consistent) in the mRNA background pool, and take the mean
# logCPM across donors (no z-score, since what is compared here is the absolute expression level difference between units, not the within-unit
# relative variation across donors), as the proxy of translation activity for that cell type.
#
# Association strength: reuse real_lncRNA_pathway.csv of script 07; for the 9 target lncRNAs within each unit
# take the median |spearman_r|, giving one "association strength" value per unit.
#
# Test: Spearman correlation of translation activity (n=11 units) vs association strength (n=11 units).
# Explicit limitation: only 11 data points, so statistical power is very low; this step can most likely only serve as supporting evidence of a trend
# and cannot support a conclusion on its own.

# Data root (original workspace with the rds files and results/) is set by the AGENCRNA_ROOT environment variable; see configs/paths.example.env
PROJECT_ROOT <- Sys.getenv("AGENCRNA_ROOT")
if (!nzchar(PROJECT_ROOT)) stop("Please set the AGENCRNA_ROOT environment variable first")

suppressPackageStartupMessages({
  library(msigdbr)
  library(edgeR)
  library(dplyr)
})

TARGET_LNCRNA <- c("ZFAS1", "SNHG6", "SNHG7", "DANCR", "GAS5", "NEAT1",
                    "SNHG3", "SNHG5", "SNHG12")
TRANSLATION_REF_GS <- "GOBP_CYTOPLASMIC_TRANSLATION"

PROGRESS_FILE <- file.path(PROJECT_ROOT, "corre_test/logs/11_progress.txt")
write_progress <- function(msg) {
  cat(sprintf("[%s] %s\n", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), msg),
      file = PROGRESS_FILE, append = TRUE)
}
cat("", file = PROGRESS_FILE)
write_progress("Script started")

gobp <- msigdbr(species = "Homo sapiens", collection = "C5", subcollection = "GO:BP")
translation_genes <- unique(gobp$gene_symbol[gobp$gs_name == TRANSLATION_REF_GS])
write_progress(sprintf("Translation reference gene set: %d genes", length(translation_genes)))

res_dir <- file.path(PROJECT_ROOT, "corre_test/results/clean_residuals")
out_dir <- file.path(PROJECT_ROOT, "corre_test/results/pathway_correlation")
units_summary <- read.csv(file.path(PROJECT_ROOT, "corre_test/results/clean_residuals_summary.csv"))
units <- units_summary$analysis_unit

raw <- readRDS(file.path(PROJECT_ROOT, "rerun/09_aging_ncRNA/results/pseudobulk/pseudobulk_all.rds"))

# 1. Translation activity per unit (absolute logCPM level, using TMM-normalized logCPM, consistent with script 06)
translation_activity <- list()
for (u in units) {
  unit_tag <- gsub("[^A-Za-z0-9]+", "_", u)
  gl <- readRDS(file.path(res_dir, paste0(unit_tag, "_gene_lists.rds")))
  dm2 <- gl$donor_meta
  mrna_genes <- gl$mrna_genes

  pb2 <- raw$pseudobulk[[u]][, dm2$personid, drop = FALSE]
  y <- DGEList(counts = pb2, samples = dm2)
  keep_g <- rownames(pb2) %in% mrna_genes
  y <- y[keep_g, , keep.lib.sizes = FALSE]
  y <- calcNormFactors(y, method = "TMM")
  logcpm <- cpm(y, log = TRUE)

  genes_here <- intersect(translation_genes, rownames(logcpm))
  activity_per_donor <- colMeans(logcpm[genes_here, , drop = FALSE])
  translation_activity[[u]] <- data.frame(
    analysis_unit = u, n_translation_genes = length(genes_here),
    mean_translation_logcpm = mean(activity_per_donor)
  )
  write_progress(sprintf("%s: translation activity=%.3f (n=%d translation genes, %d donors)",
                          u, mean(activity_per_donor), length(genes_here), ncol(logcpm)))
}
activity_tbl <- do.call(rbind, translation_activity)

# 2. Association strength per unit (median |r| of the 9 target lncRNAs)
pathway_dir <- file.path(PROJECT_ROOT, "corre_test/results/pathway_correlation")
real_files <- list.files(pathway_dir, pattern = "_real_lncRNA_pathway\\.csv$", full.names = TRUE)
target_rows <- list()
for (f in real_files) {
  df <- read.csv(f)
  df_sub <- df[df$lncRNA_gene %in% TARGET_LNCRNA, ]
  if (nrow(df_sub) > 0) target_rows[[f]] <- df_sub
}
all_target <- do.call(rbind, target_rows)

assoc_tbl <- all_target %>%
  group_by(analysis_unit) %>%
  summarise(median_abs_r = median(abs(spearman_r)), n_tests = n(), .groups = "drop")

merged <- merge(activity_tbl, assoc_tbl, by = "analysis_unit")
merged <- merged[order(-merged$mean_translation_logcpm), ]
write.csv(merged, file.path(out_dir, "translation_activity_celltype_check_data.csv"), row.names = FALSE)

# 3. Overall test (n=11 units)
ct_overall <- cor.test(merged$mean_translation_logcpm, merged$median_abs_r,
                        method = "spearman", exact = FALSE)
write_progress(sprintf("Overall test: rho=%.3f, p=%.4f", unname(ct_overall$estimate), ct_overall$p.value))

# 4. Descriptive version per lncRNA (n=11 per gene, trend reference only; not to be interpreted with multiple-testing correction)
per_gene_rows <- list()
for (g in TARGET_LNCRNA) {
  sub <- all_target[all_target$lncRNA_gene == g, ] %>%
    group_by(analysis_unit) %>%
    summarise(median_abs_r = median(abs(spearman_r)), .groups = "drop")
  sub_merged <- merge(activity_tbl[, c("analysis_unit", "mean_translation_logcpm")], sub, by = "analysis_unit")
  if (nrow(sub_merged) < 5) next
  ct_g <- cor.test(sub_merged$mean_translation_logcpm, sub_merged$median_abs_r,
                    method = "spearman", exact = FALSE)
  per_gene_rows[[g]] <- data.frame(lncRNA_gene = g, n_units = nrow(sub_merged),
                                    spearman_rho = unname(ct_g$estimate), p_value = ct_g$p.value)
}
per_gene_tbl <- do.call(rbind, per_gene_rows)
per_gene_tbl <- per_gene_tbl[order(-per_gene_tbl$spearman_rho), ]
write.csv(per_gene_tbl, file.path(out_dir, "translation_activity_celltype_per_gene.csv"), row.names = FALSE)

write_progress("All done")

summary_txt <- file.path(out_dir, "translation_activity_celltype_summary_readable.txt")
sink(summary_txt, split = TRUE)
cat("=== Cell-type translation activity vs association strength ===\n\n")
cat("Per-unit data (sorted by translation activity, descending):\n")
print(merged, row.names = FALSE)
cat(sprintf("\nOverall Spearman: rho=%.3f, p=%.4f (n=%d cell types)\n",
            unname(ct_overall$estimate), ct_overall$p.value, nrow(merged)))
cat("\nPer-lncRNA descriptive results (n=11, trend reference only):\n")
print(per_gene_tbl, row.names = FALSE)
cat("\nDone.\n")
sink()
