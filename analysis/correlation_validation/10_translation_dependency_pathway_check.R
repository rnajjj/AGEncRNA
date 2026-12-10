# Step 10 (Task 1/A): if the "broad significance" of the top lncRNAs is driven by the intermediate
# variable of ribosomal capacity/translational activity, then the association strength should be tied to "how much this pathway depends on rapid translation" -- pathways that depend heavily on translation
# (e.g. OXPHOS, MYC targets, protein secretion) should show stronger association, and pathways that do not depend on translation (e.g. pure transcription/epigenetic regulation,
# immune signaling pathways) should show weaker association. This script tests whether this prediction holds.
#
# Definition of translation dependency (fixed, external annotation independent of this dataset, to avoid circular reasoning): for each Hallmark
# pathway, the overlap proportion of its gene set with GOBP_CYTOPLASMIC_TRANSLATION (the cytoplasmic translation core machinery gene set)
# (Jaccard index), purely an attribute at the gene-set annotation level, involving no donor-level expression computation.
#
# Association strength: reuse real_lncRNA_pathway.csv already computed by script 07 (all units, all lncRNAs,
# all pathways tested); for each target lncRNA and each pathway, take the median |spearman_r| across the 11 units,
# giving a vector of length = number of pathways, then compute the Spearman correlation with the translation dependency of the pathways (n=50 pathways).
#
# Decision criteria: if association strength is significantly positively correlated with translation dependency -> supports the "ribosomal capacity" intermediate-variable hypothesis;
# if unrelated/weak -> the "broad significance" does not rely on this mechanism, favoring the "blander explanation" already hinted at by Task 4
# (e.g. lncRNA abundance itself/statistical power effects).

# Data root (original workspace with the rds files and results/) is set by the AGENCRNA_ROOT environment variable; see configs/paths.example.env
PROJECT_ROOT <- Sys.getenv("AGENCRNA_ROOT")
if (!nzchar(PROJECT_ROOT)) stop("Please set the AGENCRNA_ROOT environment variable first")

suppressPackageStartupMessages({
  library(msigdbr)
  library(dplyr)
})

TARGET_LNCRNA <- c("ZFAS1", "SNHG6", "SNHG7", "DANCR", "GAS5", "NEAT1",
                    "SNHG3", "SNHG5", "SNHG12")
TRANSLATION_REF_GS <- "GOBP_CYTOPLASMIC_TRANSLATION"

PROGRESS_FILE <- file.path(PROJECT_ROOT, "corre_test/logs/10_progress.txt")
write_progress <- function(msg) {
  cat(sprintf("[%s] %s\n", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), msg),
      file = PROGRESS_FILE, append = TRUE)
}
cat("", file = PROGRESS_FILE)
write_progress("Script started")

# 1. Hallmark pathway gene sets + translation reference gene set
hallmark <- msigdbr(species = "Homo sapiens", collection = "H")
pathway_list <- split(hallmark$gene_symbol, hallmark$gs_name)

gobp <- msigdbr(species = "Homo sapiens", collection = "C5", subcollection = "GO:BP")
translation_genes <- unique(gobp$gene_symbol[gobp$gs_name == TRANSLATION_REF_GS])
write_progress(sprintf("Translation reference gene set %s: %d genes", TRANSLATION_REF_GS, length(translation_genes)))

# 2. Translation dependency of each Hallmark pathway (Jaccard index, a pure gene-set attribute, independent of this data)
jaccard <- function(a, b) length(intersect(a, b)) / length(union(a, b))
translation_dependency <- sapply(pathway_list, function(g) jaccard(g, translation_genes))
dep_tbl <- data.frame(pathway = names(translation_dependency),
                       translation_dependency = translation_dependency)
write.csv(dep_tbl, file.path(PROJECT_ROOT, "corre_test/results/pathway_correlation/pathway_translation_dependency.csv"),
          row.names = FALSE)
write_progress(sprintf("Translation dependency of the 50 Hallmark pathways computed, range %.4f-%.4f", min(translation_dependency), max(translation_dependency)))

# 3. Pool all real analysis results of script 07 (read only once, filter target genes in memory)
pathway_dir <- file.path(PROJECT_ROOT, "corre_test/results/pathway_correlation")
real_files <- list.files(pathway_dir, pattern = "_real_lncRNA_pathway\\.csv$", full.names = TRUE)
write_progress(sprintf("Starting to read real analysis results of %d units", length(real_files)))

target_rows <- list()
for (f in real_files) {
  df <- read.csv(f)
  df_sub <- df[df$lncRNA_gene %in% TARGET_LNCRNA, ]
  if (nrow(df_sub) > 0) target_rows[[f]] <- df_sub
}
all_target <- do.call(rbind, target_rows)
write_progress(sprintf("Pooling of target lncRNA records complete: %d rows", nrow(all_target)))

# 4. For each lncRNA x each pathway, take the median |r| across units
agg <- all_target %>%
  group_by(lncRNA_gene, pathway) %>%
  summarise(median_abs_r = median(abs(spearman_r)), n_units = n(), .groups = "drop") %>%
  left_join(dep_tbl, by = "pathway")

write.csv(agg, file.path(pathway_dir, "translation_dependency_check_data.csv"), row.names = FALSE)

# 5. For each target lncRNA, run Spearman across pathways (median_abs_r vs translation_dependency)
test_rows <- list()
for (g in TARGET_LNCRNA) {
  sub <- agg[agg$lncRNA_gene == g, ]
  if (nrow(sub) < 10) next
  ct <- cor.test(sub$median_abs_r, sub$translation_dependency, method = "spearman", exact = FALSE)
  test_rows[[g]] <- data.frame(lncRNA_gene = g, n_pathways = nrow(sub),
                                spearman_rho = unname(ct$estimate), p_value = ct$p.value)
}
result_tbl <- do.call(rbind, test_rows)
result_tbl$FDR <- p.adjust(result_tbl$p_value, method = "BH")
result_tbl <- result_tbl[order(result_tbl$p_value), ]
write.csv(result_tbl, file.path(pathway_dir, "translation_dependency_test_results.csv"), row.names = FALSE)

write_progress("All done")

summary_txt <- file.path(pathway_dir, "translation_dependency_summary_readable.txt")
sink(summary_txt, split = TRUE)
cat("=== Spearman correlation of association strength (median |r|) vs pathway translation dependency (Jaccard) ===\n")
cat("(rho>0 and significant = supports the 'translation/ribosomal capacity' intermediate-variable hypothesis)\n\n")
print(result_tbl, row.names = FALSE)
cat("\nDone.\n")
sink()
