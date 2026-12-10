# MVP plan, next step 1: aggregate the pathway-level results of script 07 across the 11 units and run a cross-cell-type replication test.
# Background: there is no external cohort for cross-validation; cross-cell-type replication (the same lncRNA-pathway relationship being consistent in direction and significant in several immune cell
# types) is the strongest internal validation currently available -- better than statistical significance within a single cell type at
# ruling out the possibility of "technical noise/coincidence specific to one cell type".
#
# Approach:
# 1. Pool the real_lncRNA_pathway.csv of all 11 units (rows with FDR<0.05)
# 2. Group by (lncRNA_gene, pathway) and count: in how many cell types FDR<0.05, whether the direction (positive/negative) is consistent,
#    the mean effect size, and which cell types specifically
# 3. Sort by number of replicating cell types and output the candidate list, focusing on combinations replicated in >=2 cell types with consistent direction

# Data root (original workspace with the rds files and results/) is set by the AGENCRNA_ROOT environment variable; see configs/paths.example.env
PROJECT_ROOT <- Sys.getenv("AGENCRNA_ROOT")
if (!nzchar(PROJECT_ROOT)) stop("Please set the AGENCRNA_ROOT environment variable first")

suppressPackageStartupMessages({
  library(dplyr)
})

pathway_dir <- file.path(PROJECT_ROOT, "corre_test/results/pathway_correlation")
out_dir <- pathway_dir

real_files <- list.files(pathway_dir, pattern = "_real_lncRNA_pathway\\.csv$", full.names = TRUE)
cat(sprintf("Found real analysis result files for %d units\n", length(real_files)))

all_real <- do.call(rbind, lapply(real_files, function(f) {
  df <- read.csv(f)
  df$sign <- sign(df$spearman_r)
  df
}))
cat(sprintf("Total rows after pooling (all lncRNA x pathway x cell type combinations): %d\n", nrow(all_real)))

sig <- all_real[all_real$FDR < 0.05, ]
cat(sprintf("Rows with FDR<0.05: %d (%.1f%%)\n\n", nrow(sig), 100 * nrow(sig) / nrow(all_real)))

# Aggregate by (lncRNA, pathway)
agg <- sig %>%
  group_by(lncRNA_gene, pathway) %>%
  summarise(
    n_celltypes_significant = n(),
    celltypes = paste(analysis_unit, collapse = " | "),
    signs = paste(unique(sign), collapse = ","),
    sign_consistent = length(unique(sign)) == 1,
    mean_abs_r = mean(abs(spearman_r)),
    min_FDR = min(FDR),
    .groups = "drop"
  ) %>%
  arrange(desc(n_celltypes_significant), desc(mean_abs_r))

write.csv(agg, file.path(out_dir, "crosscell_replication_summary.csv"), row.names = FALSE)

cat("=== Replication count distribution (in how many cell types FDR<0.05) ===\n")
print(table(agg$n_celltypes_significant))

cat("\n=== Number of candidates replicated in >=2 cell types with consistent direction ===\n")
robust <- agg[agg$n_celltypes_significant >= 2 & agg$sign_consistent, ]
cat(sprintf("%d lncRNA-pathway combinations\n", nrow(robust)))
write.csv(robust, file.path(out_dir, "crosscell_replication_robust_candidates.csv"), row.names = FALSE)

cat("\n=== Top 20 combinations with the highest degree of replication ===\n")
print(head(agg, 20), row.names = FALSE)

# Extra view: which lncRNAs replicate stably across many pathways (possibly "generalist" regulators)
lnc_summary <- robust %>%
  group_by(lncRNA_gene) %>%
  summarise(n_pathways_robust = n(), max_celltypes = max(n_celltypes_significant), .groups = "drop") %>%
  arrange(desc(n_pathways_robust), desc(max_celltypes))
write.csv(lnc_summary, file.path(out_dir, "crosscell_replication_by_lncRNA.csv"), row.names = FALSE)

cat("\n=== Ranking of lncRNAs replicating stably across cell types (top 20) ===\n")
print(head(lnc_summary, 20), row.names = FALSE)

cat("\nDone.\n")
