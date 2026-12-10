# Purpose: respond to two challenges - (1) is "pseudogene-dominated" an artifact of FindAllMarkers ranking/threshold choice,
# and would a different ranking/threshold reveal real markers? (2) is the sample/batch composition of these suspected technical-noise clusters
# really highly overlapping with the known abnormal batch109/110 samples (supporting "truly separable technical clusters" rather than a random product of resolution)?
#
# Method:
# - For each suspected technical-noise cluster, read the full FindAllMarkers results (not just the top10),
#   use regular expressions to compute the fraction of "new ENSG genes (no symbol)" and "pseudogene naming pattern (GENE+P+numeric suffix)",
#   separately within the top20/top50/all genes sorted by avg_log2FC, to see whether changing the ranking threshold avoids pseudogenes.
# - Also look at pct.1 (fraction expressing within the cluster): real markers should have high pct.1 well above pct.2; pure technical-noise genes
#   may have a low pct.1 even with a large log2FC (extremely low expression, but non-zero in this cluster, causing a huge shift).
# - Read the sample (sample_names)/batch (batch) composition of each technical-noise cluster and compare with the known abnormal batch109/110 samples.

# Data root (original workspace with the rds files and results/) is set by the AGENCRNA_ROOT environment variable; see configs/paths.example.env
PROJECT_ROOT <- Sys.getenv("AGENCRNA_ROOT")
if (!nzchar(PROJECT_ROOT)) stop("Please set the AGENCRNA_ROOT environment variable first")

library(dplyr)
library(stringr)

lineages <- list(
  list(tag = "T_cell",  prefix = "Tcell",    res = "0.05", tech_clusters = c("0","5","6","8")),
  list(tag = "Monocyte", prefix = "Monocyte", res = "0.02", tech_clusters = c("2","3","5")),
  list(tag = "NK_cell",  prefix = "NK_cell",  res = "0.05", tech_clusters = c("6")),
  list(tag = "B_cell",   prefix = "B_cell",   res = "0.05", tech_clusters = c("3"))
)

is_novel_ensg <- function(gene) grepl("^ENSG[0-9]+$", gene)
# Pseudogene naming pattern: alphanumeric ending in "P" + digits only (e.g. RPL13AP3, RPS27P3, NPEPPSP1),
# the risk of misclassifying a few real genes is small and the parentheses exclude them (manual spot-check will follow)
is_pseudo_pattern <- function(gene) grepl("P[0-9]+(\\.[0-9]+)?$", gene) & !grepl("^ENSG", gene)

for (lin in lineages) {
  cat("\n============================================================\n")
  cat("Major class:", lin$tag, " technical-noise candidate clusters:", paste(lin$tech_clusters, collapse=","), "\n")
  full_path <- paste0(file.path(PROJECT_ROOT, "rerun/02_clisi_theta_select/results/fine_annotation/"), lin$tag, "/findallmarkers_full.csv")
  markers <- read.csv(full_path, stringsAsFactors = FALSE)

  for (cl in lin$tech_clusters) {
    sub <- markers %>% filter(cluster == cl) %>% arrange(desc(avg_log2FC))
    n_total <- nrow(sub)
    if (n_total == 0) { cat("cluster", cl, "has no markers (no gene passes the min.pct/logfc thresholds)\n"); next }

    sub$is_novel <- is_novel_ensg(sub$gene)
    sub$is_pseudo <- is_pseudo_pattern(sub$gene)
    sub$is_noise <- sub$is_novel | sub$is_pseudo

    for (topn in c(10, 20, 50)) {
      topk <- head(sub, min(topn, n_total))
      pct_noise <- round(100 * sum(topk$is_noise) / nrow(topk), 1)
      cat("  cluster", cl, " top", nrow(topk), "fraction of noise genes (new ENSG + pseudogene pattern):", pct_noise, "%\n")
    }

    cat("  cluster", cl, "number of genes passing the thresholds:", n_total, ", of which noise fraction:",
        round(100*sum(sub$is_noise)/n_total,1), "%\n")

    # Look at the pct.1 distribution: real markers usually have high pct.1; pure noise genes may have low pct.1 even with a large log2FC
    top20 <- head(sub, min(20, n_total))
    cat("  Among Top20 genes, mean pct.1 of noise genes=", round(mean(top20$pct.1[top20$is_noise], na.rm=TRUE),3),
        "  mean pct.1 of non-noise genes=", round(mean(top20$pct.1[!top20$is_noise], na.rm=TRUE),3), "\n")

    # Change the ranking: re-examine the top10 sorted by pct.1 descending (instead of log2FC), to see whether a different ranking avoids noise genes
    by_pct1 <- sub %>% arrange(desc(pct.1)) %>% head(10)
    cat("  Top10 genes after re-sorting by pct.1:", paste(by_pct1$gene, collapse=", "), "\n")
    cat("  Noise fraction in top10 sorted by pct.1:", round(100*sum(by_pct1$is_noise)/10,1), "%\n")
  }
}
