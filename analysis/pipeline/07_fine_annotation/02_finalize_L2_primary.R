# Stage 6: switch the primary annotation level from L3 to L2 (per the 2026-08-20 discussion with the user: L2 granularity already covers the subtype
# resolution needed by papers/databases; L3 labels such as ISG+/IL1B+ are cell states rather than stable identities, kept as a diagnostic tool,
# not used as the final publication granularity). Reuses the L2/L3 majority-vote results already computed by script 01 (all_lineages_L3_majority_vote.csv),
# re-determines confidence using an L2 share >=70%, and flags whether each cluster is cross-lineage contamination relative to its lineage bucket.

# Data root (original workspace with the rds files and results/) is set by the AGENCRNA_ROOT environment variable; see configs/paths.example.env
PROJECT_ROOT <- Sys.getenv("AGENCRNA_ROOT")
if (!nzchar(PROJECT_ROOT)) stop("Please set the AGENCRNA_ROOT environment variable first")

library(dplyr)

df <- read.csv(file.path(PROJECT_ROOT, "rerun/07_fine_annotation/results/all_lineages_L3_majority_vote.csv"))

# Mapping of L2 label -> major lineage, used to judge whether a cluster's primary CellTypist L2 label is consistent with the lineage of its bucket
l2_to_lineage <- function(l2) {
  case_when(
    grepl("CD4 T|CD8 T|Treg|MAIT|gdT|DN T|CD8aa|Proliferating T", l2) ~ "T_cell",
    grepl("NK cell|ILC", l2) ~ "NK_cell",
    grepl("B cell|Plasma", l2) ~ "B_cell",
    grepl("monocyte", l2) ~ "Monocyte",
    grepl("DC|pDC", l2) ~ "DC",
    grepl("Erythrocyte", l2) ~ "RBC_Erythroid",
    grepl("Platelet", l2) ~ "Platelet",
    grepl("Progenitor", l2) ~ "Progenitor",
    TRUE ~ "Other"
  )
}

df$celltypist_L2_lineage <- l2_to_lineage(df$celltypist_majority_L2)
df$confident_L2 <- df$celltypist_majority_L2_frac >= 0.70
df$cross_lineage_contamination <- df$celltypist_L2_lineage != df$lineage

df <- df %>%
  select(lineage, cluster, n_cells,
         celltypist_majority_L2, celltypist_majority_L2_frac, confident_L2,
         celltypist_L2_lineage, cross_lineage_contamination,
         celltypist_majority_L3, celltypist_majority_L3_frac,
         celltypist_L3_mean_conf) %>%
  arrange(lineage, as.numeric(as.character(cluster)))

write.csv(df, file.path(PROJECT_ROOT, "rerun/07_fine_annotation/results/all_lineages_L2_primary_final.csv"), row.names = FALSE)

cat("=== All clusters, L2 as primary call ===\n")
print(as.data.frame(df), row.names = FALSE)

cat("\n=== Cross-lineage contamination cluster summary (lineage of primary celltypist L2 label != lineage bucket) ===\n")
contam <- df[df$cross_lineage_contamination, ]
print(as.data.frame(contam[, c("lineage", "cluster", "n_cells", "celltypist_majority_L2", "celltypist_majority_L2_frac", "celltypist_L2_lineage")]), row.names = FALSE)

cat("\nShare of contaminating cells within each lineage bucket:\n")
summary_by_lineage <- df %>%
  group_by(lineage) %>%
  summarise(
    total_cells = sum(n_cells),
    contaminated_cells = sum(n_cells[cross_lineage_contamination]),
    contam_pct = round(100 * contaminated_cells / total_cells, 1)
  )
print(as.data.frame(summary_by_lineage))
