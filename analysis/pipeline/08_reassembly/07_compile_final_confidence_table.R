# Step 5: compile the final annotation table and add the annotation_confidence column (three-tier confidence system).

# Data root (original workspace with the rds files and results/) is set by the AGENCRNA_ROOT environment variable; see configs/paths.example.env
PROJECT_ROOT <- Sys.getenv("AGENCRNA_ROOT")
if (!nzchar(PROJECT_ROOT)) stop("Please set the AGENCRNA_ROOT environment variable first")

library(dplyr)

counts <- read.csv(file.path(PROJECT_ROOT, "rerun/08_reassembly/results/final_Cell_Type_L1_Sub_cell_type_counts.csv"))
colnames(counts) <- c("Cell_Type_L1", "Sub_cell_type", "n_cells")
counts <- counts[counts$n_cells > 0, ]

vote <- read.csv(file.path(PROJECT_ROOT, "rerun/07_fine_annotation/results/all_lineages_L2_primary_final.csv"))

# Match Sub_cell_type to celltypist_majority_L2 to get the corresponding majority fraction as the basis for confidence
vote_lookup <- vote %>%
  group_by(celltypist_majority_L2) %>%
  summarise(max_frac = max(celltypist_majority_L2_frac))

counts <- merge(counts, vote_lookup, by.x = "Sub_cell_type", by.y = "celltypist_majority_L2", all.x = TRUE)

counts$annotation_confidence <- case_when(
  counts$Cell_Type_L1 == "Unclassified_technical" ~ "N/A(technical/recommended for exclusion from downstream analysis)",
  counts$Sub_cell_type %in% c("cDC1", "cDC2", "ASDC") ~ "High(marker DotPlot independent validation:XCR1/CLEC9A/BATF3, CD1C/CLEC10A, THBD/CLEC10A)",
  grepl("TEMRA|Cytotoxic|GZMK\\+ effector", counts$Sub_cell_type) ~ "High(marker DotPlot independent validation:CD8A/B,KLRG1,GZMK,GZMB/PRF1,FCGR3A/KLRD1)",
  counts$Sub_cell_type %in% c("Naive CD8 T cell", "Naive CD4 T cell", "Memory CD4 T cell") &
    counts$Cell_Type_L1 == "T cell" ~ "High(marker DotPlot independent validation,NK-bucket cluster 0/3/5 origin:CD3 high NK marker low)",
  !is.na(counts$max_frac) & counts$max_frac >= 0.70 ~ paste0("High(CellTypist L2 majority fraction", round(counts$max_frac*100,1), "%)"),
  !is.na(counts$max_frac) & counts$max_frac >= 0.50 ~ paste0("Medium(CellTypist L2 majority fraction", round(counts$max_frac*100,1), "%)"),
  !is.na(counts$max_frac) ~ paste0("Medium-low(CellTypist L2 majority fraction", round(counts$max_frac*100,1), "%,cross-checked with AddModuleScore/marker, not misclassified)"),
  counts$Cell_Type_L1 %in% c("pDC", "Platelet", "Progenitor cell", "RBC/Erythroid") ~ "Medium(small lineage not sub-clustered,doublet subclusters excluded,overall marker verified)",
  TRUE ~ "Unannotated"
)

counts <- counts[order(counts$Cell_Type_L1, -counts$n_cells), ]
counts$max_frac <- NULL

write.csv(counts, file.path(PROJECT_ROOT, "rerun/08_reassembly/results/FINAL_annotation_table_with_confidence.csv"), row.names = FALSE)

cat("=== Final annotation table (with confidence) ===\n")
print(counts, row.names = FALSE)

cat("\n\n=== Total per Cell_Type_L1 ===\n")
print(counts %>% group_by(Cell_Type_L1) %>% summarise(total = sum(n_cells)))
