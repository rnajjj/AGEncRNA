# Purpose: estimate how many cells and how many people (personid) remain after removing the 6 ambiguous clusters (5/9/10/12/13/16).
# Only reads meta.data for statistics, with no clustering/differential expression; exits immediately when done to free memory
# (04_ambiguous_cluster_markers.R is still running in the background, so avoid taking too much memory at the same time).

# Data root (original workspace with the rds files and results/) is set by the AGENCRNA_ROOT environment variable; see configs/paths.example.env
PROJECT_ROOT <- Sys.getenv("AGENCRNA_ROOT")
if (!nzchar(PROJECT_ROOT)) stop("Please set the AGENCRNA_ROOT environment variable first")

library(Seurat)
library(dplyr)

in_path <- file.path(PROJECT_ROOT, "rerun/02_clisi_theta_select/results/baseline_theta0_coarse_candidates.rds")
out_dir <- file.path(PROJECT_ROOT, "rerun/02_clisi_theta_select/results")

ambiguous_clusters <- c("5", "9", "10", "12", "13", "16")

t0 <- Sys.time()
cat("Start reading saved object:", format(t0), "\n")
seurat_obj <- readRDS(in_path)
cat("Reading finished, elapsed:", format(Sys.time() - t0), "\n")

meta <- seurat_obj@meta.data
meta$cluster <- meta[["RNA_snn_res.0.05"]]
rm(seurat_obj); gc()

id_col_candidates <- c("personid", "person_id", "personID")
id_col <- id_col_candidates[id_col_candidates %in% colnames(meta)][1]
cat("Individual ID column used:", id_col, "\n")

total_cells <- nrow(meta)
total_persons <- length(unique(meta[[id_col]]))
cat("Before removal:", total_cells, "cells,", total_persons, "persons\n")

is_ambiguous <- meta$cluster %in% ambiguous_clusters
kept <- meta[!is_ambiguous, ]
removed <- meta[is_ambiguous, ]

kept_cells <- nrow(kept)
kept_persons <- length(unique(kept[[id_col]]))
cat("After removal:", kept_cells, "cells,", kept_persons, "persons\n")
cat("Removed:", nrow(removed), "cells (fraction", round(100*nrow(removed)/total_cells,2), "%)\n")

# Check: whether anyone is removed entirely because of the ambiguous clusters (i.e. 100% of that person's cells fall in ambiguous clusters)
persons_removed_entirely <- setdiff(unique(meta[[id_col]]), unique(kept[[id_col]]))
cat("Number of persons removed entirely due to ambiguous clusters:", length(persons_removed_entirely), "\n")
if (length(persons_removed_entirely) > 0) {
  cat("personid of these persons:", paste(persons_removed_entirely, collapse = ", "), "\n")
}

# Within each ambiguous cluster, the concentration of the sample/individual with the most cells, to judge whether it overlaps with the known abnormal batch109/110 samples
sample_col_candidates <- c("sample_names", "sample_name", "batch")
sample_col <- sample_col_candidates[sample_col_candidates %in% colnames(meta)][1]
cat("\n=== Sample/batch concentration of each ambiguous cluster (column used:", sample_col, ") ===\n")
for (cl in ambiguous_clusters) {
  sub <- meta[meta$cluster == cl, ]
  tab <- sort(table(sub[[sample_col]]), decreasing = TRUE)
  top3 <- head(tab, 3)
  cat("cluster", cl, "(", nrow(sub), "cells): top 3 sources =", paste(names(top3), "(", top3, ")", collapse=", "), "\n")
}

summary_df <- data.frame(
  metric = c("total_cells", "total_persons", "kept_cells", "kept_persons",
             "removed_cells", "removed_pct", "persons_removed_entirely"),
  value = c(total_cells, total_persons, kept_cells, kept_persons,
            nrow(removed), round(100*nrow(removed)/total_cells,2), length(persons_removed_entirely))
)
write.csv(summary_df, file.path(out_dir, "ambiguous_removal_estimate.csv"), row.names = FALSE)
cat("\nResults saved: ambiguous_removal_estimate.csv\n")

cat("\nAll done, total elapsed:", format(Sys.time() - t0), "\n")
