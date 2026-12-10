# Purpose: according to the Cell_Type_L1 major-class labels produced by script 06, split the cells into one independent Seurat object per major class,
# saved as results/subset_<lineage>.rds for the next fine clustering/fine annotation step (corresponds to Stage 4 of plan.log).
# Unclassified_technical (technical anomalies, overlapping with the known batch109/110 issue, see the 2026-08-18 entry in change.log)
# is split out and archived separately, not entering the regular fine annotation workflow; whether to finally remove it is left to the senior labmate.

# Data root (original workspace with the rds files and results/) is set by the AGENCRNA_ROOT environment variable; see configs/paths.example.env
PROJECT_ROOT <- Sys.getenv("AGENCRNA_ROOT")
if (!nzchar(PROJECT_ROOT)) stop("Please set the AGENCRNA_ROOT environment variable first")

library(Seurat)
library(dplyr)

in_path <- file.path(PROJECT_ROOT, "rerun/02_clisi_theta_select/results/baseline_theta0_coarse_annotated.rds")
out_dir <- file.path(PROJECT_ROOT, "rerun/02_clisi_theta_select/results/lineage_subsets")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

t0 <- Sys.time()
cat("Start reading annotated object:", format(t0), "\n")
seurat_obj <- readRDS(in_path)
cat("Reading finished, elapsed:", format(Sys.time() - t0), "\n")

lineages <- unique(seurat_obj$Cell_Type_L1)
cat("Major classes:", paste(lineages, collapse = ", "), "\n")

summary_list <- list()
for (lin in lineages) {
  t_lin <- Sys.time()
  cells <- colnames(seurat_obj)[seurat_obj$Cell_Type_L1 == lin]
  sub_obj <- subset(seurat_obj, cells = cells)

  file_tag <- gsub("[^A-Za-z0-9]+", "_", lin)
  out_path <- file.path(out_dir, paste0("subset_", file_tag, ".rds"))
  saveRDS(sub_obj, out_path)

  n_cells <- ncol(sub_obj)
  n_persons <- length(unique(sub_obj$personid))
  cat("Major class:", lin, "-", n_cells, "cells,", n_persons, "persons, saved to", out_path,
      ", elapsed:", format(Sys.time() - t_lin), "\n")
  summary_list[[lin]] <- data.frame(lineage = lin, n_cells = n_cells, n_persons = n_persons, file = out_path)
}

summary_df <- do.call(rbind, summary_list)
rownames(summary_df) <- NULL
write.csv(summary_df, file.path(dirname(out_dir), "lineage_split_summary.csv"), row.names = FALSE)
cat("\n=== Split summary ===\n")
print(summary_df)

cat("\nAll done, total elapsed:", format(Sys.time() - t0), "\n")
