# Purpose: Stage 4. Split into separate objects by the final Cell_Type_L1 from Stage 3 (8 classes), for use in the within-lineage
# re-clustering of Stage 5. One fewer major lineage than the Stage 1.5 dry-run (9->8), because Unclassified_technical has been absorbed and
# Basophil/Mast has been reassigned to Progenitor cell.

# Data root (original workspace with the rds files and results/) is set by the AGENCRNA_ROOT environment variable; see configs/paths.example.env
PROJECT_ROOT <- Sys.getenv("AGENCRNA_ROOT")
if (!nzchar(PROJECT_ROOT)) stop("Please set the AGENCRNA_ROOT environment variable first")

library(Seurat)

t0 <- Sys.time()
in_path <- file.path(PROJECT_ROOT, "rerun/04_coarse_annotation/results/coarse_annotated.rds")
out_dir <- file.path(PROJECT_ROOT, "rerun/05_lineage_subsetting/results")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

cat("Reading Stage 3 output:", format(Sys.time()), "\n")
seurat_obj <- readRDS(in_path)
cat("Read complete, elapsed:", format(Sys.time() - t0), ", cells:", ncol(seurat_obj), "\n")

lineages <- unique(seurat_obj$Cell_Type_L1)
cat("Major lineages:", paste(lineages, collapse=", "), "\n\n")

summary_rows <- list()
for (lin in lineages) {
  t1 <- Sys.time()
  sub <- subset(seurat_obj, subset = Cell_Type_L1 == lin)
  n_people <- length(unique(sub$personid))
  safe_name <- gsub("[/ ]", "_", lin)
  out_path <- file.path(out_dir, paste0("subset_", safe_name, ".rds"))
  saveRDS(sub, out_path)
  cat(lin, ": cells", ncol(sub), ", donors", n_people, ", elapsed", format(Sys.time() - t1), "-> saved to", out_path, "\n")
  summary_rows[[lin]] <- data.frame(lineage = lin, n_cells = ncol(sub), n_people = n_people, file = out_path)
  rm(sub); gc()
}

summary_df <- do.call(rbind, summary_rows)
write.csv(summary_df, file.path(out_dir, "lineage_subset_summary.csv"), row.names = FALSE)
cat("\n=== Split summary ===\n")
print(summary_df)

cat("\nAll done, total elapsed:", format(Sys.time() - t0), "\n")
