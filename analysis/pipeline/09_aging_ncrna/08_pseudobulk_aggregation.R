# Stage 8 step 2 (aggregation part): donor-level pseudobulk aggregation.
# For each analysis unit (Sub_cell_type; the 4 undivided small lineages fall back to Cell_Type_L1) x personid,
# sum raw counts across cells to get a gene x donor pseudobulk count matrix.
# Also build one separate "all cells, no subtype split" pseudobulk (corresponds to the original whole-blood bulk RNA-seq design in the manuscript).
# This step only aggregates; no normalization/statistical testing (TMM normalization and the Age+Sex model go in the next step,
# because normalization factors should be computed together with the model on the final analysis set, not in advance).

# Data root (original workspace with the rds files and results/) is set by the AGENCRNA_ROOT environment variable; see configs/paths.example.env
PROJECT_ROOT <- Sys.getenv("AGENCRNA_ROOT")
if (!nzchar(PROJECT_ROOT)) stop("Please set the AGENCRNA_ROOT environment variable first")

library(Seurat)
library(Matrix)
library(dplyr)

obj <- readRDS(file.path(PROJECT_ROOT, "data/raw/pbmc_67donor/pbmc_annotated_rawcounts.rds"))
counts <- GetAssayData(obj, assay = "RNA", layer = "counts")
md <- obj@meta.data
md$age <- as.numeric(md$age)
md$analysis_unit <- ifelse(is.na(md$Sub_cell_type) | md$Sub_cell_type == "",
                            as.character(md$Cell_Type_L1),
                            as.character(md$Sub_cell_type))
stopifnot(identical(colnames(counts), rownames(md)))
rm(obj); gc()

cat("counts dimensions:", paste(dim(counts), collapse=" x "), "\n")
cat("Number of analysis units (excluding Whole_PBMC):", length(unique(md$analysis_unit)), "\n")

# Sum counts of a cell subset by personid + the matching covariate table; donor order is determined by a single sort() result,
# to avoid column-name misalignment caused by base sort() and dplyr::arrange() ordering character personids differently.
agg_by_donor <- function(counts_sub, sub_md) {
  donors <- sort(unique(sub_md$personid))
  ind <- sparseMatrix(i = seq_len(nrow(sub_md)),
                       j = match(sub_md$personid, donors),
                       x = 1,
                       dims = c(nrow(sub_md), length(donors)))
  pb <- as.matrix(counts_sub %*% ind)
  colnames(pb) <- donors

  dm <- sub_md %>%
    group_by(personid) %>%
    summarise(n_cells = n(),
              age = dplyr::first(age),
              gender = dplyr::first(gender),
              exp_names = dplyr::first(exp_names),
              .groups = "drop")
  dm <- dm[match(donors, dm$personid), ]

  list(pb = pb, dm = dm)
}

pseudobulk_list <- list()
donor_meta_list <- list()

units <- sort(unique(md$analysis_unit))
for (u in units) {
  idx <- which(md$analysis_unit == u)
  sub_md <- md[idx, ]
  res <- agg_by_donor(counts[, idx, drop = FALSE], sub_md)
  stopifnot(identical(colnames(res$pb), res$dm$personid))
  pseudobulk_list[[u]] <- res$pb
  donor_meta_list[[u]] <- res$dm
  cat(sprintf("[%s] %d donors, %d cells\n", u, ncol(res$pb), sum(res$dm$n_cells)))
}

# Whole_PBMC: all cells with no subtype split, one column per donor
res_all <- agg_by_donor(counts, md)
stopifnot(identical(colnames(res_all$pb), res_all$dm$personid))
pseudobulk_list[["Whole_PBMC"]] <- res_all$pb
donor_meta_list[["Whole_PBMC"]] <- res_all$dm
cat(sprintf("[Whole_PBMC] %d donors, %d cells\n", ncol(res_all$pb), sum(res_all$dm$n_cells)))
pb_all <- res_all$pb
dm_all <- res_all$dm

out_dir <- file.path(PROJECT_ROOT, "rerun/09_aging_ncRNA/results/pseudobulk")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

saveRDS(list(pseudobulk = pseudobulk_list, donor_meta = donor_meta_list),
        file.path(out_dir, "pseudobulk_all.rds"))

# Export Whole_PBMC counts + meta separately as CSV for direct use
write.csv(pb_all, file.path(out_dir, "Whole_PBMC_pseudobulk_counts.csv"))
write.csv(dm_all, file.path(out_dir, "Whole_PBMC_donor_meta.csv"), row.names = FALSE)

# Summary table: per analysis unit, number of donors/cells/whether any donor has <20 cells (unreliable flag)
summary_tbl <- do.call(rbind, lapply(names(donor_meta_list), function(u) {
  dm <- donor_meta_list[[u]]
  data.frame(
    analysis_unit = u,
    n_donors = nrow(dm),
    n_donors_lt20cells = sum(dm$n_cells < 20),
    total_cells = sum(dm$n_cells),
    median_cells_per_donor = median(dm$n_cells),
    n_donors_gender_known = sum(dm$gender %in% c("F", "M"))
  )
}))
summary_tbl <- summary_tbl[order(-summary_tbl$total_cells), ]
write.csv(summary_tbl, file.path(out_dir, "pseudobulk_summary.csv"), row.names = FALSE)

cat("\n=== Summary table ===\n")
print(summary_tbl, row.names = FALSE)

cat("\nSaved to:", out_dir, "\n")
cat("Done.\n")
