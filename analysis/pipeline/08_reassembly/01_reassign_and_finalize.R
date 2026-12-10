# Stage 7: merge back into the master table + execute the reassign plan decided in Stage 6.
#
# Basis: rerun/07_fine_annotation/results/all_lineages_L2_primary_final.csv (for each fine cluster, the
# CellTypist L2 majority label + cross-lineage contamination call; standard confirmed with the user and execution approved on 2026-08-20).
#
# Processing rules:
# - T_cell bucket cluster 1 (60,848 cells) -> reassign to NK cell (CellTypist L2 majority = CD56dim NK cell)
# - T_cell bucket clusters 8/10/11/12 (22,065 cells in total) -> reassign to Monocyte (CellTypist L2 majority = CD14 monocyte)
# - NK_cell bucket clusters 0/3/5/6 (38,320 cells in total) -> reassign to T cell (CellTypist L2 majority = Naive/Memory CD4 T cell)
# - Remaining clusters (those in the T/Monocyte/NK/B lineages whose CellTypist L2 majority lineage matches the original bucket): Cell_Type_L1 unchanged,
#   Sub_cell_type set to the cluster's CellTypist L2 majority label (Stage 6 fine annotation)
# - pDC/Platelet/Progenitor cell/RBC/Erythroid (small lineages without fine clustering): Cell_Type_L1 unchanged,
#   Sub_cell_type left empty (not subdivided)

# Data root (original workspace with the rds files and results/) is set by the AGENCRNA_ROOT environment variable; see configs/paths.example.env
PROJECT_ROOT <- Sys.getenv("AGENCRNA_ROOT")
if (!nzchar(PROJECT_ROOT)) stop("Please set the AGENCRNA_ROOT environment variable first")

library(Seurat)
library(dplyr)

t0 <- Sys.time()

vote_table <- read.csv(file.path(PROJECT_ROOT, "rerun/07_fine_annotation/results/all_lineages_L2_primary_final.csv"))
vote_table$cluster <- as.character(vote_table$cluster)

lineage_target_map <- c(
  "T_cell" = "T cell", "NK_cell" = "NK cell", "B_cell" = "B cell", "Monocyte" = "Monocyte"
)

fine_sources <- list(
  list(bucket = "T_cell",   path = file.path(PROJECT_ROOT, "rerun/06_fine_clustering/results/T_cell/T_cell_clustered.rds"), res_col = "RNA_snn_res.0.05"),
  list(bucket = "Monocyte", path = file.path(PROJECT_ROOT, "rerun/06_fine_clustering/results/Monocyte/Monocyte_clustered.rds"), res_col = "RNA_snn_res.0.02"),
  list(bucket = "NK_cell",  path = file.path(PROJECT_ROOT, "rerun/02_clisi_theta_select/results/fine_clustering/NK_cell/NK_cell_clustered.rds"), res_col = "RNA_snn_res.0.05"),
  list(bucket = "B_cell",   path = file.path(PROJECT_ROOT, "rerun/02_clisi_theta_select/results/fine_clustering/B_cell/B_cell_clustered.rds"), res_col = "RNA_snn_res.0.05")
)

cell_updates <- list()
for (src in fine_sources) {
  cat("Reading", src$bucket, "fine-clustering meta...\n")
  obj <- readRDS(src$path)
  cluster_meta <- data.frame(
    barcode = rownames(obj@meta.data),
    cluster = as.character(obj@meta.data[[src$res_col]]),
    bucket = src$bucket
  )
  rm(obj); gc()

  merged <- merge(cluster_meta, vote_table[vote_table$lineage == src$bucket,
                                             c("cluster", "celltypist_majority_L2", "celltypist_L2_lineage", "cross_lineage_contamination")],
                   by = "cluster")

  merged$Sub_cell_type <- merged$celltypist_majority_L2
  merged$Cell_Type_L1_new <- ifelse(
    merged$cross_lineage_contamination,
    unname(lineage_target_map[merged$celltypist_L2_lineage]),
    lineage_target_map[src$bucket]
  )
  cell_updates[[src$bucket]] <- merged[, c("barcode", "bucket", "cluster", "Sub_cell_type", "Cell_Type_L1_new", "cross_lineage_contamination")]
  cat(src$bucket, "processing complete, cell count:", nrow(merged), ", cross-lineage reassignments:", sum(merged$cross_lineage_contamination), "\n")
}

all_updates <- do.call(rbind, cell_updates)
cat("\nTotal cells with fine labels:", nrow(all_updates), "\n")
write.csv(all_updates, file.path(PROJECT_ROOT, "rerun/08_reassembly/results/per_cell_reassign_table.csv"), row.names = FALSE)

cat("\nReading Stage 3 coarse annotation object (all 630,979 cells)...\n")
obj <- readRDS(file.path(PROJECT_ROOT, "rerun/04_coarse_annotation/results/coarse_annotated.rds"))
cat("Read complete, elapsed:", format(Sys.time() - t0), "\n")

obj$Cell_Type_L1_before_reassign <- obj$Cell_Type_L1
obj$Sub_cell_type <- NA_character_

idx <- match(rownames(obj@meta.data), all_updates$barcode)
has_update <- !is.na(idx)
obj$Cell_Type_L1[has_update] <- all_updates$Cell_Type_L1_new[idx[has_update]]
obj$Sub_cell_type[has_update] <- all_updates$Sub_cell_type[idx[has_update]]

cat("\n=== Cell_Type_L1 before vs after reassign ===\n")
print(table(obj$Cell_Type_L1_before_reassign, obj$Cell_Type_L1, useNA = "ifany"))

cat("\n=== Final Cell_Type_L1 distribution ===\n")
print(table(obj$Cell_Type_L1))

cat("\n=== Fine annotation coverage (cells with non-empty Sub_cell_type, grouped by final Cell_Type_L1) ===\n")
print(table(obj$Cell_Type_L1, is.na(obj$Sub_cell_type)))

out_path <- file.path(PROJECT_ROOT, "rerun/08_reassembly/results/final_annotated_obj.rds")
saveRDS(obj, out_path)
cat("\nSaved:", out_path, "\n")

write.csv(as.data.frame(table(obj$Cell_Type_L1, obj$Sub_cell_type, useNA = "ifany")),
          file.path(PROJECT_ROOT, "rerun/08_reassembly/results/final_Cell_Type_L1_Sub_cell_type_counts.csv"), row.names = FALSE)

cat("\nAll done, total elapsed:", format(Sys.time() - t0), "\n")
