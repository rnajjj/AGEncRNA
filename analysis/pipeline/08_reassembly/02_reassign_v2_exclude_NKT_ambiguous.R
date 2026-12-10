# Stage 7 v2: undo the whole-cluster reassign of T_cell bucket cluster 1 and NK_cell bucket cluster 6 (2026-08-20, the user pointed out that the CellTypist
# majority-vote call has a loophole of "cytotoxic CD8 T/gdT/NKT overlapping with NK markers"; marker verification (03_verify_NKT_ambiguity.R)
# confirmed that in these two clusters CD3D/E/G+TRBC1/2 and NK/cytotoxic markers are both expressed at moderate-to-high proportions, i.e. genuinely mixed/intermediate-state populations
# that should not be forced into an either/or call by the CellTypist majority vote).
#
# The other 7 clusters (T bucket 8/10/11/12->Monocyte, NK bucket 0/3/5->T cell) were independently verified by markers (high CD3, low NK markers,
# or vice versa) to support the original reassign plan, and are kept.
#
# Handling: T_cell bucket cluster 1 and NK_cell bucket cluster 6 keep their original bucket in Cell_Type_L1, with Sub_cell_type marked as
# "Ambiguous_NKT_pending_subcluster", left for later higher-resolution sub-clustering + marker subdivision of these two clusters
# (true NK / cytotoxic CD8 T-gdT / true NKT three-way split); not assigned to either side this time.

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

# Clusters whose reassign is undone and set to pending
pending_clusters <- list(
  T_cell  = c("1"),
  NK_cell = c("6")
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

  is_pending <- merged$cluster %in% pending_clusters[[src$bucket]]

  merged$Sub_cell_type <- ifelse(is_pending, "Ambiguous_NKT_pending_subcluster", merged$celltypist_majority_L2)
  merged$Cell_Type_L1_new <- ifelse(
    is_pending,
    lineage_target_map[src$bucket],  # Pending cluster: keep the original bucket, no reassign
    ifelse(merged$cross_lineage_contamination,
           unname(lineage_target_map[merged$celltypist_L2_lineage]),
           lineage_target_map[src$bucket])
  )
  cell_updates[[src$bucket]] <- merged[, c("barcode", "bucket", "cluster", "Sub_cell_type", "Cell_Type_L1_new", "cross_lineage_contamination")]
  cat(src$bucket, "processing complete, cell count:", nrow(merged), ", cross-lineage reassignments:", sum(merged$cross_lineage_contamination & !is_pending),
      ", pending (reassign undone):", sum(is_pending), "\n")
}

all_updates <- do.call(rbind, cell_updates)
cat("\nTotal cells with fine labels:", nrow(all_updates), "\n")
write.csv(all_updates, file.path(PROJECT_ROOT, "rerun/08_reassembly/results/per_cell_reassign_table_v2.csv"), row.names = FALSE)

cat("\nReading Stage 3 coarse annotation object (all 630,979 cells)...\n")
obj <- readRDS(file.path(PROJECT_ROOT, "rerun/04_coarse_annotation/results/coarse_annotated.rds"))
cat("Read complete, elapsed:", format(Sys.time() - t0), "\n")

obj$Cell_Type_L1_before_reassign <- obj$Cell_Type_L1
obj$Sub_cell_type <- NA_character_

idx <- match(rownames(obj@meta.data), all_updates$barcode)
has_update <- !is.na(idx)
obj$Cell_Type_L1[has_update] <- all_updates$Cell_Type_L1_new[idx[has_update]]
obj$Sub_cell_type[has_update] <- all_updates$Sub_cell_type[idx[has_update]]

cat("\n=== Cell_Type_L1 before vs after reassign (v2, after undoing clusters 1/6) ===\n")
print(table(obj$Cell_Type_L1_before_reassign, obj$Cell_Type_L1, useNA = "ifany"))

cat("\n=== Final Cell_Type_L1 distribution (v2) ===\n")
print(table(obj$Cell_Type_L1))

cat("\n=== Pending (Ambiguous_NKT_pending_subcluster) cell count ===\n")
print(table(obj$Cell_Type_L1[obj$Sub_cell_type == "Ambiguous_NKT_pending_subcluster" & !is.na(obj$Sub_cell_type)]))

out_path <- file.path(PROJECT_ROOT, "rerun/08_reassembly/results/final_annotated_obj.rds")
saveRDS(obj, out_path)
cat("\nSaved (v2):", out_path, "\n")

write.csv(as.data.frame(table(obj$Cell_Type_L1, obj$Sub_cell_type, useNA = "ifany")),
          file.path(PROJECT_ROOT, "rerun/08_reassembly/results/final_Cell_Type_L1_Sub_cell_type_counts.csv"), row.names = FALSE)

cat("\nAll done, total elapsed:", format(Sys.time() - t0), "\n")
