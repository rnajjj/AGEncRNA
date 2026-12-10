# Stage 7 v4: apply the TEMRA/cytotoxic CD8 verification results for T-bucket cluster 1 (9 subclusters) and NK-bucket cluster 6 (5 subclusters) (2026-08-20).
# Basis: marker evidence from rerun/07_fine_annotation/scripts/06_TEMRA_subcluster_verification.R
# (CD3D/E, CD8A/B, CD4, KLRG1, GZMK, GZMB/PRF1, FCGR3A/KLRD1/NKG7/GNLY); confirmed with the user before execution.

# Data root (original workspace with the rds files and results/) is set by the AGENCRNA_ROOT environment variable; see configs/paths.example.env
PROJECT_ROOT <- Sys.getenv("AGENCRNA_ROOT")
if (!nzchar(PROJECT_ROOT)) stop("Please set the AGENCRNA_ROOT environment variable first")

library(Seurat)
library(dplyr)

t0 <- Sys.time()

## ---- T-bucket cluster 1: 9 subclusters ----
t_sub <- readRDS(file.path(PROJECT_ROOT, "rerun/07_fine_annotation/results/T_cluster1_subclustered.rds"))
t_meta <- data.frame(barcode = colnames(t_sub), subcluster = as.character(t_sub$seurat_clusters))
rm(t_sub); gc()

t_L1_map <- c("0" = "NK cell", "1" = "NK cell", "2" = "T cell", "3" = "T cell",
              "4" = "T cell", "5" = "T cell", "6" = "T cell", "7" = "T cell", "8" = "T cell")
t_sub_map <- c(
  "0" = "CD56dim NK cell",
  "1" = "CD56dim NK cell (FCGR3A+KLRD1+)",
  "2" = "Cytotoxic CD8 T (TEMRA-like)",
  "3" = "Cytotoxic gdT/DN T",
  "4" = "Cytotoxic CD8 T",
  "5" = "Low_confidence_pending_review",
  "6" = "Low_confidence_NK_leaning_pending_review",
  "7" = "Cytotoxic DN T/gdT",
  "8" = "Mixed_CD4CD8_cytotoxic_pending_review"
)
t_meta$Cell_Type_L1_new <- unname(t_L1_map[t_meta$subcluster])
t_meta$Sub_cell_type_new <- unname(t_sub_map[t_meta$subcluster])
cat("T-bucket cluster 1 (60,848 cells) reassignment summary:\n")
print(table(t_meta$Cell_Type_L1_new))

## ---- NK-bucket cluster 6: 5 subclusters, all assigned to T cell ----
nk_sub <- readRDS(file.path(PROJECT_ROOT, "rerun/07_fine_annotation/results/NK_cluster6_subclustered.rds"))
nk_meta <- data.frame(barcode = colnames(nk_sub), subcluster = as.character(nk_sub$seurat_clusters))
rm(nk_sub); gc()

nk_sub_map <- c(
  "0" = "Memory CD4 T cell",
  "1" = "Naive CD4 T cell",
  "2" = "Naive CD8 T cell",
  "3" = "GZMK+ effector memory CD8 T",
  "4" = "Cytotoxic CD8 T (TEMRA-like)"
)
nk_meta$Cell_Type_L1_new <- "T cell"
nk_meta$Sub_cell_type_new <- unname(nk_sub_map[nk_meta$subcluster])
cat("\nNK-bucket cluster 6 (1,867 cells) reassignment summary: all -> T cell\n")
print(table(nk_meta$Sub_cell_type_new))

all_updates <- rbind(t_meta[, c("barcode", "Cell_Type_L1_new", "Sub_cell_type_new")],
                      nk_meta[, c("barcode", "Cell_Type_L1_new", "Sub_cell_type_new")])
write.csv(all_updates, file.path(PROJECT_ROOT, "rerun/08_reassembly/results/TEMRA_reassign_table.csv"), row.names = FALSE)

## ---- Apply to the final v3 object ----
cat("\nLoading the Stage 7 v3 final annotation object...\n")
obj <- readRDS(file.path(PROJECT_ROOT, "rerun/08_reassembly/results/final_annotated_obj.rds"))
cat("Loading done, elapsed:", format(Sys.time() - t0), ", cells:", ncol(obj), "\n")

idx <- match(rownames(obj@meta.data), all_updates$barcode)
has_update <- !is.na(idx)
cat("Cells matched for update:", sum(has_update), "(should be 62,715 = 60,848+1,867)\n")

obj$Cell_Type_L1[has_update] <- all_updates$Cell_Type_L1_new[idx[has_update]]
obj$Sub_cell_type[has_update] <- all_updates$Sub_cell_type_new[idx[has_update]]

cat("\n=== Final Cell_Type_L1 distribution (v4) ===\n")
print(table(obj$Cell_Type_L1))

out_path <- file.path(PROJECT_ROOT, "rerun/08_reassembly/results/final_annotated_obj.rds")
saveRDS(obj, out_path)
cat("\nOverwritten and saved (v4):", out_path, "\n")

write.csv(as.data.frame(table(obj$Cell_Type_L1, obj$Sub_cell_type, useNA = "ifany")),
          file.path(PROJECT_ROOT, "rerun/08_reassembly/results/final_Cell_Type_L1_Sub_cell_type_counts.csv"), row.names = FALSE)

cat("\nAll done, total elapsed:", format(Sys.time() - t0), "\n")
