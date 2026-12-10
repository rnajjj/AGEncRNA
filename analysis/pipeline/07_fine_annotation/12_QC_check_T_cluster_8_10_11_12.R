# Check whether T bucket clusters 8/10/11/12 (22,065 cells) are low-quality/low-RNA-content cells, using QC metrics
# (nCount_RNA/nFeature_RNA/percent.mt) compared with the other normal T bucket clusters.

# Data root (original workspace with the rds files and results/) is set by the AGENCRNA_ROOT environment variable; see configs/paths.example.env
PROJECT_ROOT <- Sys.getenv("AGENCRNA_ROOT")
if (!nzchar(PROJECT_ROOT)) stop("Please set the AGENCRNA_ROOT environment variable first")

library(Seurat)
library(dplyr)

t0 <- Sys.time()

cat("Reading T_cell_clustered.rds...\n")
t_obj <- readRDS(file.path(PROJECT_ROOT, "rerun/06_fine_clustering/results/T_cell/T_cell_clustered.rds"))
cat("meta.data QC-related columns:", paste(grep("nCount|nFeature|percent.mt|percent\\.mt", colnames(t_obj@meta.data), value=TRUE, ignore.case=TRUE), collapse=", "), "\n")

qc_cols <- c("nCount_RNA", "nFeature_RNA")
mt_col <- grep("percent.*mt|mt.*percent", colnames(t_obj@meta.data), value = TRUE, ignore.case = TRUE)[1]
if (!is.na(mt_col)) qc_cols <- c(qc_cols, mt_col)
cat("QC columns used:", paste(qc_cols, collapse=", "), "\n")

meta <- t_obj@meta.data[, c("RNA_snn_res.0.05", qc_cols)]
colnames(meta)[1] <- "cluster"
meta$cluster <- as.character(meta$cluster)

summary_tab <- meta %>%
  group_by(cluster) %>%
  summarise(across(all_of(qc_cols), list(median = median, mean = mean), .names = "{.col}_{.fn}"),
            n_cells = n())

cat("\n=== QC metrics of all T bucket clusters (median/mean) ===\n")
print(as.data.frame(summary_tab), row.names = FALSE)

cat("\n=== Focus: clusters 8/10/11/12 vs all other clusters overall ===\n")
meta$group <- ifelse(meta$cluster %in% c("8", "10", "11", "12"), "Problem clusters (8/10/11/12)", "Other normal T bucket clusters")
group_summary <- meta %>%
  group_by(group) %>%
  summarise(across(all_of(qc_cols), list(median = median, mean = mean), .names = "{.col}_{.fn}"),
            n_cells = n())
print(as.data.frame(group_summary), row.names = FALSE)

write.csv(summary_tab, file.path(PROJECT_ROOT, "rerun/07_fine_annotation/results/T_cluster_QC_by_cluster.csv"), row.names = FALSE)

cat("\nAll done, total elapsed:", format(Sys.time() - t0), "\n")
