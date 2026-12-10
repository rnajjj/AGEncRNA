# Purpose: fine annotation (Stage 6) of the clusters of each major class at the chosen resolution: SingleR (label.fine, the same 5 celldex reference sets,
# cluster mode) + FindAllMarkers (for manual marker checking); the two outputs form a comparison table for a human to decide the Sub_cell_type labels.
# The script does not decide the final labels automatically, consistent with the coarse annotation script 06 (marker evidence first, SingleR for cross-validation).
#
# Usage: Rscript 11_fine_annotation_generic.R <lineage_tag> <file_prefix> <resolution>
#   Example: Rscript 11_fine_annotation_generic.R T_cell Tcell 0.05
#      Rscript 11_fine_annotation_generic.R Monocyte Monocyte 0.02
#      Rscript 11_fine_annotation_generic.R NK_cell NK_cell 0.05
#      Rscript 11_fine_annotation_generic.R B_cell B_cell 0.05

# Data root (original workspace with the rds files and results/) is set by the AGENCRNA_ROOT environment variable; see configs/paths.example.env
PROJECT_ROOT <- Sys.getenv("AGENCRNA_ROOT")
if (!nzchar(PROJECT_ROOT)) stop("Please set the AGENCRNA_ROOT environment variable first")

library(Seurat)
library(SingleR)
library(celldex)
library(dplyr)

set.seed(42)
options(future.globals.maxSize = 4 * 1024^3)

args <- commandArgs(trailingOnly = TRUE)
lineage_tag <- args[1]
file_prefix <- args[2]
resolution  <- args[3]

in_path <- paste0(file.path(PROJECT_ROOT, "rerun/02_clisi_theta_select/results/fine_clustering/"), lineage_tag, "/", file_prefix, "_clustered.rds")
out_dir <- paste0(file.path(PROJECT_ROOT, "rerun/02_clisi_theta_select/results/fine_annotation/"), lineage_tag)
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

t0 <- Sys.time()
cat("=== Major class:", lineage_tag, " resolution =", resolution, "===\n")
cat("Start reading clustered object:", in_path, format(t0), "\n")
seurat_obj <- readRDS(in_path)
cat("Reading finished, elapsed:", format(Sys.time() - t0), ", cells:", ncol(seurat_obj), "\n")

res_col <- paste0("RNA_snn_res.", resolution)
stopifnot(res_col %in% colnames(seurat_obj@meta.data))
Idents(seurat_obj) <- res_col
n_clusters <- length(unique(Idents(seurat_obj)))
cat("Using", res_col, ", number of clusters:", n_clusters, "\n")
cluster_sizes <- table(Idents(seurat_obj))
write.csv(as.data.frame(cluster_sizes), file.path(out_dir, "cluster_sizes.csv"), row.names = FALSE)

# 1. SingleR (label.fine, cluster mode)
cat("\nLoading celldex reference sets...\n")
t_ref <- Sys.time()
ref_monaco        <- celldex::MonacoImmuneData()
ref_blueprint      <- celldex::BlueprintEncodeData()
ref_human_primary  <- celldex::HumanPrimaryCellAtlasData()
ref_dice           <- celldex::DatabaseImmuneCellExpressionData()
ref_novershtern     <- celldex::NovershternHematopoieticData()
ref_list <- list(Monaco = ref_monaco, Blueprint = ref_blueprint, HPCA = ref_human_primary,
                  DICE = ref_dice, Novershtern = ref_novershtern)
cat("Reference sets loaded, elapsed:", format(Sys.time() - t_ref), "\n")

cat("\nStart SingleR(label.fine, cluster mode)...\n")
t_sr <- Sys.time()
seurat_matrix <- GetAssayData(seurat_obj, layer = "data")
singleR_results <- SingleR(test = seurat_matrix, ref = ref_list,
                            labels = lapply(ref_list, function(ref) ref$label.fine),
                            clusters = Idents(seurat_obj))
cat("SingleR finished, elapsed:", format(Sys.time() - t_sr), "\n")
saveRDS(singleR_results, file.path(out_dir, "singleR_finelabel_raw.rds"))

singleR_by_cluster <- data.frame(
  cluster = rownames(singleR_results),
  singleR_fine_label = singleR_results$labels,
  singleR_fine_pruned = singleR_results$pruned.labels
)
write.csv(singleR_by_cluster, file.path(out_dir, "singleR_finelabel_by_cluster.csv"), row.names = FALSE)
cat("\n=== SingleR label.fine per cluster ===\n")
print(singleR_by_cluster)

# 2. FindAllMarkers (for manual marker checking)
cat("\nStart FindAllMarkers(only.pos=TRUE, min.pct=0.25, logfc.threshold=0.25)...\n")
t_fm <- Sys.time()
all_markers <- FindAllMarkers(seurat_obj, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25, test.use = "wilcox")
cat("FindAllMarkers finished, elapsed:", format(Sys.time() - t_fm), "\n")
write.csv(all_markers, file.path(out_dir, "findallmarkers_full.csv"), row.names = FALSE)

top10_markers <- all_markers %>% group_by(cluster) %>% slice_max(order_by = avg_log2FC, n = 10)
write.csv(top10_markers, file.path(out_dir, "findallmarkers_top10.csv"), row.names = FALSE)
cat("\n=== Top 10 marker genes per cluster ===\n")
print(as.data.frame(top10_markers[, c("cluster", "gene", "avg_log2FC", "pct.1", "pct.2")]))

# 3. Merge into a comparison table (SingleR + marker + cell count) for a human to decide the final Sub_cell_type
top3_genes <- top10_markers %>% group_by(cluster) %>% slice_head(n = 3) %>%
  summarise(top3_genes = paste(gene, collapse = ", "))
comparison <- singleR_by_cluster %>%
  left_join(top3_genes, by = "cluster") %>%
  left_join(as.data.frame(cluster_sizes) %>% rename(cluster = Var1, n_cells = Freq), by = "cluster") %>%
  arrange(desc(n_cells))
write.csv(comparison, file.path(out_dir, "fine_annotation_comparison.csv"), row.names = FALSE)
cat("\n=== Fine annotation comparison table (SingleR label.fine + top3 markers + cell count) ===\n")
print(comparison)

cat("\nAll done, total elapsed:", format(Sys.time() - t0), "\n")
