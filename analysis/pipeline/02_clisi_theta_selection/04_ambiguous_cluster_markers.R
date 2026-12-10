# Purpose: of the 18 clusters (res=0.05, theta=0 baseline), 6 clusters (5/9/10/12/13/16, 52,379 cells in total)
# show no clear signal for any classic lineage marker (CD3D/E, CD19/MS4A1, NCAM1/NKG7, CD14/FCGR3A, FCER1A, PPBP, HBB),
# so the lineage cannot be determined with this marker set. This script runs FindMarkers for each of these 6 clusters (vs all remaining cells),
# searching the whole transcriptome for differentially expressed genes to see whether other marker genes can help characterize them.
#
# Note: the presto package is not installed, so the default Seurat wilcox test is used (631k cells, run cluster by cluster rather than all 18 clusters together,
# to reduce computation; each cluster only needs one comparison against "all remaining cells", not pairwise comparison with the other 17 clusters).

# Data root (original workspace with the rds files and results/) is set by the AGENCRNA_ROOT environment variable; see configs/paths.example.env
PROJECT_ROOT <- Sys.getenv("AGENCRNA_ROOT")
if (!nzchar(PROJECT_ROOT)) stop("Please set the AGENCRNA_ROOT environment variable first")

library(Seurat)
library(dplyr)

set.seed(42)

in_path  <- file.path(PROJECT_ROOT, "rerun/02_clisi_theta_select/results/baseline_theta0_coarse_candidates.rds")
out_dir  <- file.path(PROJECT_ROOT, "rerun/02_clisi_theta_select/results")

ambiguous_clusters <- c("5", "9", "10", "12", "13", "16")

t0 <- Sys.time()
cat("Start reading saved object:", format(t0), "\n")
seurat_obj <- readRDS(in_path)
cat("Reading finished, elapsed:", format(Sys.time() - t0), "\n")

Idents(seurat_obj) <- "RNA_snn_res.0.05"

all_markers <- list()
for (cl in ambiguous_clusters) {
  t_cl <- Sys.time()
  cat("\n=== cluster", cl, "vs all remaining cells ===\n")
  n_cells <- sum(Idents(seurat_obj) == cl)
  cat("Cells in this cluster:", n_cells, "\n")

  markers <- FindMarkers(seurat_obj, ident.1 = cl, ident.2 = NULL,
                          only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25,
                          test.use = "wilcox")
  markers$gene <- rownames(markers)
  markers$cluster <- cl
  markers <- markers %>% arrange(desc(avg_log2FC))
  all_markers[[cl]] <- markers

  top20 <- head(markers, 20)
  cat("Top 20 genes (sorted by avg_log2FC):\n")
  print(top20[, c("gene", "avg_log2FC", "pct.1", "pct.2", "p_val_adj")])

  cat("Elapsed:", format(Sys.time() - t_cl), "\n")
}

combined <- do.call(rbind, all_markers)
write.csv(combined, file.path(out_dir, "ambiguous_clusters_markers_full.csv"), row.names = FALSE)

top20_combined <- do.call(rbind, lapply(all_markers, head, 20))
write.csv(top20_combined, file.path(out_dir, "ambiguous_clusters_markers_top20.csv"), row.names = FALSE)

cat("\nResults saved: ambiguous_clusters_markers_full.csv / ambiguous_clusters_markers_top20.csv\n")
cat("\nAll done, total elapsed:", format(Sys.time() - t0), "\n")
