# Purpose: annotate the 18 clusters (res=0.05, theta=0 baseline) at the major-class level (L1), using SingleR as an authoritative tool
# to cross-check the manual interpretation based on classic marker genes (see 03_coarse_marker_dotplot.R + 04_ambiguous_cluster_markers.R).
#
# Note: the clustering used here is the one in the baseline theta=0 space from Stage 1.5 (cLISI theta selection),
# not the formal global clustering after theta is finally chosen in Stage 2 of plan.log. The user asked for a first version of the major-class annotation + split by major class now,
# for use in the next fine annotation step; after Stage 1.5/2 is done, if the final theta differs a lot from baseline, this script may need to be rerun.
#
# Reference datasets: reuse the 5 celldex reference sets used in Rscript/fenxiNew.R (Monaco/Blueprint/HPCA/DICE/Novershtern),
# SingleR uses cluster mode (clusters=Idents(...)) to score by aggregating per cluster, not per cell (per-cell on 631k cells with 5 reference sets is too slow).

# Data root (original workspace with the rds files and results/) is set by the AGENCRNA_ROOT environment variable; see configs/paths.example.env
PROJECT_ROOT <- Sys.getenv("AGENCRNA_ROOT")
if (!nzchar(PROJECT_ROOT)) stop("Please set the AGENCRNA_ROOT environment variable first")

library(Seurat)
library(SingleR)
library(celldex)
library(dplyr)

set.seed(42)

in_path  <- file.path(PROJECT_ROOT, "rerun/02_clisi_theta_select/results/baseline_theta0_coarse_candidates.rds")
out_dir  <- file.path(PROJECT_ROOT, "rerun/02_clisi_theta_select/results")

t0 <- Sys.time()
cat("Start reading saved object:", format(t0), "\n")
seurat_obj <- readRDS(in_path)
cat("Reading finished, elapsed:", format(Sys.time() - t0), "\n")

Idents(seurat_obj) <- "RNA_snn_res.0.05"
cat("Number of clusters:", length(unique(Idents(seurat_obj))), "\n")

# 1. Load the 5 celldex reference sets
cat("\nLoading celldex reference sets...\n")
t_ref <- Sys.time()
ref_monaco       <- celldex::MonacoImmuneData()
ref_blueprint     <- celldex::BlueprintEncodeData()
ref_human_primary <- celldex::HumanPrimaryCellAtlasData()
ref_dice          <- celldex::DatabaseImmuneCellExpressionData()
ref_novershtern    <- celldex::NovershternHematopoieticData()
ref_list <- list(Monaco = ref_monaco, Blueprint = ref_blueprint, HPCA = ref_human_primary,
                  DICE = ref_dice, Novershtern = ref_novershtern)
cat("Reference sets loaded, elapsed:", format(Sys.time() - t_ref), "\n")

# 2. Extract the expression matrix and run SingleR per cluster (cluster mode, much faster)
cat("\nStart SingleR (cluster mode) annotation...\n")
t_sr <- Sys.time()
seurat_matrix <- GetAssayData(seurat_obj, layer = "data")

singleR_results <- SingleR(test = seurat_matrix, ref = ref_list,
                            labels = lapply(ref_list, function(ref) ref$label.main),
                            clusters = Idents(seurat_obj))
cat("SingleR finished, elapsed:", format(Sys.time() - t_sr), "\n")
saveRDS(singleR_results, file.path(out_dir, "singleR_results_raw.rds"))
cat("Raw SingleR results saved (so the expensive classification step need not be rerun if a later step fails): singleR_results_raw.rds\n")

singleR_by_cluster <- data.frame(
  cluster = rownames(singleR_results),
  singleR_label = singleR_results$labels,
  singleR_pruned_label = singleR_results$pruned.labels
)
write.csv(singleR_by_cluster, file.path(out_dir, "singleR_cluster_labels.csv"), row.names = FALSE)
cat("\n=== SingleR label per cluster ===\n")
print(singleR_by_cluster)

# 3. Manual marker-gene interpretation (conclusions from the 03/04 scripts), the main basis for the final L1 labels
marker_based_L1 <- c(
  "0" = "T cell", "3" = "T cell", "6" = "T cell", "8" = "T cell",
  "2" = "NK cell",
  "4" = "B cell", "7" = "B cell",
  "1" = "Monocyte", "11" = "Monocyte", "14" = "Monocyte",
  "15" = "Platelet",
  "17" = "RBC/Erythroid",
  "13" = "pDC",
  "16" = "Basophil/Mast",
  "5" = "Unclassified_technical", "9" = "Unclassified_technical",
  "10" = "Unclassified_technical", "12" = "Unclassified_technical"
)

comparison <- singleR_by_cluster
comparison$marker_based_L1 <- marker_based_L1[as.character(comparison$cluster)]
cluster_sizes <- table(Idents(seurat_obj))
comparison$n_cells <- as.integer(cluster_sizes[as.character(comparison$cluster)])
comparison <- comparison[order(-comparison$n_cells), ]
write.csv(comparison, file.path(out_dir, "coarse_L1_marker_vs_singleR_comparison.csv"), row.names = FALSE)
cat("\n=== marker interpretation vs SingleR comparison table (sorted by cell count, descending) ===\n")
print(comparison)

# 4. The final Cell_Type_L1 uses the marker-based result (better supported, see the differential expression evidence in scripts 03/04),
#    the SingleR result serves as a cross-validation reference and is written to meta.data for manual review; it does not automatically overwrite the marker-based interpretation
seurat_obj$Cell_Type_L1 <- unname(marker_based_L1[as.character(Idents(seurat_obj))])
cat("\nCell_Type_L1 distribution:\n")
print(table(seurat_obj$Cell_Type_L1))

saveRDS(seurat_obj, file.path(out_dir, "baseline_theta0_coarse_annotated.rds"))
cat("\nSaved:", file.path(out_dir, "baseline_theta0_coarse_annotated.rds"), "\n")

cat("\nAll done, total elapsed:", format(Sys.time() - t0), "\n")
