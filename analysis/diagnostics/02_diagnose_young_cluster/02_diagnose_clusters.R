# Purpose: quantitatively diagnose which clusters in the stage-01 clustering result are "single-age / young-only" candidate clusters,
# and diagnose these candidate clusters on three aspects: batch composition, QC metrics, and marker genes,
# to decide whether they reflect real biology, residual batch signal, or low-quality cells that were not filtered out.

# Data root (original workspace with the rds files and results/) is set by the AGENCRNA_ROOT environment variable; see configs/paths.example.env
PROJECT_ROOT <- Sys.getenv("AGENCRNA_ROOT")
if (!nzchar(PROJECT_ROOT)) stop("Please set the AGENCRNA_ROOT environment variable first")

library(Seurat)
library(dplyr)
library(ggplot2)

in_path <- file.path(PROJECT_ROOT, "test/01_reproduce_original_clustering/results/reproduced_clustered_obj.rds")
out_dir <- file.path(PROJECT_ROOT, "test/02_diagnose_young_cluster/results")

t0 <- Sys.time()
cat("Start reading:", format(t0), "\n")
seurat_obj <- readRDS(in_path)
cat("Read complete, elapsed:", format(Sys.time() - t0), "\n")

md <- seurat_obj@meta.data
md$age_numeric <- suppressWarnings(as.numeric(as.character(md$age)))

## 1. Age distribution overview per cluster: mean, median, standard deviation, number of samples (people), and the personid with the highest sample share
cluster_age_summary <- md %>%
  group_by(seurat_clusters) %>%
  summarise(
    n_cells = n(),
    n_samples = n_distinct(sample_names),
    n_batches = n_distinct(exp_names),
    mean_age = mean(age_numeric, na.rm = TRUE),
    median_age = median(age_numeric, na.rm = TRUE),
    sd_age = sd(age_numeric, na.rm = TRUE),
    min_age = min(age_numeric, na.rm = TRUE),
    max_age = max(age_numeric, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  arrange(mean_age)

write.csv(cluster_age_summary, file.path(out_dir, "cluster_age_summary.csv"), row.names = FALSE)

## 2. Concentration of samples (sample_names) / batches (exp_names) within each cluster:
##    If >=80% of the cells in a cluster come from the same sample_names or exp_names, it is highly suspicious of "residual batch signal"
cluster_sample_concentration <- md %>%
  count(seurat_clusters, sample_names) %>%
  group_by(seurat_clusters) %>%
  mutate(pct = n / sum(n) * 100) %>%
  slice_max(pct, n = 1) %>%
  ungroup() %>%
  rename(top_sample = sample_names, top_sample_pct = pct, top_sample_n = n)

cluster_batch_concentration <- md %>%
  count(seurat_clusters, exp_names) %>%
  group_by(seurat_clusters) %>%
  mutate(pct = n / sum(n) * 100) %>%
  slice_max(pct, n = 1) %>%
  ungroup() %>%
  rename(top_batch = exp_names, top_batch_pct = pct, top_batch_n = n)

cluster_concentration <- cluster_age_summary %>%
  select(seurat_clusters, n_cells, n_samples, n_batches, mean_age, median_age, sd_age) %>%
  left_join(cluster_sample_concentration, by = "seurat_clusters") %>%
  left_join(cluster_batch_concentration, by = "seurat_clusters") %>%
  arrange(desc(top_sample_pct))

write.csv(cluster_concentration, file.path(out_dir, "cluster_sample_batch_concentration.csv"), row.names = FALSE)

## 3. Define candidate clusters: clusters with very small age SD (nearly a single age / single person) and high sample concentration
##    Criteria: sd_age < 5 (almost the same age) and top_sample_pct > 50 (more than half from a single sample)
candidate_clusters <- cluster_concentration %>%
  filter(sd_age < 5 | top_sample_pct > 50) %>%
  arrange(mean_age)

write.csv(candidate_clusters, file.path(out_dir, "candidate_suspicious_clusters.csv"), row.names = FALSE)

cat("Candidate suspicious clusters (single age / highly sample-concentrated):\n")
print(candidate_clusters)

## 4. Compare QC metrics for candidate clusters: candidate clusters vs the remaining cells (with global medians listed as reference)
qc_cols <- c("nCount_RNA", "nFeature_RNA", "percent.mt")
md$cluster_group <- ifelse(md$seurat_clusters %in% candidate_clusters$seurat_clusters,
                            as.character(md$seurat_clusters), "other")

qc_summary <- md %>%
  group_by(cluster_group) %>%
  summarise(
    n = n(),
    median_nCount = median(nCount_RNA, na.rm = TRUE),
    median_nFeature = median(nFeature_RNA, na.rm = TRUE),
    median_percent_mt = median(percent.mt, na.rm = TRUE),
    mean_percent_mt = mean(percent.mt, na.rm = TRUE),
    pct_singlet = mean(class_col == "Singlet", na.rm = TRUE) * 100,
    .groups = "drop"
  ) %>%
  arrange(cluster_group)

write.csv(qc_summary, file.path(out_dir, "candidate_clusters_qc_summary.csv"), row.names = FALSE)
cat("\nQC metric comparison (candidate clusters vs other):\n")
print(qc_summary)

## 5. Violin plots of QC metrics, candidate clusters vs the remaining cells
if (nrow(candidate_clusters) > 0) {
  seurat_obj$cluster_group <- md$cluster_group
  for (feat in qc_cols) {
    p <- VlnPlot(seurat_obj, features = feat, group.by = "cluster_group", pt.size = 0) +
      ggtitle(paste("QC:", feat, "- candidate clusters vs other"))
    ggsave(file.path(out_dir, paste0("vln_", feat, "_candidates_vs_other.png")), p, width = 10, height = 6, dpi = 300)
  }
}

## 6. Marker genes: each candidate cluster vs all remaining cells
if (nrow(candidate_clusters) > 0) {
  Idents(seurat_obj) <- seurat_obj$seurat_clusters
  DefaultAssay(seurat_obj) <- "RNA"
  marker_list <- list()
  for (cl in candidate_clusters$seurat_clusters) {
    cat("Computing marker genes for cluster", cl, "...\n")
    markers <- tryCatch(
      FindMarkers(seurat_obj, ident.1 = cl, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.5),
      error = function(e) { cat("  Failed:", conditionMessage(e), "\n"); NULL }
    )
    if (!is.null(markers)) {
      markers$cluster <- cl
      markers$gene <- rownames(markers)
      marker_list[[as.character(cl)]] <- markers
      write.csv(markers, file.path(out_dir, paste0("markers_cluster_", cl, ".csv")), row.names = TRUE)
    }
  }
  if (length(marker_list) > 0) {
    all_markers <- do.call(rbind, marker_list)
    write.csv(all_markers, file.path(out_dir, "all_candidate_cluster_markers.csv"), row.names = FALSE)
  }
}

cat("\nAll done, total elapsed:", format(Sys.time() - t0), "\n")
