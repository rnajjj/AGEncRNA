# Purpose: at the sample (sample_names) level, summarize the QC metric distributions of all 121 samples
# (percent.mt / nCount_RNA / nFeature_RNA), and systematically check whether any sample has
# a "processing pipeline anomaly" signal similar to batch 109 (SRR21728214/292/294) (especially percent.mt abnormally close to 0),
# rather than relying only on indirect inference from the clustering results.

# Data root (original workspace with the rds files and results/) is set by the AGENCRNA_ROOT environment variable; see configs/paths.example.env
PROJECT_ROOT <- Sys.getenv("AGENCRNA_ROOT")
if (!nzchar(PROJECT_ROOT)) stop("Please set the AGENCRNA_ROOT environment variable first")

library(Seurat)
library(dplyr)
library(ggplot2)

in_path <- file.path(PROJECT_ROOT, "test/01_reproduce_original_clustering/results/reproduced_clustered_obj.rds")
out_dir <- file.path(PROJECT_ROOT, "test/05_sample_level_qc_audit/results")

t0 <- Sys.time()
cat("Start reading:", format(t0), "\n")
seurat_obj <- readRDS(in_path)
cat("Read complete, elapsed:", format(Sys.time() - t0), "\n")

md <- seurat_obj@meta.data
md$age_numeric <- suppressWarnings(as.numeric(as.character(md$age)))

## 1. Summarize QC metrics by sample
sample_qc <- md %>%
  group_by(sample_names) %>%
  summarise(
    exp_names = dplyr::first(exp_names),
    personid = dplyr::first(personid),
    age = dplyr::first(age_numeric),
    gender = dplyr::first(gender),
    n_cells = n(),
    median_nCount = median(nCount_RNA, na.rm = TRUE),
    median_nFeature = median(nFeature_RNA, na.rm = TRUE),
    median_percent_mt = median(percent.mt, na.rm = TRUE),
    mean_percent_mt = mean(percent.mt, na.rm = TRUE),
    max_percent_mt = max(percent.mt, na.rm = TRUE),
    pct_cells_mt_eq_0 = mean(percent.mt == 0, na.rm = TRUE) * 100,
    .groups = "drop"
  ) %>%
  arrange(median_percent_mt)

write.csv(sample_qc, file.path(out_dir, "sample_level_qc_summary.csv"), row.names = FALSE)

cat("\nIn total", nrow(sample_qc), "samples\n")
cat("Distribution of median_percent_mt across all samples:\n")
print(summary(sample_qc$median_percent_mt))

## 2. Flag suspicious samples: very low median_percent_mt (<0.5%; the overall median is typically a few percent)
##    or very high pct_cells_mt_eq_0 (a large fraction of cells in the sample have percent.mt of exactly 0)
suspicious_samples <- sample_qc %>%
  filter(median_percent_mt < 0.5 | pct_cells_mt_eq_0 > 50) %>%
  arrange(median_percent_mt)

write.csv(suspicious_samples, file.path(out_dir, "suspicious_samples_low_mt.csv"), row.names = FALSE)

cat("\nSuspicious samples (median percent.mt < 0.5% or >50% of cells with percent.mt exactly 0):\n")
print(suspicious_samples, n = Inf)

## 3. Visualization: median percent.mt per sample, colored by batch (exp_names), with suspicious samples highlighted
sample_qc$suspicious <- sample_qc$sample_names %in% suspicious_samples$sample_names
sample_qc$sample_names <- factor(sample_qc$sample_names, levels = sample_qc$sample_names[order(sample_qc$median_percent_mt)])

p1 <- ggplot(sample_qc, aes(x = sample_names, y = median_percent_mt, color = suspicious)) +
  geom_point(size = 2) +
  scale_color_manual(values = c("FALSE" = "grey50", "TRUE" = "red")) +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, size = 5)) +
  labs(title = "Median percent.mt per sample (red = suspicious samples)", x = "Sample", y = "median percent.mt (%)")
ggsave(file.path(out_dir, "sample_median_percent_mt.png"), p1, width = 20, height = 6, dpi = 300)

## 4. Look at nCount / nFeature the same way for similar sample-level anomalies (as an independent QC dimension)
p2 <- ggplot(sample_qc, aes(x = sample_names, y = median_nFeature, color = suspicious)) +
  geom_point(size = 2) +
  scale_color_manual(values = c("FALSE" = "grey50", "TRUE" = "red")) +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, size = 5)) +
  labs(title = "Median nFeature_RNA per sample (red = samples with suspicious percent.mt)", x = "Sample", y = "median nFeature_RNA")
ggsave(file.path(out_dir, "sample_median_nFeature.png"), p2, width = 20, height = 6, dpi = 300)

p3 <- ggplot(sample_qc, aes(x = sample_names, y = median_nCount, color = suspicious)) +
  geom_point(size = 2) +
  scale_color_manual(values = c("FALSE" = "grey50", "TRUE" = "red")) +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, size = 5)) +
  labs(title = "Median nCount_RNA per sample (red = samples with suspicious percent.mt)", x = "Sample", y = "median nCount_RNA")
ggsave(file.path(out_dir, "sample_median_nCount.png"), p3, width = 20, height = 6, dpi = 300)

cat("\nAll done, total elapsed:", format(Sys.time() - t0), "\n")
