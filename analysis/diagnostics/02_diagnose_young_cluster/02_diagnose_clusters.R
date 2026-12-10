# 目的：量化诊断01阶段聚类结果中，哪些簇是"年龄单一/年轻独有"的候选簇，
# 并对这些候选簇做批次构成、QC指标、marker基因三方面诊断，
# 判断是真实生物学、批次残留信号、还是低质量细胞未滤干净。

# 数据根目录（原始工作区，含 rds 与 results/）由环境变量 AGENCRNA_ROOT 指定，见 configs/paths.example.env
PROJECT_ROOT <- Sys.getenv("AGENCRNA_ROOT")
if (!nzchar(PROJECT_ROOT)) stop("请先设置环境变量 AGENCRNA_ROOT")

library(Seurat)
library(dplyr)
library(ggplot2)

in_path <- file.path(PROJECT_ROOT, "test/01_reproduce_original_clustering/results/reproduced_clustered_obj.rds")
out_dir <- file.path(PROJECT_ROOT, "test/02_diagnose_young_cluster/results")

t0 <- Sys.time()
cat("开始读取:", format(t0), "\n")
seurat_obj <- readRDS(in_path)
cat("读取完成，用时:", format(Sys.time() - t0), "\n")

md <- seurat_obj@meta.data
md$age_numeric <- suppressWarnings(as.numeric(as.character(md$age)))

## 1. 每个簇的年龄分布概况：均值、中位数、标准差、样本(人)数、样本占比最高的personid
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

## 2. 每个簇内，样本(sample_names)/批次(exp_names)的集中度：
##    如果一个簇里 >=80% 的细胞来自同一个 sample_names 或 exp_names，高度可疑"批次残留"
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

## 3. 圈定候选簇：年龄标准差很小(几乎单一年龄/单一人) 且样本集中度高的簇
##    标准：sd_age < 5 (几乎是同一年龄) 且 top_sample_pct > 50 (一半以上来自单个样本)
candidate_clusters <- cluster_concentration %>%
  filter(sd_age < 5 | top_sample_pct > 50) %>%
  arrange(mean_age)

write.csv(candidate_clusters, file.path(out_dir, "candidate_suspicious_clusters.csv"), row.names = FALSE)

cat("候选可疑簇 (年龄单一/样本高度集中):\n")
print(candidate_clusters)

## 4. 对候选簇做QC指标对比：候选簇 vs 其余细胞（同时列出全局中位数做参照）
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
cat("\nQC指标对比 (候选簇 vs other):\n")
print(qc_summary)

## 5. QC指标的小提琴图，候选簇 vs 其余细胞
if (nrow(candidate_clusters) > 0) {
  seurat_obj$cluster_group <- md$cluster_group
  for (feat in qc_cols) {
    p <- VlnPlot(seurat_obj, features = feat, group.by = "cluster_group", pt.size = 0) +
      ggtitle(paste("QC:", feat, "- candidate clusters vs other"))
    ggsave(file.path(out_dir, paste0("vln_", feat, "_candidates_vs_other.png")), p, width = 10, height = 6, dpi = 300)
  }
}

## 6. Marker基因：每个候选簇 vs 其余所有细胞
if (nrow(candidate_clusters) > 0) {
  Idents(seurat_obj) <- seurat_obj$seurat_clusters
  DefaultAssay(seurat_obj) <- "RNA"
  marker_list <- list()
  for (cl in candidate_clusters$seurat_clusters) {
    cat("正在计算簇", cl, "的marker基因...\n")
    markers <- tryCatch(
      FindMarkers(seurat_obj, ident.1 = cl, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.5),
      error = function(e) { cat("  失败:", conditionMessage(e), "\n"); NULL }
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

cat("\n全部完成，总用时:", format(Sys.time() - t0), "\n")
