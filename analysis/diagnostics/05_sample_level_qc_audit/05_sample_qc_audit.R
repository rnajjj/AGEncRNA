# 目的：以样本(sample_names)为单位，统计全部121个样本的QC指标分布
# (percent.mt / nCount_RNA / nFeature_RNA)，系统性排查是否有样本存在
# 跟batch 109(SRR21728214/292/294)类似的"处理流程异常"信号(尤其是percent.mt异常趋近0)，
# 而不是仅依赖聚类结果间接反推。

# 数据根目录（原始工作区，含 rds 与 results/）由环境变量 AGENCRNA_ROOT 指定，见 configs/paths.example.env
PROJECT_ROOT <- Sys.getenv("AGENCRNA_ROOT")
if (!nzchar(PROJECT_ROOT)) stop("请先设置环境变量 AGENCRNA_ROOT")

library(Seurat)
library(dplyr)
library(ggplot2)

in_path <- file.path(PROJECT_ROOT, "test/01_reproduce_original_clustering/results/reproduced_clustered_obj.rds")
out_dir <- file.path(PROJECT_ROOT, "test/05_sample_level_qc_audit/results")

t0 <- Sys.time()
cat("开始读取:", format(t0), "\n")
seurat_obj <- readRDS(in_path)
cat("读取完成，用时:", format(Sys.time() - t0), "\n")

md <- seurat_obj@meta.data
md$age_numeric <- suppressWarnings(as.numeric(as.character(md$age)))

## 1. 按样本汇总QC指标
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

cat("\n共", nrow(sample_qc), "个样本\n")
cat("全体样本 median_percent_mt 的分布:\n")
print(summary(sample_qc$median_percent_mt))

## 2. 标记可疑样本：median_percent_mt 极低（<0.5%，全体中位数一般在几个百分点）
##    或者 pct_cells_mt_eq_0 很高（这个样本里大比例细胞percent.mt精确为0）
suspicious_samples <- sample_qc %>%
  filter(median_percent_mt < 0.5 | pct_cells_mt_eq_0 > 50) %>%
  arrange(median_percent_mt)

write.csv(suspicious_samples, file.path(out_dir, "suspicious_samples_low_mt.csv"), row.names = FALSE)

cat("\n可疑样本 (median percent.mt < 0.5% 或 >50%细胞percent.mt精确为0):\n")
print(suspicious_samples, n = Inf)

## 3. 可视化：每个样本的 median percent.mt，按批次(exp_names)上色，标出可疑样本
sample_qc$suspicious <- sample_qc$sample_names %in% suspicious_samples$sample_names
sample_qc$sample_names <- factor(sample_qc$sample_names, levels = sample_qc$sample_names[order(sample_qc$median_percent_mt)])

p1 <- ggplot(sample_qc, aes(x = sample_names, y = median_percent_mt, color = suspicious)) +
  geom_point(size = 2) +
  scale_color_manual(values = c("FALSE" = "grey50", "TRUE" = "red")) +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, size = 5)) +
  labs(title = "每个样本的中位数percent.mt (红色=可疑样本)", x = "样本", y = "median percent.mt (%)")
ggsave(file.path(out_dir, "sample_median_percent_mt.png"), p1, width = 20, height = 6, dpi = 300)

## 4. 同样方式看一下 nCount / nFeature 是否也有类似的样本级异常（作为独立QC维度）
p2 <- ggplot(sample_qc, aes(x = sample_names, y = median_nFeature, color = suspicious)) +
  geom_point(size = 2) +
  scale_color_manual(values = c("FALSE" = "grey50", "TRUE" = "red")) +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, size = 5)) +
  labs(title = "每个样本的中位数nFeature_RNA (红色=percent.mt可疑样本)", x = "样本", y = "median nFeature_RNA")
ggsave(file.path(out_dir, "sample_median_nFeature.png"), p2, width = 20, height = 6, dpi = 300)

p3 <- ggplot(sample_qc, aes(x = sample_names, y = median_nCount, color = suspicious)) +
  geom_point(size = 2) +
  scale_color_manual(values = c("FALSE" = "grey50", "TRUE" = "red")) +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, size = 5)) +
  labs(title = "每个样本的中位数nCount_RNA (红色=percent.mt可疑样本)", x = "样本", y = "median nCount_RNA")
ggsave(file.path(out_dir, "sample_median_nCount.png"), p3, width = 20, height = 6, dpi = 300)

cat("\n全部完成，总用时:", format(Sys.time() - t0), "\n")
