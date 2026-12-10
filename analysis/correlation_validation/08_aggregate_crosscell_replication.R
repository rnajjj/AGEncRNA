# MVP方案后续第一步：汇总07号脚本11个单元的通路层面结果，做跨细胞类型复现检验。
# 背景：没有外部队列可以交叉验证，跨细胞类型复现(同一lncRNA-通路关系在多个免疫细胞
# 类型里方向一致、显著)是当前能拿到的最强内部验证——比单个细胞类型内部的统计显著性
# 更能排除"某个细胞类型特有的技术噪音/巧合"这种可能性。
#
# 做法：
# 1. 汇总全部11个单元的real_lncRNA_pathway.csv(FDR<0.05的行)
# 2. 按(lncRNA_gene, pathway)分组，统计：在多少个细胞类型里FDR<0.05、方向(正/负)是否一致、
#    平均效应量、具体是哪些细胞类型
# 3. 按复现细胞类型数排序，输出候选清单，重点看复现数>=2且方向一致的组合

# 数据根目录（原始工作区，含 rds 与 results/）由环境变量 AGENCRNA_ROOT 指定，见 configs/paths.example.env
PROJECT_ROOT <- Sys.getenv("AGENCRNA_ROOT")
if (!nzchar(PROJECT_ROOT)) stop("请先设置环境变量 AGENCRNA_ROOT")

suppressPackageStartupMessages({
  library(dplyr)
})

pathway_dir <- file.path(PROJECT_ROOT, "corre_test/results/pathway_correlation")
out_dir <- pathway_dir

real_files <- list.files(pathway_dir, pattern = "_real_lncRNA_pathway\\.csv$", full.names = TRUE)
cat(sprintf("找到%d个单元的真实分析结果文件\n", length(real_files)))

all_real <- do.call(rbind, lapply(real_files, function(f) {
  df <- read.csv(f)
  df$sign <- sign(df$spearman_r)
  df
}))
cat(sprintf("汇总后总行数(全部lncRNA x 通路 x 细胞类型组合): %d\n", nrow(all_real)))

sig <- all_real[all_real$FDR < 0.05, ]
cat(sprintf("FDR<0.05的行数: %d (%.1f%%)\n\n", nrow(sig), 100 * nrow(sig) / nrow(all_real)))

# 按(lncRNA, pathway)聚合
agg <- sig %>%
  group_by(lncRNA_gene, pathway) %>%
  summarise(
    n_celltypes_significant = n(),
    celltypes = paste(analysis_unit, collapse = " | "),
    signs = paste(unique(sign), collapse = ","),
    sign_consistent = length(unique(sign)) == 1,
    mean_abs_r = mean(abs(spearman_r)),
    min_FDR = min(FDR),
    .groups = "drop"
  ) %>%
  arrange(desc(n_celltypes_significant), desc(mean_abs_r))

write.csv(agg, file.path(out_dir, "crosscell_replication_summary.csv"), row.names = FALSE)

cat("=== 复现次数分布(在多少个细胞类型里FDR<0.05) ===\n")
print(table(agg$n_celltypes_significant))

cat("\n=== 复现>=2个细胞类型、且方向一致的候选数 ===\n")
robust <- agg[agg$n_celltypes_significant >= 2 & agg$sign_consistent, ]
cat(sprintf("%d个lncRNA-通路组合\n", nrow(robust)))
write.csv(robust, file.path(out_dir, "crosscell_replication_robust_candidates.csv"), row.names = FALSE)

cat("\n=== 复现程度最高的前20个组合 ===\n")
print(head(agg, 20), row.names = FALSE)

# 额外视角：哪些lncRNA本身跨多个通路都稳定复现(可能是"多面手"调控因子)
lnc_summary <- robust %>%
  group_by(lncRNA_gene) %>%
  summarise(n_pathways_robust = n(), max_celltypes = max(n_celltypes_significant), .groups = "drop") %>%
  arrange(desc(n_pathways_robust), desc(max_celltypes))
write.csv(lnc_summary, file.path(out_dir, "crosscell_replication_by_lncRNA.csv"), row.names = FALSE)

cat("\n=== 跨细胞类型稳定复现的lncRNA排行(前20) ===\n")
print(head(lnc_summary, 20), row.names = FALSE)

cat("\n完成。\n")
