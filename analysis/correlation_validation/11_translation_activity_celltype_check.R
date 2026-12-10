# 第11步(任务2/D)：跟任务1同一个逻辑，换到细胞类型层面——如果"核糖体产能"这个
# 中间变量在起作用，翻译更活跃的细胞类型(如浆细胞这种大量合成抗体的分泌型细胞)
# 关联强度该更强，安静的细胞类型(如naive细胞)该更弱。
#
# 翻译活跃度定义：每个分析单元(细胞类型)，用GOBP_CYTOPLASMIC_TRANSLATION基因集
# (跟任务1同一个参照集，保持口径一致)在mRNA背景池里的成员基因，取跨donor的平均
# logCPM(未做z-score，因为这里要比的是单元之间的绝对表达水平差异，不是单元内部
# 跨donor的相对变化)，作为该细胞类型的翻译活跃度代理。
#
# 关联强度：复用07号脚本的real_lncRNA_pathway.csv，对9个目标lncRNA在每个单元内
# 取|spearman_r|中位数，得到每个单元一个"关联强度"值。
#
# 检验：翻译活跃度(n=11个单元) vs 关联强度(n=11个单元)的Spearman相关。
# 明确的局限性：只有11个数据点，统计功效很低，这一步做出来大概率只能算趋势佐证，
# 不能单独下结论。

# 数据根目录（原始工作区，含 rds 与 results/）由环境变量 AGENCRNA_ROOT 指定，见 configs/paths.example.env
PROJECT_ROOT <- Sys.getenv("AGENCRNA_ROOT")
if (!nzchar(PROJECT_ROOT)) stop("请先设置环境变量 AGENCRNA_ROOT")

suppressPackageStartupMessages({
  library(msigdbr)
  library(edgeR)
  library(dplyr)
})

TARGET_LNCRNA <- c("ZFAS1", "SNHG6", "SNHG7", "DANCR", "GAS5", "NEAT1",
                    "SNHG3", "SNHG5", "SNHG12")
TRANSLATION_REF_GS <- "GOBP_CYTOPLASMIC_TRANSLATION"

PROGRESS_FILE <- file.path(PROJECT_ROOT, "corre_test/logs/11_progress.txt")
write_progress <- function(msg) {
  cat(sprintf("[%s] %s\n", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), msg),
      file = PROGRESS_FILE, append = TRUE)
}
cat("", file = PROGRESS_FILE)
write_progress("脚本启动")

gobp <- msigdbr(species = "Homo sapiens", collection = "C5", subcollection = "GO:BP")
translation_genes <- unique(gobp$gene_symbol[gobp$gs_name == TRANSLATION_REF_GS])
write_progress(sprintf("翻译参照基因集: %d个基因", length(translation_genes)))

res_dir <- file.path(PROJECT_ROOT, "corre_test/results/clean_residuals")
out_dir <- file.path(PROJECT_ROOT, "corre_test/results/pathway_correlation")
units_summary <- read.csv(file.path(PROJECT_ROOT, "corre_test/results/clean_residuals_summary.csv"))
units <- units_summary$analysis_unit

raw <- readRDS(file.path(PROJECT_ROOT, "rerun/09_aging_ncRNA/results/pseudobulk/pseudobulk_all.rds"))

# 1. 每个单元的翻译活跃度(绝对logCPM水平，用TMM归一化的logCPM，跟06号脚本口径一致)
translation_activity <- list()
for (u in units) {
  unit_tag <- gsub("[^A-Za-z0-9]+", "_", u)
  gl <- readRDS(file.path(res_dir, paste0(unit_tag, "_gene_lists.rds")))
  dm2 <- gl$donor_meta
  mrna_genes <- gl$mrna_genes

  pb2 <- raw$pseudobulk[[u]][, dm2$personid, drop = FALSE]
  y <- DGEList(counts = pb2, samples = dm2)
  keep_g <- rownames(pb2) %in% mrna_genes
  y <- y[keep_g, , keep.lib.sizes = FALSE]
  y <- calcNormFactors(y, method = "TMM")
  logcpm <- cpm(y, log = TRUE)

  genes_here <- intersect(translation_genes, rownames(logcpm))
  activity_per_donor <- colMeans(logcpm[genes_here, , drop = FALSE])
  translation_activity[[u]] <- data.frame(
    analysis_unit = u, n_translation_genes = length(genes_here),
    mean_translation_logcpm = mean(activity_per_donor)
  )
  write_progress(sprintf("%s: 翻译活跃度=%.3f (n=%d个翻译基因, %d个捐献者)",
                          u, mean(activity_per_donor), length(genes_here), ncol(logcpm)))
}
activity_tbl <- do.call(rbind, translation_activity)

# 2. 每个单元的关联强度(9个目标lncRNA的|r|中位数)
pathway_dir <- file.path(PROJECT_ROOT, "corre_test/results/pathway_correlation")
real_files <- list.files(pathway_dir, pattern = "_real_lncRNA_pathway\\.csv$", full.names = TRUE)
target_rows <- list()
for (f in real_files) {
  df <- read.csv(f)
  df_sub <- df[df$lncRNA_gene %in% TARGET_LNCRNA, ]
  if (nrow(df_sub) > 0) target_rows[[f]] <- df_sub
}
all_target <- do.call(rbind, target_rows)

assoc_tbl <- all_target %>%
  group_by(analysis_unit) %>%
  summarise(median_abs_r = median(abs(spearman_r)), n_tests = n(), .groups = "drop")

merged <- merge(activity_tbl, assoc_tbl, by = "analysis_unit")
merged <- merged[order(-merged$mean_translation_logcpm), ]
write.csv(merged, file.path(out_dir, "translation_activity_celltype_check_data.csv"), row.names = FALSE)

# 3. 总体检验(n=11个单元)
ct_overall <- cor.test(merged$mean_translation_logcpm, merged$median_abs_r,
                        method = "spearman", exact = FALSE)
write_progress(sprintf("总体检验: rho=%.3f, p=%.4f", unname(ct_overall$estimate), ct_overall$p.value))

# 4. 分lncRNA的描述性版本(每个基因n=11，仅作趋势参考，不做多重检验校正意义解读)
per_gene_rows <- list()
for (g in TARGET_LNCRNA) {
  sub <- all_target[all_target$lncRNA_gene == g, ] %>%
    group_by(analysis_unit) %>%
    summarise(median_abs_r = median(abs(spearman_r)), .groups = "drop")
  sub_merged <- merge(activity_tbl[, c("analysis_unit", "mean_translation_logcpm")], sub, by = "analysis_unit")
  if (nrow(sub_merged) < 5) next
  ct_g <- cor.test(sub_merged$mean_translation_logcpm, sub_merged$median_abs_r,
                    method = "spearman", exact = FALSE)
  per_gene_rows[[g]] <- data.frame(lncRNA_gene = g, n_units = nrow(sub_merged),
                                    spearman_rho = unname(ct_g$estimate), p_value = ct_g$p.value)
}
per_gene_tbl <- do.call(rbind, per_gene_rows)
per_gene_tbl <- per_gene_tbl[order(-per_gene_tbl$spearman_rho), ]
write.csv(per_gene_tbl, file.path(out_dir, "translation_activity_celltype_per_gene.csv"), row.names = FALSE)

write_progress("全部完成")

summary_txt <- file.path(out_dir, "translation_activity_celltype_summary_readable.txt")
sink(summary_txt, split = TRUE)
cat("=== 细胞类型翻译活跃度 vs 关联强度 ===\n\n")
cat("各单元数据(按翻译活跃度降序):\n")
print(merged, row.names = FALSE)
cat(sprintf("\n总体Spearman: rho=%.3f, p=%.4f (n=%d个细胞类型)\n",
            unname(ct_overall$estimate), ct_overall$p.value, nrow(merged)))
cat("\n分lncRNA描述性结果(n=11，仅趋势参考):\n")
print(per_gene_tbl, row.names = FALSE)
cat("\n完成。\n")
sink()
