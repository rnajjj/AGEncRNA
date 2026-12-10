# 第12步：检验"丰度/统计功效"这个替代解释——广谱显著(n_pathways_robust高)是不是
# 单纯因为这个lncRNA本身表达量高、检出率高、测得准，而不是任何特定的生物学机制
# (snoRNA宿主假说已经被任务1/2/4否证，这是收尾前最后一个要排查的候选解释)。
#
# 方法：对全部被测过的lncRNA(不止1592个有robust记录的，没有任何robust通路的也
# 算n_pathways_robust=0，一起纳入)，计算：
#   (a) 平均logCPM表达量(跨该基因出现过的全部单元、全部donor取平均)
#   (b) 平均检出率(跨该基因出现过的全部单元取平均，检出率定义跟03号脚本一致:
#       raw count>0的donor比例)
#   (c) 出现在多少个单元里(n_units_tested)——这个本身是个重要的结构性协变量，
#       因为n_pathways_robust要求同一个通路在>=2个不同细胞类型里都显著，一个只
#       出现在1个单元的lncRNA无论真实信号多强都不可能有robust记录，必须一起报告
# 跟n_pathways_robust做Spearman相关(总体，以及控制n_units_tested后的偏相关)。

# 数据根目录（原始工作区，含 rds 与 results/）由环境变量 AGENCRNA_ROOT 指定，见 configs/paths.example.env
PROJECT_ROOT <- Sys.getenv("AGENCRNA_ROOT")
if (!nzchar(PROJECT_ROOT)) stop("请先设置环境变量 AGENCRNA_ROOT")

suppressPackageStartupMessages({
  library(edgeR)
  library(dplyr)
})

PROGRESS_FILE <- file.path(PROJECT_ROOT, "corre_test/logs/12_progress.txt")
write_progress <- function(msg) {
  cat(sprintf("[%s] %s\n", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), msg),
      file = PROGRESS_FILE, append = TRUE)
}
cat("", file = PROGRESS_FILE)
write_progress("脚本启动")

res_dir <- file.path(PROJECT_ROOT, "corre_test/results/clean_residuals")
out_dir <- file.path(PROJECT_ROOT, "corre_test/results/pathway_correlation")
units_summary <- read.csv(file.path(PROJECT_ROOT, "corre_test/results/clean_residuals_summary.csv"))
units <- units_summary$analysis_unit

raw <- readRDS(file.path(PROJECT_ROOT, "rerun/09_aging_ncRNA/results/pseudobulk/pseudobulk_all.rds"))

per_unit_rows <- list()
for (u_i in seq_along(units)) {
  u <- units[u_i]
  unit_tag <- gsub("[^A-Za-z0-9]+", "_", u)
  gl <- readRDS(file.path(res_dir, paste0(unit_tag, "_gene_lists.rds")))
  lncrna_genes <- gl$lncrna_genes
  dm2 <- gl$donor_meta

  pb2 <- raw$pseudobulk[[u]][, dm2$personid, drop = FALSE]
  y <- DGEList(counts = pb2, samples = dm2)
  keep_g <- rownames(pb2) %in% lncrna_genes
  y <- y[keep_g, , keep.lib.sizes = FALSE]
  y <- calcNormFactors(y, method = "TMM")
  logcpm <- cpm(y, log = TRUE)
  detect_rate <- rowMeans(pb2[rownames(logcpm), , drop = FALSE] > 0)

  per_unit_rows[[u]] <- data.frame(
    lncRNA_gene = rownames(logcpm), analysis_unit = u,
    mean_logcpm = rowMeans(logcpm), detect_rate = detect_rate
  )
  write_progress(sprintf("完成单元 %d/%d: %s (%d个lncRNA)", u_i, length(units), u, nrow(logcpm)))
}
per_unit_tbl <- do.call(rbind, per_unit_rows)

# 跨单元聚合到每个lncRNA一行
gene_summary <- per_unit_tbl %>%
  group_by(lncRNA_gene) %>%
  summarise(
    n_units_tested = n(),
    mean_logcpm = mean(mean_logcpm),
    mean_detect_rate = mean(detect_rate),
    .groups = "drop"
  )
write_progress(sprintf("汇总完成，共%d个不同的lncRNA(跨全部单元并集)", nrow(gene_summary)))

# 合入n_pathways_robust(没有robust记录的补0)
by_lnc <- read.csv(file.path(out_dir, "crosscell_replication_by_lncRNA.csv"))
gene_summary <- merge(gene_summary, by_lnc[, c("lncRNA_gene", "n_pathways_robust", "max_celltypes")],
                       by = "lncRNA_gene", all.x = TRUE)
gene_summary$n_pathways_robust[is.na(gene_summary$n_pathways_robust)] <- 0
gene_summary$max_celltypes[is.na(gene_summary$max_celltypes)] <- 0

write.csv(gene_summary, file.path(out_dir, "abundance_confound_check_data.csv"), row.names = FALSE)

# 总体Spearman相关
ct_logcpm <- cor.test(gene_summary$mean_logcpm, gene_summary$n_pathways_robust, method = "spearman", exact = FALSE)
ct_detect <- cor.test(gene_summary$mean_detect_rate, gene_summary$n_pathways_robust, method = "spearman", exact = FALSE)
ct_nunits <- cor.test(gene_summary$n_units_tested, gene_summary$n_pathways_robust, method = "spearman", exact = FALSE)

# 控制n_units_tested后的偏相关(线性回归残差法，跟09/10号脚本一致的处理方式)
resid_out <- function(v, covar) as.numeric(residuals(lm(v ~ covar)))
logcpm_adj <- resid_out(gene_summary$mean_logcpm, gene_summary$n_units_tested)
robust_adj <- resid_out(gene_summary$n_pathways_robust, gene_summary$n_units_tested)
ct_logcpm_adj <- cor.test(logcpm_adj, robust_adj, method = "spearman", exact = FALSE)

detect_adj <- resid_out(gene_summary$mean_detect_rate, gene_summary$n_units_tested)
ct_detect_adj <- cor.test(detect_adj, robust_adj, method = "spearman", exact = FALSE)

result_tbl <- data.frame(
  test = c("logCPM vs n_pathways_robust(总体)",
           "检出率 vs n_pathways_robust(总体)",
           "n_units_tested vs n_pathways_robust(总体，结构性协变量)",
           "logCPM vs n_pathways_robust(控制n_units_tested后)",
           "检出率 vs n_pathways_robust(控制n_units_tested后)"),
  n = nrow(gene_summary),
  spearman_rho = c(unname(ct_logcpm$estimate), unname(ct_detect$estimate), unname(ct_nunits$estimate),
                    unname(ct_logcpm_adj$estimate), unname(ct_detect_adj$estimate)),
  p_value = c(ct_logcpm$p.value, ct_detect$p.value, ct_nunits$p.value, ct_logcpm_adj$p.value, ct_detect_adj$p.value)
)
write.csv(result_tbl, file.path(out_dir, "abundance_confound_check_results.csv"), row.names = FALSE)

# 9个目标lncRNA在这个背景分布里的具体位置(直接给出百分位，方便对照前面几步的结论)
TARGET_LNCRNA <- c("ZFAS1", "SNHG6", "SNHG7", "DANCR", "GAS5", "NEAT1", "SNHG3", "SNHG5", "SNHG12")
gene_summary$logcpm_percentile <- round(100 * rank(gene_summary$mean_logcpm) / nrow(gene_summary), 1)
gene_summary$robust_percentile <- round(100 * rank(gene_summary$n_pathways_robust) / nrow(gene_summary), 1)
target_tbl <- gene_summary[gene_summary$lncRNA_gene %in% TARGET_LNCRNA, ]
target_tbl <- target_tbl[order(-target_tbl$n_pathways_robust), ]
write.csv(target_tbl, file.path(out_dir, "abundance_confound_check_targets.csv"), row.names = FALSE)

write_progress("全部完成")

summary_txt <- file.path(out_dir, "abundance_confound_check_summary_readable.txt")
sink(summary_txt, split = TRUE)
cat("=== 丰度/检出率 vs n_pathways_robust(广谱显著程度) ===\n\n")
print(result_tbl, row.names = FALSE)
cat(sprintf("\n背景：共%d个lncRNA(跨全部单元并集)纳入检验\n", nrow(gene_summary)))
cat("\n9个目标lncRNA在丰度/广谱程度上的百分位定位:\n")
print(target_tbl[, c("lncRNA_gene","n_units_tested","mean_logcpm","logcpm_percentile",
                      "n_pathways_robust","robust_percentile")], row.names = FALSE)
cat("\n完成。\n")
sink()
