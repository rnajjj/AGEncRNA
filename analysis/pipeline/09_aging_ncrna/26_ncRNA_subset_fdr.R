# 阶段8 ncRNA专项分析第2步：从批次固定效应模型(19号脚本)的原始p值里，
# 只取ncRNA子集(25号脚本判定的5045个基因)，单独重新做BH-FDR校正。
# p值本身不重新计算(沿用全基因组拟合的结果，理由见讨论：经验贝叶斯离散度估计
# 用全基因组数据更稳)，只有FDR这一步在子集内部重新算。

# 数据根目录（原始工作区，含 rds 与 results/）由环境变量 AGENCRNA_ROOT 指定，见 configs/paths.example.env
PROJECT_ROOT <- Sys.getenv("AGENCRNA_ROOT")
if (!nzchar(PROJECT_ROOT)) stop("请先设置环境变量 AGENCRNA_ROOT")

ncrna_list <- read.csv(file.path(PROJECT_ROOT, "rerun/09_aging_ncRNA/results/ncRNA_annotation/ncRNA_gene_list.csv"))
ncrna_genes <- unique(ncrna_list$query_gene)
cat("ncRNA基因清单数:", length(ncrna_genes), "\n\n")

dir_path <- file.path(PROJECT_ROOT, "rerun/09_aging_ncRNA/results/DE_fixedeffect_batch")
files <- list.files(dir_path, pattern = "_Age_results\\.csv$", full.names = TRUE)

out_dir <- file.path(PROJECT_ROOT, "rerun/09_aging_ncRNA/results/ncRNA_subset_DE")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

summary_rows <- list()
for (f in files) {
  unit <- gsub("_Age_results\\.csv$", "", basename(f))
  df <- read.csv(f)
  sub <- df[df$gene %in% ncrna_genes, ]
  if (nrow(sub) == 0) next

  sub$FDR_ncRNA_subset <- p.adjust(sub$PValue, method = "BH")
  sub <- sub[order(sub$PValue), c("gene","logFC","logCPM","F","PValue","FDR_ncRNA_subset")]

  write.csv(sub, file.path(out_dir, paste0(unit, "_ncRNA_subset_results.csv")), row.names = FALSE)

  n_genes <- nrow(sub)
  n_p005 <- sum(sub$PValue < 0.05)
  n_p01 <- sum(sub$PValue < 0.1)
  n_fdr005 <- sum(sub$FDR_ncRNA_subset < 0.05)
  n_fdr01 <- sum(sub$FDR_ncRNA_subset < 0.1)
  n_fdr025 <- sum(sub$FDR_ncRNA_subset < 0.25)

  cat(sprintf("[%s] ncRNA子集基因数=%d, p<0.05实际=%d(理论%.0f), p<0.1实际=%d(理论%.0f), FDR<0.05=%d, FDR<0.1=%d, FDR<0.25=%d\n",
              unit, n_genes, n_p005, n_genes*0.05, n_p01, n_genes*0.1, n_fdr005, n_fdr01, n_fdr025))

  summary_rows[[unit]] <- data.frame(
    analysis_unit = unit, n_ncRNA_genes = n_genes,
    n_p_lt_0.05 = n_p005, expected_p_lt_0.05 = round(n_genes*0.05,1),
    n_p_lt_0.1 = n_p01, expected_p_lt_0.1 = round(n_genes*0.1,1),
    n_FDR_lt_0.05 = n_fdr005, n_FDR_lt_0.1 = n_fdr01, n_FDR_lt_0.25 = n_fdr025
  )
}

summary_tbl <- do.call(rbind, summary_rows)
write.csv(summary_tbl, file.path(out_dir, "ncRNA_subset_FDR_summary.csv"), row.names = FALSE)
cat("\n=== ncRNA子集FDR校正汇总 ===\n")
print(summary_tbl, row.names = FALSE)
cat("\n完成。\n")
