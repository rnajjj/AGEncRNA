# 不看FDR校正后的结果，直接看原始PValue分布：每个亚型有多少基因p<0.1、p<0.05。
# 同时给出"若完全无真实信号(纯零假设)理论上应有的比例"作为对照(p<0.1约10%,p<0.05约5%)，
# 判断观察到的数量是否明显超出随机噪音水平。

# 数据根目录（原始工作区，含 rds 与 results/）由环境变量 AGENCRNA_ROOT 指定，见 configs/paths.example.env
PROJECT_ROOT <- Sys.getenv("AGENCRNA_ROOT")
if (!nzchar(PROJECT_ROOT)) stop("请先设置环境变量 AGENCRNA_ROOT")

dir_path <- file.path(PROJECT_ROOT, "rerun/09_aging_ncRNA/results/DE_fixedeffect_batch")
files <- list.files(dir_path, pattern = "_Age_results\\.csv$", full.names = TRUE)

rows <- list()
for (f in files) {
  unit <- gsub("_Age_results\\.csv$", "", basename(f))
  df <- read.csv(f)
  n_total <- nrow(df)
  n_p01 <- sum(df$PValue < 0.1, na.rm = TRUE)
  n_p005 <- sum(df$PValue < 0.05, na.rm = TRUE)
  n_p001 <- sum(df$PValue < 0.01, na.rm = TRUE)
  rows[[f]] <- data.frame(
    analysis_unit = unit, n_genes_tested = n_total,
    n_p_lt_0.1 = n_p01, pct_p_lt_0.1 = round(100*n_p01/n_total, 2), expected_pct_if_null_0.1 = 10.0,
    n_p_lt_0.05 = n_p005, pct_p_lt_0.05 = round(100*n_p005/n_total, 2), expected_pct_if_null_0.05 = 5.0,
    n_p_lt_0.01 = n_p001, pct_p_lt_0.01 = round(100*n_p001/n_total, 2), expected_pct_if_null_0.01 = 1.0
  )
}

out <- do.call(rbind, rows)
out <- out[order(-out$n_genes_tested), ]
write.csv(out, file.path(PROJECT_ROOT, "rerun/09_aging_ncRNA/results/DE_fixedeffect_batch/raw_pvalue_counts_by_unit.csv"), row.names = FALSE)
print(out, row.names = FALSE)
