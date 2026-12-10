# 给final_ncRNA_candidate_summary里的4个存档文件补充"年龄变化趋势"列。
# 趋势来自19号脚本(批次固定效应模型)的Age_results.csv里的logFC——
# 该模型用age_c(中心化年龄，单位=岁)作连续协变量拟合，logFC是log2 fold change/每增加1岁，
# 符号即为方向：logFC>0="上调(随年龄升高)"，logFC<0="下调(随年龄降低)"。
# 注意(需要跟用户说明的局限)：这个模型只检验线性趋势，判断不了"先升后降"这类非单调的
# "波动"模式——如果表达量随年龄呈U形或倒U形变化，线性模型的logFC可能很小甚至接近0，
# 会被本脚本标注成"变化不明显"，但实际可能存在被线性假设掩盖的非线性模式，这里没有检验。

# 数据根目录（原始工作区，含 rds 与 results/）由环境变量 AGENCRNA_ROOT 指定，见 configs/paths.example.env
PROJECT_ROOT <- Sys.getenv("AGENCRNA_ROOT")
if (!nzchar(PROJECT_ROOT)) stop("请先设置环境变量 AGENCRNA_ROOT")

de_dir <- file.path(PROJECT_ROOT, "rerun/09_aging_ncRNA/results/DE_fixedeffect_batch")
out_dir <- file.path(PROJECT_ROOT, "rerun/09_aging_ncRNA/results/final_ncRNA_candidate_summary")

unit_tag_map <- c(
  "CD14 monocyte" = "CD14_monocyte",
  "CD56dim NK cell" = "CD56dim_NK_cell",
  "CD56dim NK cell (FCGR3A+KLRD1+)" = "CD56dim_NK_cell_FCGR3A_KLRD1_",
  "Naive B cell" = "Naive_B_cell",
  "Naive CD4 T cell" = "Naive_CD4_T_cell",
  "Plasma cell" = "Plasma_cell",
  "Whole_PBMC" = "Whole_PBMC"
)

age_results_all <- list()
for (u in names(unit_tag_map)) {
  f <- file.path(de_dir, paste0(unit_tag_map[[u]], "_Age_results.csv"))
  d <- read.csv(f)
  d$analysis_unit <- u
  age_results_all[[u]] <- d[, c("analysis_unit", "gene", "logFC")]
}
age_results_tbl <- do.call(rbind, age_results_all)

add_trend <- function(df, ncrna_col, unit_col) {
  m <- match(paste(df[[unit_col]], df[[ncrna_col]]), paste(age_results_tbl$analysis_unit, age_results_tbl$gene))
  df$logFC_per岁 <- round(age_results_tbl$logFC[m], 4)
  df$年龄变化趋势 <- ifelse(is.na(df$logFC_per岁), NA,
                       ifelse(df$logFC_per岁 > 0, "上调(随年龄升高)", "下调(随年龄降低)"))
  df
}

files_and_cols <- list(
  list(f = "FDR0.05_ncRNA基因清单.csv", ncrna_col = "ncRNA基因", unit_col = "细胞类型"),
  list(f = "FDR0.25_ncRNA基因清单.csv", ncrna_col = "ncRNA基因", unit_col = "细胞类型"),
  list(f = "FDR0.05_ncRNA相关mRNA基因明细.csv", ncrna_col = "ncRNA基因", unit_col = "细胞类型"),
  list(f = "FDR0.25_ncRNA相关mRNA基因明细.csv", ncrna_col = "ncRNA基因", unit_col = "细胞类型")
)

for (item in files_and_cols) {
  path <- file.path(out_dir, item$f)
  df <- read.csv(path, check.names = FALSE)
  df <- add_trend(df, item$ncrna_col, item$unit_col)
  write.csv(df, path, row.names = FALSE, fileEncoding = "UTF-8")
  cat("已更新:", item$f, "  (NA数:", sum(is.na(df$年龄变化趋势)), ")\n")
}

cat("\n=== FDR<0.05清单：上调/下调分布 ===\n")
d005 <- read.csv(file.path(out_dir, "FDR0.05_ncRNA基因清单.csv"), check.names = FALSE)
print(table(d005$年龄变化趋势))

cat("\n完成。\n")
