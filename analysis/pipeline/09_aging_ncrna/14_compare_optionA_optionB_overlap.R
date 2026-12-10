# 阶段8：方案A(dream混合模型) vs 方案B(批次子集阈值)显著基因的基因级别重叠核查。
# 目的：数量对比之外，检验两种独立的批次校正方法是否挑出同一批基因，
# 重叠度是判断"这些基因是否为稳健年龄信号"的关键证据，不能只看数量。

# 数据根目录（原始工作区，含 rds 与 results/）由环境变量 AGENCRNA_ROOT 指定，见 configs/paths.example.env
PROJECT_ROOT <- Sys.getenv("AGENCRNA_ROOT")
if (!nzchar(PROJECT_ROOT)) stop("请先设置环境变量 AGENCRNA_ROOT")

library(dplyr)

FDR_CUTOFF <- 0.05
OPTIONB_THRESHOLD <- 10  # 主要对比阈值；5/10/15全部纳入输出供参考

dirA <- file.path(PROJECT_ROOT, "rerun/09_aging_ncRNA/results/DE_optionA_dream")
dirB_base <- file.path(PROJECT_ROOT, "rerun/09_aging_ncRNA/results/DE_optionB_subset")
out_dir <- file.path(PROJECT_ROOT, "rerun/09_aging_ncRNA/results/AB_overlap_check")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

filesA <- list.files(dirA, pattern = "_Age_results\\.csv$", full.names = TRUE)
units_tag <- gsub("_Age_results\\.csv$", "", basename(filesA))

read_sig <- function(path, fdr_col, logfc_col, fdr_cutoff) {
  if (!file.exists(path)) return(NULL)
  df <- read.csv(path, stringsAsFactors = FALSE)
  df <- df[!is.na(df[[fdr_col]]) & df[[fdr_col]] < fdr_cutoff, c("gene", logfc_col)]
  colnames(df) <- c("gene", "logFC")
  df
}

all_results <- list()
overlap_rows <- list()

for (th in c(5, 10, 15)) {
  for (tag in units_tag) {
    pathA <- file.path(dirA, paste0(tag, "_Age_results.csv"))
    pathB <- file.path(dirB_base, paste0("threshold_", th), paste0(tag, "_Age_results.csv"))
    sigA <- read_sig(pathA, "adj.P.Val", "logFC", FDR_CUTOFF)
    sigB <- read_sig(pathB, "FDR", "logFC", FDR_CUTOFF)

    if (is.null(sigA) || is.null(sigB)) next

    common <- intersect(sigA$gene, sigB$gene)
    union_n <- length(union(sigA$gene, sigB$gene))
    jaccard <- if (union_n > 0) length(common) / union_n else NA

    dir_agree <- NA
    if (length(common) > 0) {
      mA <- sigA[match(common, sigA$gene), ]
      mB <- sigB[match(common, sigB$gene), ]
      dir_agree <- sum(sign(mA$logFC) == sign(mB$logFC))
    }

    overlap_rows[[paste(th, tag)]] <- data.frame(
      threshold = th, analysis_unit = tag,
      n_sig_A = nrow(sigA), n_sig_B = nrow(sigB),
      n_overlap = length(common), jaccard = round(jaccard, 3),
      n_overlap_same_direction = dir_agree,
      overlap_genes = paste(common, collapse = ";")
    )
  }
}

overlap_tbl <- do.call(rbind, overlap_rows)
write.csv(overlap_tbl, file.path(out_dir, "optionA_vs_optionB_overlap.csv"), row.names = FALSE)

cat("=== 方案A vs 方案B 重叠核查(全部阈值) ===\n")
print(overlap_tbl[, c("threshold","analysis_unit","n_sig_A","n_sig_B","n_overlap","jaccard","n_overlap_same_direction")], row.names = FALSE)

cat("\n=== 主对比阈值(", OPTIONB_THRESHOLD, ")重点结果 ===\n", sep="")
main_tbl <- overlap_tbl[overlap_tbl$threshold == OPTIONB_THRESHOLD, ]
print(main_tbl[, c("analysis_unit","n_sig_A","n_sig_B","n_overlap","jaccard","n_overlap_same_direction")], row.names = FALSE)

cat("\n已保存到:", out_dir, "\n完成。\n")
