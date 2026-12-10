# 修复15号脚本因列不一致rbind报错的问题，用已保存的GO_A/GO_B结果文件重新汇总，
# 不重新跑富集计算(计算量大的部分已经跑完并保存)。

# 数据根目录（原始工作区，含 rds 与 results/）由环境变量 AGENCRNA_ROOT 指定，见 configs/paths.example.env
PROJECT_ROOT <- Sys.getenv("AGENCRNA_ROOT")
if (!nzchar(PROJECT_ROOT)) stop("请先设置环境变量 AGENCRNA_ROOT")

library(dplyr)

out_dir <- file.path(PROJECT_ROOT, "rerun/09_aging_ncRNA/results/AB_pathway_agreement")
ENRICH_PVALUE_CUTOFF <- 0.1

# 4个有足够基因数做过富集分析的亚型
units_with_go <- c("Naive_B_cell", "Naive_CD4_T_cell", "Plasma_cell", "Whole_PBMC")
# 8个基因数不足(<5)跳过的亚型，及各自方案A/B显著基因数(从14/15号脚本日志核对)
skipped <- data.frame(
  analysis_unit = c("CD14_monocyte","CD56dim_NK_cell","CD56dim_NK_cell_FCGR3A_KLRD1_","cDC2",
                     "Cytotoxic_CD8_T_TEMRA_like_","Cytotoxic_DN_T_gdT",
                     "Low_confidence_NK_leaning_pending_review","pDC"),
  n_sig_A = c(1,0,2,0,21,0,2,0),
  n_sig_B = c(490,280,0,44,0,0,13,6)
)

rows <- list()
for (tag in units_with_go) {
  fA <- file.path(out_dir, paste0(tag, "_GO_A.csv"))
  fB <- file.path(out_dir, paste0(tag, "_GO_B.csv"))
  egoA <- if (file.exists(fA)) read.csv(fA) else NULL
  egoB <- if (file.exists(fB)) read.csv(fB) else NULL
  termsA <- if (!is.null(egoA)) egoA$ID[egoA$p.adjust < ENRICH_PVALUE_CUTOFF] else character(0)
  termsB <- if (!is.null(egoB)) egoB$ID[egoB$p.adjust < ENRICH_PVALUE_CUTOFF] else character(0)
  overlap_terms <- intersect(termsA, termsB)
  union_n <- length(union(termsA, termsB))
  jac <- if (union_n > 0) length(overlap_terms) / union_n else NA
  rows[[tag]] <- data.frame(analysis_unit = tag, n_GOterm_A = length(termsA), n_GOterm_B = length(termsB),
                             n_GOterm_overlap = length(overlap_terms), jaccard_pathway = round(jac, 3))
}
go_tbl <- bind_rows(rows)

final_tbl <- bind_rows(
  go_tbl,
  data.frame(analysis_unit = skipped$analysis_unit, n_GOterm_A = NA, n_GOterm_B = NA,
             n_GOterm_overlap = NA, jaccard_pathway = NA)
)
write.csv(final_tbl, file.path(out_dir, "AB_pathway_agreement_summary_FIXED.csv"), row.names = FALSE)
cat("=== 修复后的完整汇总表 ===\n")
print(final_tbl, row.names = FALSE)
