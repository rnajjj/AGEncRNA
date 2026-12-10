# 校准诊断第1步：阴性对照检验。
# 若统计流程有效，Sex系数应该能强烈、一致地检出经典性别标志基因(XIST/RPS4Y1/DDX3Y/UTY)。
# 用已有的Sex检验结果(基线edgeR、方案A dream)直接核查，不重新拟合模型。
# 同时核查gender是否也像age一样与批次(exp_names)混杂。

# 数据根目录（原始工作区，含 rds 与 results/）由环境变量 AGENCRNA_ROOT 指定，见 configs/paths.example.env
PROJECT_ROOT <- Sys.getenv("AGENCRNA_ROOT")
if (!nzchar(PROJECT_ROOT)) stop("请先设置环境变量 AGENCRNA_ROOT")

library(dplyr)

MARKER_GENES <- c("XIST", "RPS4Y1", "DDX3Y", "UTY", "KDM5D", "EIF1AY")  # 经典性别标志基因

dirBaseline <- file.path(PROJECT_ROOT, "rerun/09_aging_ncRNA/results/DE_age_sex")
dirDreamA <- file.path(PROJECT_ROOT, "rerun/09_aging_ncRNA/results/DE_optionA_dream")

check_dir <- function(dir_path, fdr_col, logfc_col, pattern) {
  files <- list.files(dir_path, pattern = pattern, full.names = TRUE)
  rows <- list()
  for (f in files) {
    unit <- gsub(pattern, "", basename(f))
    df <- read.csv(f)
    hit <- df[df$gene %in% MARKER_GENES, c("gene", logfc_col, fdr_col)]
    if (nrow(hit) > 0) {
      hit$analysis_unit <- unit
      rows[[f]] <- hit
    }
  }
  if (length(rows) == 0) return(NULL)
  out <- do.call(rbind, rows)
  colnames(out) <- c("gene", "logFC", "FDR_or_adjP", "analysis_unit")
  out[order(out$analysis_unit, out$gene), c("analysis_unit", "gene", "logFC", "FDR_or_adjP")]
}

cat("=== 基线edgeR(无批次校正)的Sex系数结果 ===\n")
res_baseline <- check_dir(dirBaseline, "FDR", "logFC", "_Sex_results\\.csv$")
print(res_baseline, row.names = FALSE)

cat("\n=== 方案A(dream混合模型)的Sex系数结果 ===\n")
res_dreamA <- check_dir(dirDreamA, "adj.P.Val", "logFC", "_Sex_results\\.csv$")
print(res_dreamA, row.names = FALSE)

out_dir <- file.path(PROJECT_ROOT, "rerun/09_aging_ncRNA/results/calibration_check")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
write.csv(res_baseline, file.path(out_dir, "sex_marker_baseline.csv"), row.names = FALSE)
write.csv(res_dreamA, file.path(out_dir, "sex_marker_dreamA.csv"), row.names = FALSE)

# gender ~ exp_names 混杂检查(对照age的R^2=0.956)
raw <- readRDS(file.path(PROJECT_ROOT, "rerun/09_aging_ncRNA/results/pseudobulk/pseudobulk_all.rds"))
dm_all <- raw$donor_meta[["Whole_PBMC"]]
dm_known <- dm_all[dm_all$gender %in% c("F", "M"), ]
dm_known$gender_bin <- as.numeric(factor(dm_known$gender))
aov_fit <- aov(gender_bin ~ factor(exp_names), data = dm_known)
ss <- summary(aov_fit)[[1]][, "Sum Sq"]
r2_batch_gender <- ss[1] / sum(ss)
cat(sprintf("\n=== gender~exp_names混杂检查 ===\ngender被批次解释的R^2 = %.4f (对照: age被批次解释的R^2 = 0.956)\n", r2_batch_gender))
writeLines(sprintf("gender~exp_names R^2 = %.4f", r2_batch_gender), file.path(out_dir, "gender_batch_confounding_check.txt"))

cat("\n完成。\n")
