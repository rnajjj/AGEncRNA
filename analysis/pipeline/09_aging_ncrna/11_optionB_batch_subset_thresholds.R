# 方案B：只保留"批次内部年龄跨度>=阈值"的批次，多阈值扫描(5/10/15岁)，
# 每个阈值下重跑同一套edgeR TMM+glmQLFT流程，检验结果对阈值选择是否稳健。

# 数据根目录（原始工作区，含 rds 与 results/）由环境变量 AGENCRNA_ROOT 指定，见 configs/paths.example.env
PROJECT_ROOT <- Sys.getenv("AGENCRNA_ROOT")
if (!nzchar(PROJECT_ROOT)) stop("请先设置环境变量 AGENCRNA_ROOT")

library(edgeR)
library(dplyr)

MIN_DONORS <- 10
MIN_CELLS_PER_DONOR <- 20
THRESHOLDS <- c(5, 10, 15)

raw <- readRDS(file.path(PROJECT_ROOT, "rerun/09_aging_ncRNA/results/pseudobulk/pseudobulk_all.rds"))
pseudobulk_list <- raw$pseudobulk
donor_meta_list <- raw$donor_meta
batch_detail <- read.csv(file.path(PROJECT_ROOT, "rerun/09_aging_ncRNA/results/batch_age_detail.csv"))

out_dir <- file.path(PROJECT_ROOT, "rerun/09_aging_ncRNA/results/DE_optionB_subset")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

run_unit <- function(pb, dm, unit_tag, out_subdir) {
  dm$Sex <- factor(dm$gender, levels = c("F", "M"))
  dm$age_c <- dm$age - mean(dm$age)
  y <- DGEList(counts = pb[, dm$personid, drop = FALSE], samples = dm)
  design <- model.matrix(~ age_c + Sex, data = dm)
  keep_genes <- filterByExpr(y, design = design)
  y <- y[keep_genes, , keep.lib.sizes = FALSE]
  y <- calcNormFactors(y, method = "TMM")
  y <- estimateDisp(y, design)
  fit <- glmQLFit(y, design)
  age_col <- grep("^age_c$", colnames(design), value = TRUE)
  qlf_age <- glmQLFTest(fit, coef = age_col)
  tt <- topTags(qlf_age, n = Inf, adjust.method = "BH")$table
  tt$gene <- rownames(tt)
  dir.create(out_subdir, recursive = TRUE, showWarnings = FALSE)
  write.csv(tt, file.path(out_subdir, paste0(unit_tag, "_Age_results.csv")), row.names = FALSE)
  data.frame(n_donors = nrow(dm), n_genes_tested = nrow(y), n_sig_age_fdr05 = sum(tt$FDR < 0.05),
             sig_genes = paste(tt$gene[tt$FDR < 0.05], collapse = ";"))
}

all_summary <- list()

for (th in THRESHOLDS) {
  good_batches <- batch_detail$exp_names[batch_detail$age_range >= th]
  cat(sprintf("\n===== 阈值>=%d岁: %d个批次符合条件 (%s) =====\n", th, length(good_batches), paste(good_batches, collapse=",")))
  th_dir <- file.path(out_dir, paste0("threshold_", th))

  for (u in names(pseudobulk_list)) {
    pb <- pseudobulk_list[[u]]
    dm <- donor_meta_list[[u]]
    keep <- dm$gender %in% c("F", "M") & dm$n_cells >= MIN_CELLS_PER_DONOR & dm$exp_names %in% good_batches
    dm2 <- dm[keep, ]
    if (nrow(dm2) < MIN_DONORS || length(unique(dm2$age)) < 3) {
      cat(sprintf("[跳过,阈值%d] %s: 合格捐献者%d个\n", th, u, nrow(dm2)))
      next
    }
    res <- tryCatch(run_unit(pb, dm2, gsub("[^A-Za-z0-9]+", "_", u), th_dir), error = function(e) {
      cat(sprintf("[出错,阈值%d] %s: %s\n", th, u, conditionMessage(e))); NULL
    })
    if (!is.null(res)) {
      cat(sprintf("[完成,阈值%d] %s: %d个捐献者, %d个基因, Age显著=%d\n", th, u, res$n_donors, res$n_genes_tested, res$n_sig_age_fdr05))
      all_summary[[paste(th, u)]] <- cbind(threshold = th, analysis_unit = u, res[, c("n_donors","n_genes_tested","n_sig_age_fdr05")])
    }
  }
}

summary_tbl <- do.call(rbind, all_summary)
write.csv(summary_tbl, file.path(out_dir, "optionB_summary_all_thresholds.csv"), row.names = FALSE)
cat("\n=== 方案B多阈值汇总 ===\n")
print(summary_tbl, row.names = FALSE)
cat("\n完成。\n")
