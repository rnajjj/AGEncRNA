# 第16步：15号脚本负对照(随机mRNA基因)本身R²中位数0.048、31.8%超过0.3，说明这批
# 数据里存在某种跨几乎全部基因的共享捐献者层面结构。这个结构是什么(技术性的还是
# 真实生物学信号)会直接影响怎么跟老板讲这个故事，查一下候选协变量能不能解释它。
#
# 方法：对每个单元，重新算通路打分矩阵的PCA(跟15号脚本同样的构造，K=min(10,
# floor(n_donors/4))个主成分)，把解释方差最大的PC1、PC2分别对候选协变量做简单
# 线性回归，报告R²：
#   - age, gender/Sex, exp_names(批次) —— 02号脚本已经在"mRNA残差矩阵本身的PC"
#     这个层面查过一次(结果≈0)，这次查的是"通路打分矩阵PCA"这个不同的变换，
#     重新验证，不能直接照搬旧结论
#   - 总UMI数、检出基因数(文库复杂度) —— 09号脚本在"单通路相关性"这个不同现象上
#     查过一次(结果：控制后不动)，这次顺手在新的现象(PCA重建负对照)上再测一次
#   - n_cells(该捐献者贡献的细胞数)
# 若都解释不了，如实记录为"未解释的残留结构"，不强行归因。

# 数据根目录（原始工作区，含 rds 与 results/）由环境变量 AGENCRNA_ROOT 指定，见 configs/paths.example.env
PROJECT_ROOT <- Sys.getenv("AGENCRNA_ROOT")
if (!nzchar(PROJECT_ROOT)) stop("请先设置环境变量 AGENCRNA_ROOT")

suppressPackageStartupMessages({
  library(msigdbr)
  library(edgeR)
  library(dplyr)
})

MIN_PATHWAY_GENES <- 5
MAX_PC <- 10

PROGRESS_FILE <- file.path(PROJECT_ROOT, "corre_test/logs/16_progress.txt")
write_progress <- function(msg) {
  cat(sprintf("[%s] %s\n", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), msg),
      file = PROGRESS_FILE, append = TRUE)
}
cat("", file = PROGRESS_FILE)
write_progress("脚本启动")

score_pathways <- function(resid_mat, mrna_genes, pathway_list) {
  z <- t(scale(t(resid_mat[mrna_genes, , drop = FALSE])))
  scores <- list(); kept_pathways <- character(0)
  for (pname in names(pathway_list)) {
    genes_in_bg <- intersect(pathway_list[[pname]], mrna_genes)
    if (length(genes_in_bg) < MIN_PATHWAY_GENES) next
    scores[[pname]] <- colMeans(z[genes_in_bg, , drop = FALSE], na.rm = TRUE)
    kept_pathways <- c(kept_pathways, pname)
  }
  score_mat <- do.call(rbind, scores); rownames(score_mat) <- kept_pathways
  score_mat
}

hallmark <- msigdbr(species = "Homo sapiens", collection = "H")
pathway_list <- split(hallmark$gene_symbol, hallmark$gs_name)

res_dir <- file.path(PROJECT_ROOT, "corre_test/results/clean_residuals")
out_dir <- file.path(PROJECT_ROOT, "corre_test/results/baseline_prediction")
units_summary <- read.csv(file.path(PROJECT_ROOT, "corre_test/results/clean_residuals_summary.csv"))
units <- units_summary$analysis_unit
raw <- readRDS(file.path(PROJECT_ROOT, "rerun/09_aging_ncRNA/results/pseudobulk/pseudobulk_all.rds"))

all_rows <- list()
for (u_i in seq_along(units)) {
  u <- units[u_i]
  unit_tag <- gsub("[^A-Za-z0-9]+", "_", u)
  gl <- readRDS(file.path(res_dir, paste0(unit_tag, "_gene_lists.rds")))
  resid_mat <- readRDS(file.path(res_dir, paste0(unit_tag, "_residuals.rds")))
  mrna_genes <- gl$mrna_genes
  dm2 <- gl$donor_meta

  score_mat <- score_pathways(resid_mat, mrna_genes, pathway_list)
  n_donors <- ncol(score_mat)
  k <- max(2, min(MAX_PC, floor(n_donors / 4)))
  pr <- prcomp(t(score_mat), center = TRUE, scale. = TRUE)
  k <- min(k, ncol(pr$x))
  X_pc <- pr$x[, seq_len(k), drop = FALSE]
  var_explained <- (pr$sdev^2 / sum(pr$sdev^2))[seq_len(k)]

  pb_raw <- raw$pseudobulk[[u]][, dm2$personid, drop = FALSE]
  total_umi <- colSums(pb_raw)[rownames(X_pc)]
  n_genes_detected <- colSums(pb_raw > 0)[rownames(X_pc)]

  dm_aligned <- dm2[match(rownames(X_pc), dm2$personid), ]
  covar_df <- data.frame(
    age = dm_aligned$age,
    gender = as.factor(dm_aligned$gender),
    exp_names = as.factor(dm_aligned$exp_names),
    n_cells = dm_aligned$n_cells,
    log_umi = log2(total_umi),
    n_genes_detected = n_genes_detected
  )

  for (pc_i in 1:min(2, k)) {
    pc_vec <- X_pc[, pc_i]
    for (cv in c("age", "gender", "exp_names", "n_cells", "log_umi", "n_genes_detected")) {
      fit <- tryCatch(lm(pc_vec ~ covar_df[[cv]]), error = function(e) NULL)
      if (is.null(fit)) next
      r2 <- summary(fit)$r.squared
      f <- summary(fit)$fstatistic
      p_val <- if (!is.null(f)) pf(f[1], f[2], f[3], lower.tail = FALSE) else NA
      all_rows[[length(all_rows) + 1]] <- data.frame(
        analysis_unit = u, PC = paste0("PC", pc_i), pct_var_explained_by_PC = round(100*var_explained[pc_i],1),
        covariate = cv, r2 = r2, p_value = p_val
      )
    }
  }
  write_progress(sprintf("完成单元 %d/%d: %s (K=%d个主成分, PC1解释%.1f%%方差)",
                          u_i, length(units), u, k, 100*var_explained[1]))
}

result_tbl <- do.call(rbind, all_rows)
write.csv(result_tbl, file.path(out_dir, "shared_structure_identity_check.csv"), row.names = FALSE)
write_progress("全部完成")

summary_txt <- file.path(out_dir, "shared_structure_identity_check_summary.txt")
sink(summary_txt, split = TRUE)
cat("=== 通路PCA主成分(PC1/PC2) vs 候选协变量的R² ===\n\n")
pc1_tbl <- result_tbl[result_tbl$PC == "PC1", ]
cat("--- PC1 vs 各协变量(按单元、协变量展开) ---\n")
print(pc1_tbl[order(pc1_tbl$analysis_unit, -pc1_tbl$r2), c("analysis_unit","pct_var_explained_by_PC","covariate","r2","p_value")], row.names = FALSE)
cat("\n--- 每个协变量跨11单元的平均R²(PC1) ---\n")
print(pc1_tbl %>% group_by(covariate) %>% summarise(mean_r2=mean(r2), max_r2=max(r2), n_sig_p05=sum(p_value<0.05,na.rm=TRUE), .groups="drop") %>% arrange(desc(mean_r2)), n=Inf)
cat("\n--- 每个协变量跨11单元的平均R²(PC2) ---\n")
pc2_tbl <- result_tbl[result_tbl$PC == "PC2", ]
print(pc2_tbl %>% group_by(covariate) %>% summarise(mean_r2=mean(r2), max_r2=max(r2), n_sig_p05=sum(p_value<0.05,na.rm=TRUE), .groups="drop") %>% arrange(desc(mean_r2)), n=Inf)
cat("\n完成。\n")
sink()
