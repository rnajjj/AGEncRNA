# MVP方案第3/4步：用预定义通路集(Hallmark, ~50个)替代单基因trans分析。
#
# 背景：单基因trans分析(04号脚本)候选数几千到上万，"挑最强的那一个"这种操作对
# 样本量n=16-58而言winner's curse太严重，真实分析与阴性对照无法区分(见change_test.log
# 排查记录)。cis阳性对照(06号脚本)证明数据本身有检测真实信号的能力，只是需要把候选数
# 降下来。本脚本把候选从几千个mRNA基因降到~50个Hallmark通路，且**不再"挑最强的一个"，
# 而是对每个lncRNA x 每个通路都单独检验**(不是从K个通路里选最优，是K个通路各自
# 独立测)，这样才是标准的、良好校准的多重检验框架，不需要再靠置换检验去修正
# "挑最优"带来的膨胀(置换检验的零分布本身在这批数据上也被诊断出有问题，见前面的
# SVA/cis排查记录)。
#
# 通路打分：用Hallmark基因集成员基因在残差矩阵里的z-score均值(简化版module score，
# 未装GSVA包，用这个更快更透明的方式做MVP版本，够用；后续如果结果暧昧不清，
# 可以再上GSVA/ssGSEA做更严谨的版本对照)。
#
# 阴性对照：把通路打分矩阵的捐献者顺序打乱(破坏lncRNA-通路的真实对应关系，保留
# 各自的内部结构)，重新算一遍同样的检验流程，作为诚实的零假设参照。

# 数据根目录（原始工作区，含 rds 与 results/）由环境变量 AGENCRNA_ROOT 指定，见 configs/paths.example.env
PROJECT_ROOT <- Sys.getenv("AGENCRNA_ROOT")
if (!nzchar(PROJECT_ROOT)) stop("请先设置环境变量 AGENCRNA_ROOT")

suppressPackageStartupMessages({
  library(msigdbr)
  library(dplyr)
})

set.seed(20260902)
MIN_PATHWAY_GENES <- 5  # 通路成员基因在本单元mRNA背景池里的最少重合数，太少的通路不打分

PROGRESS_FILE <- file.path(PROJECT_ROOT, "corre_test/logs/07_progress.txt")
write_progress <- function(msg) {
  cat(sprintf("[%s] %s\n", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), msg),
      file = PROGRESS_FILE, append = TRUE)
}
cat("", file = PROGRESS_FILE)
write_progress("脚本启动")

# Hallmark基因集(human)
hallmark <- msigdbr(species = "Homo sapiens", collection = "H")
pathway_list <- split(hallmark$gene_symbol, hallmark$gs_name)
write_progress(sprintf("Hallmark通路集加载完成，共%d个通路", length(pathway_list)))

res_dir <- file.path(PROJECT_ROOT, "corre_test/results/clean_residuals")
out_dir <- file.path(PROJECT_ROOT, "corre_test/results/pathway_correlation")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

units_summary <- read.csv(file.path(PROJECT_ROOT, "corre_test/results/clean_residuals_summary.csv"))
units <- units_summary$analysis_unit

# 通路打分：成员基因z-score后取均值(donor x pathway矩阵)
score_pathways <- function(resid_mat, mrna_genes, pathway_list) {
  z <- t(scale(t(resid_mat[mrna_genes, , drop = FALSE])))  # 每个基因跨donor做z-score
  scores <- list()
  kept_pathways <- character(0)
  for (pname in names(pathway_list)) {
    genes_in_bg <- intersect(pathway_list[[pname]], mrna_genes)
    if (length(genes_in_bg) < MIN_PATHWAY_GENES) next
    scores[[pname]] <- colMeans(z[genes_in_bg, , drop = FALSE], na.rm = TRUE)
    kept_pathways <- c(kept_pathways, pname)
  }
  score_mat <- do.call(rbind, scores)  # pathway x donor
  rownames(score_mat) <- kept_pathways
  score_mat
}

test_lncrna_vs_pathway <- function(resid_mat, lncrna_genes, score_mat) {
  rows <- list()
  for (g in lncrna_genes) {
    y_vec <- resid_mat[g, ]
    for (p in rownames(score_mat)) {
      ct <- cor.test(y_vec, score_mat[p, ], method = "spearman", exact = FALSE)
      rows[[length(rows) + 1]] <- data.frame(
        lncRNA_gene = g, pathway = p, spearman_r = ct$estimate, p_value = ct$p.value
      )
    }
  }
  tbl <- do.call(rbind, rows)
  tbl$FDR <- p.adjust(tbl$p_value, method = "BH")
  tbl
}

master_rows <- list()

for (u_i in seq_along(units)) {
  u <- units[u_i]
  unit_tag <- gsub("[^A-Za-z0-9]+", "_", u)
  write_progress(sprintf("===== 开始单元 %d/%d: %s =====", u_i, length(units), u))
  t0 <- Sys.time()

  resid_mat <- readRDS(file.path(res_dir, paste0(unit_tag, "_residuals.rds")))
  gl <- readRDS(file.path(res_dir, paste0(unit_tag, "_gene_lists.rds")))
  mrna_genes <- gl$mrna_genes
  lncrna_genes <- gl$lncrna_genes
  n_donors <- ncol(resid_mat)

  score_mat <- score_pathways(resid_mat, mrna_genes, pathway_list)
  if (nrow(score_mat) < 5) {
    write_progress(sprintf("%s: 通路数太少(%d个)，跳过", u, nrow(score_mat)))
    next
  }

  # 真实分析
  real_tbl <- test_lncrna_vs_pathway(resid_mat, lncrna_genes, score_mat)
  real_tbl$analysis_unit <- u
  write.csv(real_tbl, file.path(out_dir, paste0(unit_tag, "_real_lncRNA_pathway.csv")), row.names = FALSE)

  # 阴性对照：打乱通路打分矩阵的捐献者顺序
  score_mat_shuffled <- score_mat[, sample(ncol(score_mat)), drop = FALSE]
  colnames(score_mat_shuffled) <- colnames(score_mat)  # 保持列名(donor id)不变，但内容已经错位
  neg_tbl <- test_lncrna_vs_pathway(resid_mat, lncrna_genes, score_mat_shuffled)
  neg_tbl$analysis_unit <- u
  write.csv(neg_tbl, file.path(out_dir, paste0(unit_tag, "_negctrl_lncRNA_pathway.csv")), row.names = FALSE)

  n_fdr_real <- sum(real_tbl$FDR < 0.05)
  n_fdr_neg <- sum(neg_tbl$FDR < 0.05)
  wilcox_p <- tryCatch(wilcox.test(abs(real_tbl$spearman_r), abs(neg_tbl$spearman_r))$p.value, error = function(e) NA)
  elapsed <- round(as.numeric(difftime(Sys.time(), t0, units = "secs")), 1)

  write_progress(sprintf("===== 完成单元 %d/%d: %s (%.1fs) | 通路数=%d, lncRNA=%d, 检验对数=%d | 真实FDR<0.05=%d(%.1f%%) |r|中位数=%.3f | 对照FDR<0.05=%d(%.1f%%) |r|中位数=%.3f | Wilcoxon p=%.2e =====",
                          u_i, length(units), u, elapsed, nrow(score_mat), length(lncrna_genes), nrow(real_tbl),
                          n_fdr_real, 100 * n_fdr_real / nrow(real_tbl), median(abs(real_tbl$spearman_r)),
                          n_fdr_neg, 100 * n_fdr_neg / nrow(neg_tbl), median(abs(neg_tbl$spearman_r)), wilcox_p))

  master_rows[[u]] <- data.frame(
    analysis_unit = u, n_donors = n_donors, n_pathways = nrow(score_mat), n_lncRNA = length(lncrna_genes),
    n_pairs = nrow(real_tbl),
    real_pct_FDR_lt_0.05 = round(100 * n_fdr_real / nrow(real_tbl), 2),
    real_median_abs_r = round(median(abs(real_tbl$spearman_r)), 3),
    negctrl_pct_FDR_lt_0.05 = round(100 * n_fdr_neg / nrow(neg_tbl), 2),
    negctrl_median_abs_r = round(median(abs(neg_tbl$spearman_r)), 3),
    wilcox_p = wilcox_p
  )
}

master_tbl <- do.call(rbind, master_rows)
write.csv(master_tbl, file.path(out_dir, "master_summary_pathway.csv"), row.names = FALSE)
write_progress("全部完成")

summary_txt <- file.path(out_dir, "master_summary_readable.txt")
sink(summary_txt, split = TRUE)
cat("=== lncRNA-通路相关性 真实 vs 阴性对照 汇总 ===\n")
print(master_tbl, row.names = FALSE)
cat("\n完成。\n")
sink()
