# 阶段9.1结果异常排查：mRNA-mRNA阴性对照。
# 背景：31号脚本结果显示，11个跑完的细胞类型里96%-99.7%的lncRNA都能找到FDR<0.05的
#   显著mRNA搭档，中位数最佳|r|普遍0.77-0.96，比例高到不合常理，且流程与今天已两次
#   出问题的27号脚本(XIST性别混杂、removeBatchEffect吸收年龄信号)高度相似，需要排查
#   是否为某种全局性混杂artifact，而非真实的lncRNA特异共表达信号。
# 做法：把"lncRNA目标集"换成"从mRNA背景池里随机抽取、数量相当的一批protein_coding基因"，
#   其余流程(同一批filterByExpr/TMM/removeBatchEffect残差、同一个mRNA背景池、同一套
#   Spearman+置换检验FDR)完全不变，跑一遍"mRNA找mRNA搭档"的阴性对照。
# 逻辑：如果对照组(mRNA找mRNA)也呈现和31号脚本(mRNA找lncRNA)类似的高比例"显著"结果，
#   说明问题不在lncRNA本身，而是这套小样本量(n=16-58)+海量候选基因(5000-15000个)的
#   流程本身，在"挑最强的那个"这一步存在校准失效，几乎任何基因都能找到看似显著的搭档
#   ——那31号脚本的结果不能被解读为"lncRNA可预测性强"的证据。
# 命名沿用项目18号脚本(negative_control_sex_check)的阴性对照命名习惯。

# 数据根目录（原始工作区，含 rds 与 results/）由环境变量 AGENCRNA_ROOT 指定，见 configs/paths.example.env
PROJECT_ROOT <- Sys.getenv("AGENCRNA_ROOT")
if (!nzchar(PROJECT_ROOT)) stop("请先设置环境变量 AGENCRNA_ROOT")

suppressPackageStartupMessages({
  library(edgeR)
  library(limma)
  library(dplyr)
})

set.seed(20260901)

MIN_CELLS_PER_DONOR <- 20
MIN_DONORS_PER_UNIT <- 15
N_PERM <- 200

annot_dir <- file.path(PROJECT_ROOT, "rerun/09_aging_ncRNA/results/ncRNA_annotation")
annot <- read.csv(file.path(annot_dir, "gene_biotype_annotation_full.csv"))
protein_coding_genes <- unique(annot$query_gene[annot$gene_biotype == "protein_coding"])

sexchr <- read.csv(file.path(annot_dir, "sex_chromosome_genes.csv"))
chrY_genes <- unique(sexchr$gene_name[sexchr$seqnames == "Y"])
SEX_MARKER_EXCLUDE <- unique(c("XIST", chrY_genes))
protein_coding_genes <- setdiff(protein_coding_genes, SEX_MARKER_EXCLUDE)

raw <- readRDS(file.path(PROJECT_ROOT, "rerun/09_aging_ncRNA/results/pseudobulk/pseudobulk_all.rds"))
pseudobulk_list <- raw$pseudobulk
donor_meta_list <- raw$donor_meta

# 只对31号脚本里实际跑出结果的11个单元做对照，目标基因数量与31号脚本该单元的
# n_lncRNA_tested对齐(读取master_summary_by_celltype.csv)
master31 <- read.csv(file.path(PROJECT_ROOT, "rerun/09_aging_ncRNA/results/lncRNA_mRNA_correlation/master_summary_by_celltype.csv"))

out_dir <- file.path(PROJECT_ROOT, "rerun/09_aging_ncRNA/results/lncRNA_mRNA_correlation_negctrl")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

rank_scale <- function(mat) {
  r <- apply(mat, 2, rank)
  s <- scale(r)
  s[is.na(s)] <- 0
  s
}
spearman_matrix <- function(Xs, Ys, n) crossprod(Xs, Ys) / (n - 1)

master_rows <- list()
t_start_all <- Sys.time()

for (i in seq_len(nrow(master31))) {
  u <- master31$analysis_unit[i]
  n_target <- master31$n_lncRNA_tested[i]
  t0 <- Sys.time()

  dm <- donor_meta_list[[u]]
  keep <- dm$gender %in% c("F", "M") & dm$n_cells >= MIN_CELLS_PER_DONOR
  dm2 <- dm[keep, ]
  if (nrow(dm2) < MIN_DONORS_PER_UNIT) next
  dm2$Sex <- factor(dm2$gender, levels = c("F", "M"))
  dm2$exp_names <- factor(dm2$exp_names)
  dm2$age_c <- dm2$age - mean(dm2$age)

  pb <- pseudobulk_list[[u]]
  pb2 <- pb[, dm2$personid, drop = FALSE]

  y <- DGEList(counts = pb2, samples = dm2)
  design <- model.matrix(~ age_c + Sex + exp_names, data = dm2)
  keep_genes <- filterByExpr(y, design = design)
  y <- y[keep_genes, , keep.lib.sizes = FALSE]
  y <- calcNormFactors(y, method = "TMM")
  logcpm <- cpm(y, log = TRUE)
  logcpm_resid <- removeBatchEffect(logcpm, batch = dm2$exp_names, batch2 = dm2$Sex,
                                     design = model.matrix(~ age_c, data = dm2))

  mrna_all <- intersect(rownames(logcpm_resid), protein_coding_genes)
  if (length(mrna_all) < n_target + 50) next

  # 随机抽n_target个mRNA基因当"假目标"，剩余的当背景池(与31号脚本mRNA背景池规模对齐)
  fake_target <- sample(mrna_all, n_target)
  mrna_bg <- setdiff(mrna_all, fake_target)

  X <- t(logcpm_resid[mrna_bg, , drop = FALSE])
  Y <- t(logcpm_resid[fake_target, , drop = FALSE])
  n <- nrow(X)

  Xs <- rank_scale(X)
  Ys <- rank_scale(Y)
  R_obs <- spearman_matrix(Xs, Ys, n)

  best_idx <- apply(R_obs, 2, function(col) which.max(abs(col)))
  best_r <- R_obs[cbind(best_idx, seq_along(best_idx))]

  perm_maxr <- matrix(NA_real_, nrow = N_PERM, ncol = ncol(Ys))
  for (p in seq_len(N_PERM)) {
    perm_idx <- sample(n)
    Rp <- spearman_matrix(Xs, Ys[perm_idx, , drop = FALSE], n)
    perm_maxr[p, ] <- apply(abs(Rp), 2, max)
  }

  emp_p <- vapply(seq_along(best_r), function(k) {
    (1 + sum(perm_maxr[, k] >= abs(best_r[k]))) / (N_PERM + 1)
  }, numeric(1))
  fdr <- p.adjust(emp_p, method = "BH")

  n_fdr05 <- sum(fdr < 0.05)
  n_fdr25 <- sum(fdr < 0.25)
  elapsed <- round(as.numeric(difftime(Sys.time(), t0, units = "secs")), 1)
  cat(sprintf("[完成] %s (%.1fs, 阴性对照): n_donors=%d, mRNA背景=%d, 假目标=%d, FDR<0.05=%d(%.1f%%), FDR<0.25=%d(%.1f%%), best|r|中位数=%.3f, 最大=%.3f\n",
              u, elapsed, n, length(mrna_bg), length(fake_target), n_fdr05, 100 * n_fdr05 / length(fake_target),
              n_fdr25, 100 * n_fdr25 / length(fake_target), median(abs(best_r)), max(abs(best_r))))

  master_rows[[u]] <- data.frame(
    analysis_unit = u, n_donors = n, n_mRNA_background = length(mrna_bg), n_fake_target = length(fake_target),
    n_FDR_lt_0.05 = n_fdr05, pct_FDR_lt_0.05 = round(100 * n_fdr05 / length(fake_target), 2),
    n_FDR_lt_0.25 = n_fdr25, pct_FDR_lt_0.25 = round(100 * n_fdr25 / length(fake_target), 2),
    median_best_abs_r = round(median(abs(best_r)), 3),
    max_best_abs_r = round(max(abs(best_r)), 3)
  )
}

master_tbl <- do.call(rbind, master_rows)
write.csv(master_tbl, file.path(out_dir, "negctrl_master_summary_by_celltype.csv"), row.names = FALSE)

total_elapsed <- round(as.numeric(difftime(Sys.time(), t_start_all, units = "mins")), 1)
cat(sprintf("\n=== 阴性对照全部完成，总用时%.1f分钟 ===\n", total_elapsed))
print(master_tbl, row.names = FALSE)
cat("\n完成。\n")
