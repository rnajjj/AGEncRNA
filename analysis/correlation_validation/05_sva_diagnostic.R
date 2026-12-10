# 排查第4步中期发现的问题：清除age主导混杂(02号脚本)后，真实分析与阴性对照的
# FDR<0.05占比仍然几乎无法区分(单元1 CD14monocyte: 92.2% vs 95.7%；单元2 CD56dim NK
# cell: 98.8% vs 99.1%)。02号脚本PCA显示清除age后PC2(13.6%)/PC3(10.7%)等主成分与
# 已知协变量(age/Sex/exp_names/n_cells) R²均接近0，说明存在未知的"隐藏因子"结构继续
# 驱动这种普遍性假阳性。本脚本用SVA(surrogate variable analysis)在cDC2(最小、跑得快
# 的单元)上做快速诊断：无监督模式估计隐藏因子(mod=mod0=~1，因为本项目没有"变量of
# interest"需要保护，纯粹是探索性筛选)，回归掉这些隐藏因子后，重新对比真实分析
# vs 阴性对照的FDR<0.05占比是否能拉开差距。
# 若能拉开：说明隐藏因子确实是罪魁祸首，值得把SVA流程推广到全部11个单元重新跑第4步。
# 若拉不开：说明问题不是可去除的混杂，而是"大K小n"下的固有统计学限制(此前
# rerun/09_aging_ncRNA/33号脚本置换次数敏感性分析已经提示过这种可能性)，需要换策略
# (如转向候选数小得多的多基因群体分析，而非继续在单基因层面加码)。

# 数据根目录（原始工作区，含 rds 与 results/）由环境变量 AGENCRNA_ROOT 指定，见 configs/paths.example.env
PROJECT_ROOT <- Sys.getenv("AGENCRNA_ROOT")
if (!nzchar(PROJECT_ROOT)) stop("请先设置环境变量 AGENCRNA_ROOT")

suppressPackageStartupMessages({
  library(edgeR)
  library(limma)
  library(sva)
})

set.seed(20260902)
N_PERM <- 500  # 诊断用，比正式的1000略少，先看方向对不对

annot_dir <- file.path(PROJECT_ROOT, "rerun/09_aging_ncRNA/results/ncRNA_annotation")
annot <- read.csv(file.path(annot_dir, "gene_biotype_annotation_full.csv"))
LNCRNA_BIOTYPES <- c("lincRNA", "antisense", "processed_transcript", "sense_intronic",
                      "sense_overlapping", "3prime_overlapping_ncRNA",
                      "bidirectional_promoter_lncRNA", "macro_lncRNA", "non_coding")
lncrna_genes_raw <- unique(annot$query_gene[annot$gene_biotype %in% LNCRNA_BIOTYPES])
protein_coding_genes_raw <- unique(annot$query_gene[annot$gene_biotype == "protein_coding"])
ambiguous_symbols <- intersect(protein_coding_genes_raw, lncrna_genes_raw)
lncrna_genes_clean <- setdiff(lncrna_genes_raw, ambiguous_symbols)
sexchr <- read.csv(file.path(annot_dir, "sex_chromosome_genes.csv"))
chrY_genes <- unique(sexchr$gene_name[sexchr$seqnames == "Y"])
protein_coding_genes_clean <- setdiff(protein_coding_genes_raw, unique(c("XIST", chrY_genes)))

raw <- readRDS(file.path(PROJECT_ROOT, "rerun/09_aging_ncRNA/results/pseudobulk/pseudobulk_all.rds"))
u <- "cDC2"
dm <- raw$donor_meta[[u]]
keep <- dm$gender %in% c("F", "M") & dm$n_cells >= 20
dm2 <- dm[keep, ]
dm2$Sex <- factor(dm2$gender, levels = c("F", "M"))
dm2$exp_names <- factor(dm2$exp_names)

pb2 <- raw$pseudobulk[[u]][, dm2$personid, drop = FALSE]
y <- DGEList(counts = pb2, samples = dm2)
design_filt <- model.matrix(~ Sex + exp_names, data = dm2)
y <- y[filterByExpr(y, design = design_filt), , keep.lib.sizes = FALSE]
y <- calcNormFactors(y, method = "TMM")
logcpm <- cpm(y, log = TRUE)

# 防御性清理：sva()第1次尝试报错"'x' contains missing values"，排查发现是内部迭代
# 对极低方差/异常基因数值不稳定导致NA/Inf。这里显式剔除任何含NA/Inf或方差为0的基因行，
# 避免这类边缘基因拖垮整个SVA估计
n_before_clean <- nrow(logcpm)
has_bad <- apply(logcpm, 1, function(r) any(!is.finite(r))) | (apply(logcpm, 1, var) <= 0)
logcpm <- logcpm[!has_bad, , drop = FALSE]
cat(sprintf("防御性清理：剔除含NA/Inf或零方差的基因%d个，剩%d个\n", n_before_clean - nrow(logcpm), nrow(logcpm)))

out_txt <- file.path(PROJECT_ROOT, "corre_test/results/sva_diagnostic_cDC2.txt")
err_txt <- file.path(PROJECT_ROOT, "corre_test/results/sva_diagnostic_cDC2_ERROR.txt")
sink(out_txt, split = TRUE)
# R层面的错误/警告直接自己写文件，不依赖conda run包装器打印子进程输出这条链路
# (该链路遇中文字符会崩溃丢失信息，见此前多次记录)
options(error = function() {
  err_msg <- paste(capture.output(traceback(2)), collapse = "\n")
  cat(sprintf("R error occurred:\n%s\n\nlast error message: %s\n", err_msg, geterrmessage()),
      file = err_txt)
  sink()
  quit(status = 1)
})

cat(sprintf("cDC2: n_donors=%d, filterByExpr后基因数=%d\n\n", nrow(dm2), nrow(logcpm)))

# 无监督模式估计隐藏因子数量(mod=mod0=仅截距，没有变量of interest需要保护)
mod1 <- model.matrix(~ 1, data = dm2)
mod0 <- model.matrix(~ 1, data = dm2)
n_sv <- num.sv(logcpm, mod1, method = "be")
cat(sprintf("num.sv()估计的隐藏因子数量: %d\n", n_sv))
if (n_sv < 1) n_sv <- 3  # 保底至少估3个看看效果，避免估计为0导致无法比较
sva_res <- tryCatch(
  sva(logcpm, mod1, mod0, n.sv = n_sv, method = "two-step"),
  error = function(e) {
    cat(sprintf("sva()调用报错(two-step): %s\n", conditionMessage(e)), file = err_txt, append = TRUE)
    NULL
  }
)
if (is.null(sva_res)) {
  cat("sva()失败，脚本终止，详见ERROR文件\n")
  sink()
  quit(status = 1)
}
cat(sprintf("实际估计出的隐藏因子数量: %d\n\n", sva_res$n.sv))

SV <- sva_res$sv
cat("=== 隐藏因子(SV)与已知协变量的关联(R²，粗查前3个SV是否对应已知的age/batch结构) ===\n")
# 需要age数值(此单元前面代码没读age，这里补充)
age_vec <- dm2$age
for (i in seq_len(min(3, ncol(SV)))) {
  cat(sprintf("SV%d ~ age: R²=%.3f | ~Sex: R²=%.3f | ~exp_names: R²=%.3f\n", i,
              summary(lm(SV[,i] ~ age_vec))$r.squared,
              summary(lm(SV[,i] ~ dm2$Sex))$r.squared,
              summary(lm(SV[,i] ~ dm2$exp_names))$r.squared))
}

# 回归掉全部SV(不再额外用removeBatchEffect去batch/Sex，因为mod=mod0=~1的无监督SVA
# 本身就会把batch/Sex相关的结构一并发现并纳入SV里，重复去除没有必要)
design_sv <- model.matrix(~ SV)
fit <- lmFit(logcpm, design_sv)
logcpm_resid_sva <- residuals(fit, logcpm)

cat("\n=== SVA校正后PCA：前5个主成分解释方差 + 与已知协变量的关联 ===\n")
pca <- prcomp(t(logcpm_resid_sva), center = TRUE, scale. = FALSE)
var_explained <- (pca$sdev^2) / sum(pca$sdev^2)
for (i in 1:5) {
  cat(sprintf("PC%d: %.1f%%方差, ~age R²=%.3f, ~Sex R²=%.3f, ~exp_names R²=%.3f\n",
              i, 100 * var_explained[i],
              summary(lm(pca$x[,i] ~ age_vec))$r.squared,
              summary(lm(pca$x[,i] ~ dm2$Sex))$r.squared,
              summary(lm(pca$x[,i] ~ dm2$exp_names))$r.squared))
}

# 用SVA校正后的残差重新做"真实 vs 阴性对照"对比(cDC2专用，检出率过滤后的lncRNA清单
# 直接从03号脚本已算好的结果复用，避免重复计算)
gl <- readRDS(file.path(PROJECT_ROOT, "corre_test/results/clean_residuals/cDC2_gene_lists.rds"))
mrna_genes <- intersect(gl$mrna_genes, rownames(logcpm_resid_sva))
lncrna_genes <- intersect(gl$lncrna_genes, rownames(logcpm_resid_sva))
cat(sprintf("\nmRNA背景池=%d, lncRNA目标=%d(SVA校正后仍在基因清单里的交集)\n", length(mrna_genes), length(lncrna_genes)))

rank_scale <- function(mat) { r <- apply(mat, 2, rank); s <- scale(r); s[is.na(s)] <- 0; s }
spearman_matrix <- function(Xs, Ys, n) crossprod(Xs, Ys) / (n - 1)

run_one <- function(resid_mat, target_genes, bg_genes, n_perm) {
  X <- t(resid_mat[bg_genes, , drop = FALSE]); Y <- t(resid_mat[target_genes, , drop = FALSE])
  n <- nrow(X); Xs <- rank_scale(X); Ys <- rank_scale(Y)
  R_obs <- spearman_matrix(Xs, Ys, n)
  best_idx <- apply(R_obs, 2, function(col) which.max(abs(col)))
  best_r <- R_obs[cbind(best_idx, seq_along(best_idx))]
  perm_maxr <- matrix(NA_real_, nrow = n_perm, ncol = ncol(Ys))
  for (p in seq_len(n_perm)) {
    perm_idx <- sample(n)
    Rp <- spearman_matrix(Xs, Ys[perm_idx, , drop = FALSE], n)
    perm_maxr[p, ] <- apply(abs(Rp), 2, max)
  }
  emp_p <- vapply(seq_along(best_r), function(i) (1 + sum(perm_maxr[, i] >= abs(best_r[i]))) / (n_perm + 1), numeric(1))
  fdr <- p.adjust(emp_p, method = "BH")
  list(fdr = fdr, abs_r = abs(as.numeric(best_r)))
}

cat("\n=== SVA校正后：真实分析 vs 阴性对照 ===\n")
res_real <- run_one(logcpm_resid_sva, lncrna_genes, mrna_genes, N_PERM)
fake_target <- sample(mrna_genes, length(lncrna_genes))
bg_neg <- setdiff(mrna_genes, fake_target)
res_neg <- run_one(logcpm_resid_sva, fake_target, bg_neg, N_PERM)

cat(sprintf("真实分析: FDR<0.05占比=%.1f%%(%d/%d), best|r|中位数=%.3f\n",
            100 * mean(res_real$fdr < 0.05), sum(res_real$fdr < 0.05), length(res_real$fdr), median(res_real$abs_r)))
cat(sprintf("阴性对照: FDR<0.05占比=%.1f%%(%d/%d), best|r|中位数=%.3f\n",
            100 * mean(res_neg$fdr < 0.05), sum(res_neg$fdr < 0.05), length(res_neg$fdr), median(res_neg$abs_r)))
cat(sprintf("\n对照：SVA校正前(02号脚本简单batch+Sex去除版)cDC2的真实/阴性对照数值见04号脚本正式结果\n"))
cat("\n完成。\n")
sink()
