# 排查31/32号脚本"几乎所有基因都显著"的异常结果：阴性对照(32号脚本，mRNA找mRNA，
# target/background严格互斥，不受自相关污染影响)显示94%-100%的假目标基因也能在
# 该细胞类型内找到FDR<0.05的"显著"mRNA搭档，与31号脚本(lncRNA找mRNA)修复前的比例
# 几乎一样高——说明问题不是(只是)自相关污染，整套"从K个候选里挑最强、置换检验定显著性"
# 的流程本身在小样本量(n=16-58)+海量候选基因(5000-15000)场景下可能存在校准问题。
# 本脚本用cDC2(最小单元，n=24，跑得最快)做两项排查：
# (a) 验证"秩变换+crossprod矩阵乘法"实现的Spearman相关系数与R内置cor(method="spearman")
#     完全一致(排除自己写的"提速版"实现本身有计算错误的可能)。
# (b) 固定同一批随机抽取的"假目标"基因，分别用N_PERM=200(现有设置)和N_PERM=3000跑一遍
#     置换检验，比较"最强相关系数"经验零分布的分位数、以及FDR<0.05占比是否随N_PERM增大
#     而明显下降。用于判断：如果N_PERM=200→3000时占比大幅下降，说明主因是permutation
#     数太少、零分布尾部估计不稳；如果占比基本不变(仍然90%+)，说明是更根本的统计学
#     现象——小n、海量候选基因下，"最强相关系数"的真实零分布本身(不管置换多少次)
#     期望值就很高(极值统计:n个iid正态量的max，均值随候选数K的对数增长)，不是
#     实现或置换次数的问题，需要换更保守的判定框架(如限制候选基因数、要求交叉验证
#     复现、或采用收缩估计方法)才能解决。

# 数据根目录（原始工作区，含 rds 与 results/）由环境变量 AGENCRNA_ROOT 指定，见 configs/paths.example.env
PROJECT_ROOT <- Sys.getenv("AGENCRNA_ROOT")
if (!nzchar(PROJECT_ROOT)) stop("请先设置环境变量 AGENCRNA_ROOT")

suppressPackageStartupMessages({
  library(edgeR)
  library(limma)
  library(dplyr)
})

set.seed(20260901)

# conda run包装器在打印捕获到的子进程stdout时，遇到中文字符触发cp1252编码崩溃
# (项目已知问题，见change.log 2026-08-19)，本脚本没有CSV产出、结果完全依赖console打印，
# 上一次运行(任务b4h2igbdw)因此把全部诊断结果丢失。改用sink()让R直接把输出写到文件，
# 绕开conda对stdout的二次捕获/打印环节。
out_txt <- file.path(PROJECT_ROOT, "rerun/09_aging_ncRNA/results/lncRNA_mRNA_correlation_negctrl/permutation_calibration_diagnostic_output.txt")
sink(out_txt, split = TRUE)

annot_dir <- file.path(PROJECT_ROOT, "rerun/09_aging_ncRNA/results/ncRNA_annotation")
annot <- read.csv(file.path(annot_dir, "gene_biotype_annotation_full.csv"))
protein_coding_genes <- unique(annot$query_gene[annot$gene_biotype == "protein_coding"])
sexchr <- read.csv(file.path(annot_dir, "sex_chromosome_genes.csv"))
chrY_genes <- unique(sexchr$gene_name[sexchr$seqnames == "Y"])
protein_coding_genes <- setdiff(protein_coding_genes, unique(c("XIST", chrY_genes)))

raw <- readRDS(file.path(PROJECT_ROOT, "rerun/09_aging_ncRNA/results/pseudobulk/pseudobulk_all.rds"))
u <- "cDC2"
dm <- raw$donor_meta[[u]]
keep <- dm$gender %in% c("F", "M") & dm$n_cells >= 20
dm2 <- dm[keep, ]
dm2$Sex <- factor(dm2$gender, levels = c("F", "M"))
dm2$exp_names <- factor(dm2$exp_names)
dm2$age_c <- dm2$age - mean(dm2$age)

pb2 <- raw$pseudobulk[[u]][, dm2$personid, drop = FALSE]
y <- DGEList(counts = pb2, samples = dm2)
design <- model.matrix(~ age_c + Sex + exp_names, data = dm2)
y <- y[filterByExpr(y, design = design), , keep.lib.sizes = FALSE]
y <- calcNormFactors(y, method = "TMM")
logcpm <- cpm(y, log = TRUE)
logcpm_resid <- removeBatchEffect(logcpm, batch = dm2$exp_names, batch2 = dm2$Sex,
                                   design = model.matrix(~ age_c, data = dm2))

mrna_all <- intersect(rownames(logcpm_resid), protein_coding_genes)
cat(sprintf("cDC2: n_donors=%d, mRNA候选池=%d\n\n", nrow(dm2), length(mrna_all)))

fake_target <- sample(mrna_all, 359)  # 与31/32号脚本cDC2的目标数对齐
mrna_bg <- setdiff(mrna_all, fake_target)

X <- t(logcpm_resid[mrna_bg, , drop = FALSE])
Y <- t(logcpm_resid[fake_target, , drop = FALSE])
n <- nrow(X)

rank_scale <- function(mat) {
  r <- apply(mat, 2, rank)
  s <- scale(r)
  s[is.na(s)] <- 0
  s
}
Xs <- rank_scale(X)
Ys <- rank_scale(Y)
R_obs <- crossprod(Xs, Ys) / (n - 1)

# --- (a) 正确性校验：抽5对随机基因，对比快速实现 vs R内置cor(method="spearman") ---
cat("=== (a) Spearman实现正确性校验(5个随机基因对) ===\n")
set.seed(1)
check_i <- sample(seq_len(ncol(X)), 5)
check_j <- sample(seq_len(ncol(Y)), 5)
for (k in 1:5) {
  fast_r <- R_obs[check_i[k], check_j[k]]
  base_r <- cor(X[, check_i[k]], Y[, check_j[k]], method = "spearman")
  cat(sprintf("  %s vs %s: 快速实现r=%.6f, base R cor()=%.6f, 差值=%.2e\n",
              mrna_bg[check_i[k]], fake_target[check_j[k]], fast_r, base_r, abs(fast_r - base_r)))
}

best_idx <- apply(R_obs, 2, function(col) which.max(abs(col)))
best_r <- R_obs[cbind(best_idx, seq_along(best_idx))]
cat(sprintf("\n观测到的最强相关系数：中位数=%.3f，第10百分位=%.3f，最小值=%.3f\n",
            median(abs(best_r)), quantile(abs(best_r), 0.10), min(abs(best_r))))

# --- (b) N_PERM=200 vs 3000 比较 ---
run_perm <- function(n_perm) {
  perm_maxr <- matrix(NA_real_, nrow = n_perm, ncol = ncol(Ys))
  set.seed(42)  # 固定种子，两组置换用同一批随机排列的前綴，公平比较
  for (p in seq_len(n_perm)) {
    perm_idx <- sample(n)
    Rp <- crossprod(Xs, Ys[perm_idx, , drop = FALSE]) / (n - 1)
    perm_maxr[p, ] <- apply(abs(Rp), 2, max)
  }
  emp_p <- vapply(seq_along(best_r), function(i) {
    (1 + sum(perm_maxr[, i] >= abs(best_r[i]))) / (n_perm + 1)
  }, numeric(1))
  fdr <- p.adjust(emp_p, method = "BH")
  list(perm_maxr = perm_maxr, emp_p = emp_p, fdr = fdr)
}

cat("\n=== (b) N_PERM=200 ===\n")
t0 <- Sys.time()
res200 <- run_perm(200)
cat(sprintf("耗时%.1fs\n", as.numeric(difftime(Sys.time(), t0, units = "secs"))))
cat(sprintf("零分布(单次置换的最强|r|)分位数： 50%%=%.3f 90%%=%.3f 99%%=%.3f 最大=%.3f\n",
            quantile(res200$perm_maxr, 0.5), quantile(res200$perm_maxr, 0.9),
            quantile(res200$perm_maxr, 0.99), max(res200$perm_maxr)))
cat(sprintf("FDR<0.05占比: %.1f%% (%d/%d)\n", 100*mean(res200$fdr < 0.05), sum(res200$fdr < 0.05), length(res200$fdr)))
cat(sprintf("经验p值触底(=1/201=0.004975)的基因数: %d/%d\n", sum(res200$emp_p < 0.005), length(res200$emp_p)))

cat("\n=== (b) N_PERM=3000 ===\n")
t0 <- Sys.time()
res3000 <- run_perm(3000)
cat(sprintf("耗时%.1fs\n", as.numeric(difftime(Sys.time(), t0, units = "secs"))))
cat(sprintf("零分布(单次置换的最强|r|)分位数： 50%%=%.3f 90%%=%.3f 99%%=%.3f 最大=%.3f\n",
            quantile(res3000$perm_maxr, 0.5), quantile(res3000$perm_maxr, 0.9),
            quantile(res3000$perm_maxr, 0.99), max(res3000$perm_maxr)))
cat(sprintf("FDR<0.05占比: %.1f%% (%d/%d)\n", 100*mean(res3000$fdr < 0.05), sum(res3000$fdr < 0.05), length(res3000$fdr)))
cat(sprintf("经验p值触底(=1/3001=0.000333)的基因数: %d/%d\n", sum(res3000$emp_p < 1/3001+1e-9), length(res3000$emp_p)))

cat("\n=== 结论判定 ===\n")
cat(sprintf("FDR<0.05占比变化: %.1f%% (N=200) -> %.1f%% (N=3000)\n",
            100*mean(res200$fdr < 0.05), 100*mean(res3000$fdr < 0.05)))
cat("若占比大幅下降(如降到<50%)，说明主因是置换次数不足、零分布尾部估计不稳。\n")
cat("若占比基本不变(仍>80%)，说明是小n+海量候选基因下的极值统计现象(winner's curse)，\n")
cat("  不是实现或置换次数的问题，需要换更保守的判定框架，而非单纯加大N_PERM。\n")
cat("完成。\n")
sink()
