# 阶段9（新项目：用mRNA表达量预测lncRNA表达量）第1步：lncRNA-mRNA相关性检验，按细胞类型分开做。
# 背景见<AGENCRNA_ROOT>/expert_consultation_mRNA_predict_lncRNA.md。
#
# 方法学要点（与阶段8共用同一批donor-level pseudobulk数据，但这里不做年龄关联检验，
# 只测mRNA-lncRNA共表达关系本身）：
# 1. 分析单元 = 细胞类型/亚型，逐个独立计算，不跨类型合并（避免辛普森悖论式假相关，
#    见expert_consultation_mRNA_predict_lncRNA.md第三节引用文献）。剔除3个"pending_review"
#    的低置信度/待定簇（不是正式细胞类型）和捐献者数<15的稀有亚型(Naive CD8 T cell/
#    GZMK+ effector memory CD8 T等只有1个捐献者，无法做跨捐献者相关性)。
# 2. mRNA背景池 = protein_coding基因，剔除XIST+chrY基因(沿用27号脚本的性别混杂处理方式，
#    避免见到的"相关性"只是性别二分类结构)。
# 3. lncRNA目标集 = 长非编码RNA口径(lincRNA/antisense/processed_transcript/sense_intronic/
#    sense_overlapping/3prime_overlapping_ncRNA/bidirectional_promoter_lncRNA/macro_lncRNA/
#    non_coding)，不包括miRNA/snRNA/snoRNA等小分子ncRNA(那些是25号脚本is_ncRNA的子集，
#    但生物学上不是"lncRNA")，也**不预先按任何显著性筛选**——27号脚本只测了年龄关联显著
#    的79个候选ncRNA，本脚本测该细胞类型下filterByExpr后留下的全部lncRNA，避免选择偏差。
# 4. 批次校正：TMM归一化logCPM后用limma::removeBatchEffect(batch=exp_names, batch2=Sex,
#    design=model.matrix(~age_c))去除批次+性别混杂，**必须传design参数**——这是27号脚本
#    2026-09-01第3次修复才发现的坑：removeBatchEffect不传design时默认design=仅截距，
#    等价于假设batch与其余全部变量正交；本数据集batch-age R²=0.956，不传design会导致
#    batch系数把跟batch共线的age变异一并当噪声吸收删除(27号脚本诊断显示no_design版本
#    残差里年龄信号R²从原始0.26~0.72暴跌到0.003~0.046，几乎完全被删)。本脚本虽然目标
#    不是测年龄效应，但age是本数据集里唯一记录的、可能驱动真实mRNA-lncRNA跨捐献者
#    共变的生物学协变量(sex已作为batch2按惯例一并去除)，不保护会导致同样的信号丢失，
#    使相关性分析系统性欠功效(把真实的年龄驱动共表达也当批次噪声删掉)。方法与27号脚本
#    修复后版本保持一致，详见change.log 2026-09-01"外部专家审核发现更深层bug"记录。
# 5. 相关性：Spearman，通过"先对每个基因的表达值取秩、再对秩做Pearson相关"实现
#    (等价于Spearman，但可以用矩阵乘法crossprod批量算全部mRNA x lncRNA相关系数，
#    比逐对调用cor.test快几个数量级，置换检验循环几百次才跑得动)。
# 6. 显著性判定：每个lncRNA的"最强mRNA相关系数"(|r|最大者)其原始p值会因为"从上万个mRNA里
#    挑最强的那个"而系统性虚高(多重比较+选择偏差)，不能直接用cor.test的p值。改用置换检验：
#    把该细胞类型的lncRNA表达矩阵在捐献者间整体打乱(保留基因间的相关结构，只打断
#    mRNA-lncRNA的对应关系)，重新算一遍"每个lncRNA的最强相关系数"，重复N_PERM次，
#    得到经验零分布；真实值在零分布里的分位数换算成经验p值，再在同一细胞类型内部做
#    BH FDR校正。方法参考WGCNA置换构造零分布的标准做法及置换法FDR的方法学文献
#    (见expert_consultation_mRNA_predict_lncRNA.md第六节)。
# 7. N_PERM先设200做第一轮摸底(经验p值分辨率到0.005，足够判断"有没有信号"；
#    若某细胞类型显示强信号且需要更精确的p值，后续可以针对该细胞类型单独加大到1000+重跑，
#    不需要全部19个分析单元都跑大permutation数)。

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
TOP_N_PARTNERS_SAVE <- 20
FDR_SAVE_PARTNERS <- 0.25

annot_dir <- file.path(PROJECT_ROOT, "rerun/09_aging_ncRNA/results/ncRNA_annotation")
annot <- read.csv(file.path(annot_dir, "gene_biotype_annotation_full.csv"))

LNCRNA_BIOTYPES <- c("lincRNA", "antisense", "processed_transcript", "sense_intronic",
                      "sense_overlapping", "3prime_overlapping_ncRNA",
                      "bidirectional_promoter_lncRNA", "macro_lncRNA", "non_coding")
lncrna_genes_raw <- unique(annot$query_gene[annot$gene_biotype %in% LNCRNA_BIOTYPES])
protein_coding_genes <- unique(annot$query_gene[annot$gene_biotype == "protein_coding"])

# **关键去重步骤(2026-09-01首次运行后发现问题追加)**：25号脚本的biotype注释是按gene
# symbol匹配EnsDb，同一个symbol可能对应多个不同的Ensembl位点(同名但不同ENSG ID)，
# 其中一个是protein_coding、另一个恰好落在本项目的lncRNA biotype清单里(如CYB561D2:
# ENSG00000114395=protein_coding + ENSG00000271858=antisense；MEIOB/DAXX/PSMB1同理，
# 各自还有一个processed_transcript记录)。而表达矩阵里同名基因只有一列(CellRanger对
# 每个symbol只保留一个位点)，若不处理，这类"双重身份"symbol会同时出现在mRNA背景池
# 和lncRNA目标集里——对这类lncRNA计算"最强mRNA搭档"时，它自己也在mRNA候选池里，
# 会算出自己跟自己的相关系数=1.000，制造出虚假的"完美相关"，且被判定为最显著结果排到
# 结果表最前面(首次运行时cDC2/Whole_PBMC等多个单元的FDR最高候选清一色是这种自相关，
# 例：lncRNA_gene=="CYB561D2"时best_mRNA_partner也是"CYB561D2"本身)。
# 处理方式：任何同时出现在protein_coding和lncRNA候选清单里的symbol，一律从lncRNA目标集
# 剔除(判定为不干净的双重注释，宁可少测也不引入自相关污染；保留在mRNA背景池，因为
# 表达矩阵的该列更可能对应protein_coding位点，是CellRanger参考基因组的默认选择)。
ambiguous_symbols <- intersect(protein_coding_genes, lncrna_genes_raw)
lncrna_genes <- setdiff(lncrna_genes_raw, ambiguous_symbols)
cat("lncRNA目标集(全基因组注释口径，未按数据集内表达情况过滤):", length(lncrna_genes_raw), "个\n")
cat("其中与protein_coding symbol重名、判定为双重注释污染并剔除:", length(ambiguous_symbols), "个\n")
cat("剔除后lncRNA目标集:", length(lncrna_genes), "个\n")

sexchr <- read.csv(file.path(annot_dir, "sex_chromosome_genes.csv"))
chrY_genes <- unique(sexchr$gene_name[sexchr$seqnames == "Y"])
SEX_MARKER_EXCLUDE <- unique(c("XIST", chrY_genes))
n_before_exclude <- length(protein_coding_genes)
protein_coding_genes <- setdiff(protein_coding_genes, SEX_MARKER_EXCLUDE)
cat("mRNA背景池剔除性别标志基因(XIST+chrY):", n_before_exclude - length(protein_coding_genes), "个\n")
cat("protein_coding基因数(mRNA背景池，剔除后):", length(protein_coding_genes), "\n\n")

raw <- readRDS(file.path(PROJECT_ROOT, "rerun/09_aging_ncRNA/results/pseudobulk/pseudobulk_all.rds"))
pseudobulk_list <- raw$pseudobulk
donor_meta_list <- raw$donor_meta

EXCLUDE_UNITS <- c("Low_confidence_pending_review",
                    "Low_confidence_NK_leaning_pending_review",
                    "Mixed_CD4CD8_cytotoxic_pending_review")
units <- setdiff(names(pseudobulk_list), EXCLUDE_UNITS)
cat("候选分析单元数(已剔除3个pending_review桶):", length(units), "\n\n")

out_dir <- file.path(PROJECT_ROOT, "rerun/09_aging_ncRNA/results/lncRNA_mRNA_correlation")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# Spearman相关的高效矩阵实现：对每列取秩后standardize，crossprod一次性算出全部mRNA x lncRNA
# 相关系数矩阵；置换检验时只需重新standardize打乱后的lncRNA矩阵、再crossprod一次。
spearman_matrix <- function(X_ranked_scaled, Y_ranked_scaled, n) {
  crossprod(X_ranked_scaled, Y_ranked_scaled) / (n - 1)
}
rank_scale <- function(mat) {
  r <- apply(mat, 2, rank)
  s <- scale(r)
  s[is.na(s)] <- 0
  s
}

master_rows <- list()
t_start_all <- Sys.time()

for (u in units) {
  t0 <- Sys.time()
  dm <- donor_meta_list[[u]]
  keep <- dm$gender %in% c("F", "M") & dm$n_cells >= MIN_CELLS_PER_DONOR
  dm2 <- dm[keep, ]
  if (nrow(dm2) < MIN_DONORS_PER_UNIT) {
    cat(sprintf("[跳过] %s: 合格捐献者仅%d个(<%d阈值)\n", u, nrow(dm2), MIN_DONORS_PER_UNIT))
    next
  }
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

  mrna_bg <- intersect(rownames(logcpm_resid), protein_coding_genes)
  lnc_target <- intersect(rownames(logcpm_resid), lncrna_genes)

  if (length(mrna_bg) < 50 || length(lnc_target) < 5) {
    cat(sprintf("[跳过] %s: mRNA背景池=%d, lncRNA目标集=%d(filterByExpr过滤后)，太小无法分析\n",
                u, length(mrna_bg), length(lnc_target)))
    next
  }

  X <- t(logcpm_resid[mrna_bg, , drop = FALSE])   # donor x mRNA
  Y <- t(logcpm_resid[lnc_target, , drop = FALSE]) # donor x lncRNA
  n <- nrow(X)

  Xs <- rank_scale(X)
  Ys <- rank_scale(Y)

  R_obs <- spearman_matrix(Xs, Ys, n)  # mRNA x lncRNA

  best_idx <- apply(R_obs, 2, function(col) which.max(abs(col)))
  best_r <- R_obs[cbind(best_idx, seq_along(best_idx))]
  best_mrna <- mrna_bg[best_idx]

  perm_maxr <- matrix(NA_real_, nrow = N_PERM, ncol = ncol(Ys))
  for (p in seq_len(N_PERM)) {
    perm_idx <- sample(n)
    Rp <- spearman_matrix(Xs, Ys[perm_idx, , drop = FALSE], n)
    perm_maxr[p, ] <- apply(abs(Rp), 2, max)
  }

  emp_p <- vapply(seq_along(best_r), function(i) {
    (1 + sum(perm_maxr[, i] >= abs(best_r[i]))) / (N_PERM + 1)
  }, numeric(1))
  fdr <- p.adjust(emp_p, method = "BH")

  summary_tbl <- data.frame(
    analysis_unit = u,
    lncRNA_gene = lnc_target,
    best_mRNA_partner = best_mrna,
    spearman_r = as.numeric(best_r),
    abs_r = abs(as.numeric(best_r)),
    empirical_p = emp_p,
    FDR_within_unit = fdr,
    n_donors = n,
    n_mRNA_background = length(mrna_bg),
    n_lncRNA_tested = length(lnc_target)
  )
  summary_tbl <- summary_tbl[order(summary_tbl$FDR_within_unit, -summary_tbl$abs_r), ]

  unit_tag <- gsub("[^A-Za-z0-9]+", "_", u)
  write.csv(summary_tbl, file.path(out_dir, paste0(unit_tag, "_lncRNA_correlation_summary.csv")), row.names = FALSE)

  sig_lnc <- summary_tbl$lncRNA_gene[summary_tbl$FDR_within_unit < FDR_SAVE_PARTNERS]
  if (length(sig_lnc) > 0) {
    partner_rows <- list()
    for (g in sig_lnc) {
      col_idx <- match(g, lnc_target)
      r_vec <- R_obs[, col_idx]
      ord <- order(-abs(r_vec))
      topn <- min(TOP_N_PARTNERS_SAVE, length(r_vec))
      partner_rows[[g]] <- data.frame(
        analysis_unit = u, lncRNA_gene = g, mRNA_gene = mrna_bg[ord][seq_len(topn)],
        spearman_r = r_vec[ord][seq_len(topn)], rank = seq_len(topn)
      )
    }
    write.csv(do.call(rbind, partner_rows),
              file.path(out_dir, paste0(unit_tag, "_top", TOP_N_PARTNERS_SAVE, "_partners_FDRlt", FDR_SAVE_PARTNERS, ".csv")),
              row.names = FALSE)
  }

  n_fdr05 <- sum(summary_tbl$FDR_within_unit < 0.05)
  n_fdr25 <- sum(summary_tbl$FDR_within_unit < 0.25)
  elapsed <- round(as.numeric(difftime(Sys.time(), t0, units = "secs")), 1)
  cat(sprintf("[完成] %s (%.1fs): n_donors=%d, mRNA背景=%d, lncRNA测试=%d, FDR<0.05=%d(%.1f%%), FDR<0.25=%d(%.1f%%), best|r|中位数=%.3f, 最大=%.3f\n",
              u, elapsed, n, length(mrna_bg), length(lnc_target), n_fdr05, 100 * n_fdr05 / length(lnc_target),
              n_fdr25, 100 * n_fdr25 / length(lnc_target), median(summary_tbl$abs_r), max(summary_tbl$abs_r)))

  master_rows[[u]] <- data.frame(
    analysis_unit = u, n_donors = n, n_mRNA_background = length(mrna_bg), n_lncRNA_tested = length(lnc_target),
    n_FDR_lt_0.05 = n_fdr05, pct_FDR_lt_0.05 = round(100 * n_fdr05 / length(lnc_target), 2),
    n_FDR_lt_0.25 = n_fdr25, pct_FDR_lt_0.25 = round(100 * n_fdr25 / length(lnc_target), 2),
    median_best_abs_r = round(median(summary_tbl$abs_r), 3),
    max_best_abs_r = round(max(summary_tbl$abs_r), 3)
  )
}

master_tbl <- do.call(rbind, master_rows)
master_tbl <- master_tbl[order(-master_tbl$pct_FDR_lt_0.05), ]
write.csv(master_tbl, file.path(out_dir, "master_summary_by_celltype.csv"), row.names = FALSE)

total_elapsed <- round(as.numeric(difftime(Sys.time(), t_start_all, units = "mins")), 1)
cat(sprintf("\n=== 全部分析单元完成，总用时%.1f分钟 ===\n", total_elapsed))
cat("\n=== 各细胞类型lncRNA-mRNA相关性汇总(按FDR<0.05占比降序) ===\n")
print(master_tbl, row.names = FALSE)
cat("\n已保存到:", out_dir, "\n完成。\n")
