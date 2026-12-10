# 阶段8 ncRNA专项分析第3步(a)：候选ncRNA的共表达mRNA伙伴基因提取。
# 候选ncRNA = 26号脚本(ncRNA子集内部重新算FDR)里FDR<0.25的ncRNA，按FDR分两档标记：
#   高置信候选(high_confidence): FDR<0.05
#   探索性候选(exploratory): 0.05<=FDR<0.25
# 背景mRNA基因 = 25号脚本biotype注释里gene_biotype=="protein_coding"的基因，
#   且必须是该分析单元edgeR filterByExpr后实际保留、参与过批次固定效应模型拟合的基因。
# 批次校正：该数据集批次(exp_names)与年龄R²=0.956，是全局性混杂因素；
#   直接用原始logCPM算ncRNA-mRNA相关性有重新引入"批次驱动伪相关"的风险(与本阶段
#   开头baseline模型踩过的坑同源)。这里用limma::removeBatchEffect()对logCPM按
#   exp_names去除批次效应后，再在残差上算Spearman相关(与19号脚本的批次固定效应
#   模型使用同一个design的批次变量，方法保持一致)。
# **同时回归掉Sex**(2026-09-01第1次修复)：19号脚本的年龄关联检验模型含Sex协变量，
#   若这里只去批次不去性别，会导致XIST这类性别标志ncRNA的"伙伴基因"被大量
#   Y染色体基因(与性别的相关系数接近-1)污染，而非反映真实的年龄相关共表达。
#   用removeBatchEffect(batch=exp_names, batch2=Sex)保持协变量集合与19号脚本一致。
# **排除性染色体基因**(2026-09-01第2次修复——第1次修复不够)：验证发现仅靠
#   removeBatchEffect(batch2=Sex)回归掉性别均值，并不能消除XIST与Y染色体基因之间
#   的强相关(残差相关性仍有-0.87~-0.96)——因为XIST/Y染色体基因的表达几乎是性别的
#   确定性(近二值)函数，组内(同性别内)的微弱残余变异仍然共享同一批技术/测量噪声结构，
#   线性去均值不足以打断这种近乎确定性的关系。改为直接把XIST和chrY基因从mRNA背景池
#   里剔除(用EnsDb.Hsapiens.v86的seqnames信息判定，见results/ncRNA_annotation/
#   sex_chromosome_genes.csv)，避免任何候选ncRNA的"伙伴基因"里出现这类性别标志基因，
#   而不是依赖残差化去"淡化"它们。chrX其余基因(约2399个，多数无显著性别差异表达)不剔除，
#   避免过度剔除真实生物学信号。
# **修复design参数缺失**(2026-09-01第3次修复，外部专家审核发现)：removeBatchEffect()
#   未传design参数时默认design=matrix(1,ncol(x),1)(只有截距)，等价于假设batch/batch2与
#   全部其他变量正交。本数据集age~batch的R²=0.956，此假设被严重违反——不传design会导致
#   批次效应估计把跟批次共线的年龄变异一并吸收掉。用30号脚本的PCA诊断证实：不传design时，
#   残差矩阵前5个PC的age_c累计R²降到0.003~0.046(比原始logCPM的0.26~0.72还低)，年龄信号
#   基本被清空；传入design=model.matrix(~age_c)保护年龄信号后，累计R²恢复到0.90~1.00。
#   现改为removeBatchEffect(batch=exp_names, batch2=Sex, design=model.matrix(~age_c))。
#   注：这只修正"残差化时误删年龄信号"这一代码bug，不能、也不试图解决age~batch本身的
#   设计层面混杂(该限制是数据固有的，与19号脚本用批次固定效应模型时面对的限制相同)。
# 相关性：Spearman(rank-based，不假设线性/正态关系)，在同一分析单元(细胞类型)内部
#   计算，不跨细胞类型混用。
# 伙伴基因：每个候选ncRNA固定取|r|最大的Top 200个mRNA基因(用户确认的参数)。
# 置换检验(2026-09-01新增，外部专家建议)：对每个候选ncRNA，打乱其样本(捐献者)标签
#   N_PERM次，每次重算Top200的|r|截断值，得到零分布；经验p = 零分布里截断值>=观测截断值
#   的比例，用于判断该候选ncRNA的Top200伙伴基因是否与纯噪声有区别。

# 数据根目录（原始工作区，含 rds 与 results/）由环境变量 AGENCRNA_ROOT 指定，见 configs/paths.example.env
PROJECT_ROOT <- Sys.getenv("AGENCRNA_ROOT")
if (!nzchar(PROJECT_ROOT)) stop("请先设置环境变量 AGENCRNA_ROOT")

suppressPackageStartupMessages({
  library(edgeR)
  library(limma)
  library(dplyr)
})

MIN_CELLS_PER_DONOR <- 20
FDR_EXPLORATORY <- 0.25
FDR_HIGH_CONFIDENCE <- 0.05
TOP_N_PARTNERS <- 200
N_PERM <- 1000
set.seed(20260901)

annot <- read.csv(file.path(PROJECT_ROOT, "rerun/09_aging_ncRNA/results/ncRNA_annotation/gene_biotype_annotation_full.csv"))
protein_coding_genes <- unique(annot$query_gene[annot$gene_biotype == "protein_coding"])

sexchr <- read.csv(file.path(PROJECT_ROOT, "rerun/09_aging_ncRNA/results/ncRNA_annotation/sex_chromosome_genes.csv"))
chrY_genes <- unique(sexchr$gene_name[sexchr$seqnames == "Y"])
SEX_MARKER_EXCLUDE <- unique(c("XIST", chrY_genes))
n_before_exclude <- length(protein_coding_genes)
protein_coding_genes <- setdiff(protein_coding_genes, SEX_MARKER_EXCLUDE)
cat("mRNA背景池剔除性别标志基因(XIST+chrY):", n_before_exclude - length(protein_coding_genes), "个\n")
cat("protein_coding基因数(mRNA背景池，剔除后):", length(protein_coding_genes), "\n\n")

raw <- readRDS(file.path(PROJECT_ROOT, "rerun/09_aging_ncRNA/results/pseudobulk/pseudobulk_all.rds"))
pseudobulk_list <- raw$pseudobulk
donor_meta_list <- raw$donor_meta

subset_dir <- file.path(PROJECT_ROOT, "rerun/09_aging_ncRNA/results/ncRNA_subset_DE")
out_dir <- file.path(PROJECT_ROOT, "rerun/09_aging_ncRNA/results/ncRNA_mRNA_partners")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

units <- names(pseudobulk_list)
master_rows <- list()

for (u in units) {
  unit_tag <- gsub("[^A-Za-z0-9]+", "_", u)
  subset_f <- file.path(subset_dir, paste0(unit_tag, "_ncRNA_subset_results.csv"))
  if (!file.exists(subset_f)) next

  sub <- read.csv(subset_f)
  cand <- sub[sub$FDR_ncRNA_subset < FDR_EXPLORATORY, ]
  if (nrow(cand) == 0) next
  cand$tier <- ifelse(cand$FDR_ncRNA_subset < FDR_HIGH_CONFIDENCE, "high_confidence", "exploratory")

  pb <- pseudobulk_list[[u]]
  dm <- donor_meta_list[[u]]
  keep <- dm$gender %in% c("F", "M") & dm$n_cells >= MIN_CELLS_PER_DONOR
  dm2 <- dm[keep, ]
  dm2$Sex <- factor(dm2$gender, levels = c("F", "M"))
  dm2$age_c <- dm2$age - mean(dm2$age)
  dm2$exp_names <- factor(dm2$exp_names)
  pb2 <- pb[, dm2$personid, drop = FALSE]

  y <- DGEList(counts = pb2, samples = dm2)
  design <- model.matrix(~ age_c + Sex + exp_names, data = dm2)
  keep_genes <- filterByExpr(y, design = design)
  y <- y[keep_genes, , keep.lib.sizes = FALSE]
  y <- calcNormFactors(y, method = "TMM")
  logcpm <- cpm(y, log = TRUE)

  design_age <- model.matrix(~ age_c, data = dm2)
  logcpm_resid <- removeBatchEffect(logcpm, batch = dm2$exp_names, batch2 = dm2$Sex, design = design_age)

  mrna_bg <- intersect(rownames(logcpm_resid), protein_coding_genes)
  cand_in_data <- cand[cand$gene %in% rownames(logcpm_resid), ]

  if (nrow(cand_in_data) == 0 || length(mrna_bg) == 0) {
    cat(sprintf("[跳过] %s: 候选ncRNA或mRNA背景池在过滤后表达矩阵里为空\n", u))
    next
  }

  X <- t(logcpm_resid[mrna_bg, , drop = FALSE])  # donor x mRNA gene

  unit_partner_rows <- list()
  for (i in seq_len(nrow(cand_in_data))) {
    g <- cand_in_data$gene[i]
    y_vec <- as.numeric(logcpm_resid[g, ])
    r_vec <- as.numeric(cor(X, y_vec, method = "spearman", use = "pairwise.complete.obs"))
    names(r_vec) <- mrna_bg
    r_vec <- r_vec[!is.na(r_vec)]
    ord <- order(-abs(r_vec))
    top_n <- min(TOP_N_PARTNERS, length(r_vec))
    top <- r_vec[ord][seq_len(top_n)]
    observed_cutoff <- abs(top[top_n])

    null_cutoff <- replicate(N_PERM, {
      y_perm <- sample(y_vec)
      r_perm <- as.numeric(cor(X, y_perm, method = "spearman", use = "pairwise.complete.obs"))
      r_perm <- r_perm[!is.na(r_perm)]
      sort(abs(r_perm), decreasing = TRUE)[top_n]
    })
    perm_p <- mean(null_cutoff >= observed_cutoff)

    unit_partner_rows[[g]] <- data.frame(
      analysis_unit = u, ncRNA_gene = g, tier = cand_in_data$tier[i],
      FDR_ncRNA_subset = cand_in_data$FDR_ncRNA_subset[i],
      mRNA_gene = names(top), spearman_r = as.numeric(top),
      rank = seq_len(top_n), observed_top200_cutoff = observed_cutoff,
      null_median_cutoff = median(null_cutoff), perm_p = perm_p
    )
  }
  unit_partner_tbl <- do.call(rbind, unit_partner_rows)
  write.csv(unit_partner_tbl, file.path(out_dir, paste0(unit_tag, "_partners_top", TOP_N_PARTNERS, ".csv")), row.names = FALSE)

  cat(sprintf("[完成] %s: 候选ncRNA=%d个(高置信%d/探索性%d), mRNA背景池=%d个, 每个候选提取Top%d伙伴基因\n",
              u, nrow(cand_in_data), sum(cand_in_data$tier == "high_confidence"),
              sum(cand_in_data$tier == "exploratory"), length(mrna_bg), TOP_N_PARTNERS))

  master_rows[[u]] <- data.frame(
    analysis_unit = u, n_donors = nrow(dm2), n_candidate_ncRNA = nrow(cand_in_data),
    n_high_confidence = sum(cand_in_data$tier == "high_confidence"),
    n_exploratory = sum(cand_in_data$tier == "exploratory"),
    n_mRNA_background = length(mrna_bg)
  )
}

master_tbl <- do.call(rbind, master_rows)
write.csv(master_tbl, file.path(out_dir, "candidate_ncRNA_master_summary.csv"), row.names = FALSE)

# 每个候选ncRNA的置换检验结果单独汇总一张表(去重，一行一个候选)
all_partner_files <- list.files(out_dir, pattern = paste0("_partners_top", TOP_N_PARTNERS, "\\.csv$"), full.names = TRUE)
perm_summary <- do.call(rbind, lapply(all_partner_files, function(f) {
  d <- read.csv(f)
  agg <- unique(d[, c("analysis_unit", "ncRNA_gene", "tier", "FDR_ncRNA_subset", "observed_top200_cutoff", "null_median_cutoff", "perm_p")])
  agg
}))
perm_summary <- perm_summary[order(perm_summary$perm_p), ]
write.csv(perm_summary, file.path(out_dir, "candidate_ncRNA_permutation_summary.csv"), row.names = FALSE)

cat("\n=== 候选ncRNA及伙伴基因提取汇总 ===\n")
print(master_tbl, row.names = FALSE)
cat("\n=== 置换检验结果(前20，按perm_p排序，越小说明Top200越不像纯噪声) ===\n")
print(head(perm_summary, 20), row.names = FALSE)
cat("\nperm_p<0.05的候选ncRNA数:", sum(perm_summary$perm_p < 0.05), "/", nrow(perm_summary), "\n")
cat("完成。\n")
