# 第3步：把02号脚本验证过的预处理方式(不保护age，直接整体去batch+Sex)推广到全部
# 合格分析单元，产出"干净残差矩阵"作为后续单基因相关性(04号脚本)和多基因群体分析
# (通路打分/WGCNA/Elastic Net，05号及以后脚本)共用的基础，避免两条线各自重复预处理、
# 口径不一致。
#
# 处理流程(每个单元一致)：
# 1. 捐献者过滤：gender已知 + n_cells>=20(沿用rerun/09_aging_ncRNA/31号脚本口径)
# 2. filterByExpr用design=~Sex+exp_names判断基因表达量是否足够留存(不再含age项，
#    因为后续不单独建模age)
# 3. TMM归一化 + logCPM
# 4. removeBatchEffect(batch=exp_names, batch2=Sex)，**不传design**——02号脚本已验证
#    这个简单版本能把年龄主导的全局混杂(PC1=51.8%方差降到15.0%)一并清除，不需要
#    单独保护/估计age
# 5. mRNA/lncRNA基因清单：复用rerun/09_aging_ncRNA/31号脚本v2已修复的"双重注释symbol
#    剔除"逻辑(同一gene symbol同时属于protein_coding和lncRNA biotype时，从lncRNA
#    目标集里剔除，避免自相关污染)
# 6. **新增**：lncRNA按检出率过滤——要求在>50%合格捐献者中raw count>0才保留，
#    避免零膨胀导致Spearman相关系数被大量并列值(ties)扭曲(此前从未做过这步)。
#    mRNA不做此过滤(protein_coding基因整体检出率高，filterByExpr的CPM阈值已经
#    起到基本过滤作用)。
#
# 产出（每个单元一份）：
#   results/clean_residuals/<unit>_residuals.rds  (基因x捐献者残差矩阵，mRNA+lncRNA都在内)
#   results/clean_residuals/<unit>_gene_lists.rds (mrna_genes, lncrna_genes两个向量)
# 汇总表：results/clean_residuals_summary.csv

# 数据根目录（原始工作区，含 rds 与 results/）由环境变量 AGENCRNA_ROOT 指定，见 configs/paths.example.env
PROJECT_ROOT <- Sys.getenv("AGENCRNA_ROOT")
if (!nzchar(PROJECT_ROOT)) stop("请先设置环境变量 AGENCRNA_ROOT")

suppressPackageStartupMessages({
  library(edgeR)
  library(limma)
})

MIN_CELLS_PER_DONOR <- 20
MIN_DONORS_PER_UNIT <- 15
LNCRNA_DETECTION_RATE_MIN <- 0.5

annot_dir <- file.path(PROJECT_ROOT, "rerun/09_aging_ncRNA/results/ncRNA_annotation")
annot <- read.csv(file.path(annot_dir, "gene_biotype_annotation_full.csv"))

LNCRNA_BIOTYPES <- c("lincRNA", "antisense", "processed_transcript", "sense_intronic",
                      "sense_overlapping", "3prime_overlapping_ncRNA",
                      "bidirectional_promoter_lncRNA", "macro_lncRNA", "non_coding")
lncrna_genes_raw <- unique(annot$query_gene[annot$gene_biotype %in% LNCRNA_BIOTYPES])
protein_coding_genes_raw <- unique(annot$query_gene[annot$gene_biotype == "protein_coding"])

# 双重注释symbol剔除(沿用31号脚本v2已验证的修复逻辑)
ambiguous_symbols <- intersect(protein_coding_genes_raw, lncrna_genes_raw)
lncrna_genes_clean <- setdiff(lncrna_genes_raw, ambiguous_symbols)
cat(sprintf("lncRNA目标集：全基因组注释%d个，剔除%d个双重注释symbol，剩%d个\n\n",
            length(lncrna_genes_raw), length(ambiguous_symbols), length(lncrna_genes_clean)))

sexchr <- read.csv(file.path(annot_dir, "sex_chromosome_genes.csv"))
chrY_genes <- unique(sexchr$gene_name[sexchr$seqnames == "Y"])
SEX_MARKER_EXCLUDE <- unique(c("XIST", chrY_genes))
protein_coding_genes_clean <- setdiff(protein_coding_genes_raw, SEX_MARKER_EXCLUDE)
cat(sprintf("mRNA背景池：protein_coding %d个，剔除性别标志基因%d个，剩%d个\n\n",
            length(protein_coding_genes_raw), length(protein_coding_genes_raw) - length(protein_coding_genes_clean),
            length(protein_coding_genes_clean)))

raw <- readRDS(file.path(PROJECT_ROOT, "rerun/09_aging_ncRNA/results/pseudobulk/pseudobulk_all.rds"))
pseudobulk_list <- raw$pseudobulk
donor_meta_list <- raw$donor_meta

EXCLUDE_UNITS <- c("Low_confidence_pending_review",
                    "Low_confidence_NK_leaning_pending_review",
                    "Mixed_CD4CD8_cytotoxic_pending_review")
units <- setdiff(names(pseudobulk_list), EXCLUDE_UNITS)

out_dir <- file.path(PROJECT_ROOT, "corre_test/results/clean_residuals")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

summary_rows <- list()

for (u in units) {
  dm <- donor_meta_list[[u]]
  keep <- dm$gender %in% c("F", "M") & dm$n_cells >= MIN_CELLS_PER_DONOR
  dm2 <- dm[keep, ]
  if (nrow(dm2) < MIN_DONORS_PER_UNIT) {
    cat(sprintf("[跳过] %s: 合格捐献者仅%d个(<%d阈值)\n", u, nrow(dm2), MIN_DONORS_PER_UNIT))
    next
  }
  dm2$Sex <- factor(dm2$gender, levels = c("F", "M"))
  dm2$exp_names <- factor(dm2$exp_names)

  pb2_raw <- pseudobulk_list[[u]][, dm2$personid, drop = FALSE]

  y <- DGEList(counts = pb2_raw, samples = dm2)
  design_filt <- model.matrix(~ Sex + exp_names, data = dm2)
  keep_genes <- filterByExpr(y, design = design_filt)
  y <- y[keep_genes, , keep.lib.sizes = FALSE]
  y <- calcNormFactors(y, method = "TMM")
  logcpm <- cpm(y, log = TRUE)

  # 关键步骤：不传design，直接整体去batch+Sex(02号脚本已验证)
  logcpm_resid <- removeBatchEffect(logcpm, batch = dm2$exp_names, batch2 = dm2$Sex)

  mrna_genes <- intersect(rownames(logcpm_resid), protein_coding_genes_clean)
  lncrna_genes_pre_detect <- intersect(rownames(logcpm_resid), lncrna_genes_clean)

  # lncRNA检出率过滤：用原始raw counts(过滤后基因子集对应的行)算检出率
  raw_counts_kept <- pb2_raw[rownames(logcpm_resid), , drop = FALSE]
  detect_rate <- rowMeans(raw_counts_kept[lncrna_genes_pre_detect, , drop = FALSE] > 0)
  lncrna_genes_final <- lncrna_genes_pre_detect[detect_rate >= LNCRNA_DETECTION_RATE_MIN]

  if (length(mrna_genes) < 50 || length(lncrna_genes_final) < 5) {
    cat(sprintf("[跳过] %s: mRNA=%d, lncRNA(检出率过滤后)=%d，太小无法分析\n",
                u, length(mrna_genes), length(lncrna_genes_final)))
    next
  }

  unit_tag <- gsub("[^A-Za-z0-9]+", "_", u)
  saveRDS(logcpm_resid, file.path(out_dir, paste0(unit_tag, "_residuals.rds")))
  saveRDS(list(mrna_genes = mrna_genes, lncrna_genes = lncrna_genes_final,
               lncrna_genes_pre_detect_filter = lncrna_genes_pre_detect,
               donor_meta = dm2),
          file.path(out_dir, paste0(unit_tag, "_gene_lists.rds")))

  cat(sprintf("[完成] %s: n_donors=%d, mRNA=%d, lncRNA过滤前=%d, 检出率>=%.0f%%过滤后=%d(保留%.1f%%)\n",
              u, nrow(dm2), length(mrna_genes), length(lncrna_genes_pre_detect),
              100 * LNCRNA_DETECTION_RATE_MIN, length(lncrna_genes_final),
              100 * length(lncrna_genes_final) / length(lncrna_genes_pre_detect)))

  summary_rows[[u]] <- data.frame(
    analysis_unit = u, n_donors = nrow(dm2), n_mRNA = length(mrna_genes),
    n_lncRNA_pre_detect_filter = length(lncrna_genes_pre_detect),
    n_lncRNA_final = length(lncrna_genes_final),
    pct_lncRNA_retained = round(100 * length(lncrna_genes_final) / length(lncrna_genes_pre_detect), 1)
  )
}

summary_tbl <- do.call(rbind, summary_rows)
write.csv(summary_tbl, file.path(PROJECT_ROOT, "corre_test/results/clean_residuals_summary.csv"), row.names = FALSE)

cat("\n=== 汇总 ===\n")
print(summary_tbl, row.names = FALSE)
cat("\n已保存到:", out_dir, "\n完成。\n")
