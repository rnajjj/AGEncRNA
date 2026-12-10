# 33号脚本确认：cDC2单元里，纯随机置换零分布的99%分位数已高达0.818(N_PERM=200/3000
# 结果一致，非欠采样)，真实数据里"假目标"基因的最佳相关系数普遍0.78-0.91+，说明batch+age
# 校正后的残差矩阵里，可能存在某个没被去除的全局性潜在因子，让几乎任意两个基因都显得
# "相关"。本脚本直接对cDC2校正后的残差表达矩阵(全部filterByExpr保留基因，不分mRNA/
# lncRNA)做PCA，看前几个主成分解释了多大比例的总方差——若PC1/PC2解释比例异常高
# (如远超"基因数少、样本量少时随机期望的1/n_donors"基线)，直接证实存在主导性全局因子。

# 数据根目录（原始工作区，含 rds 与 results/）由环境变量 AGENCRNA_ROOT 指定，见 configs/paths.example.env
PROJECT_ROOT <- Sys.getenv("AGENCRNA_ROOT")
if (!nzchar(PROJECT_ROOT)) stop("请先设置环境变量 AGENCRNA_ROOT")

suppressPackageStartupMessages({
  library(edgeR)
  library(limma)
})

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

out_txt <- file.path(PROJECT_ROOT, "rerun/09_aging_ncRNA/results/lncRNA_mRNA_correlation_negctrl/global_confound_pca_check.txt")
sink(out_txt, split = TRUE)

cat(sprintf("cDC2: n_donors=%d, 校正后保留基因数=%d\n\n", nrow(dm2), nrow(logcpm_resid)))

pca <- prcomp(t(logcpm_resid), center = TRUE, scale. = FALSE)
var_explained <- (pca$sdev^2) / sum(pca$sdev^2)
cat("=== 前10个主成分解释的方差比例 ===\n")
for (i in 1:10) cat(sprintf("PC%d: %.1f%%  (累计%.1f%%)\n", i, 100*var_explained[i], 100*sum(var_explained[1:i])))

cat(sprintf("\n参照基线：若%d个基因完全独立无结构，理论上每个PC平均解释方差≈%.2f%%(1/基因数)，\n",
            nrow(logcpm_resid), 100/nrow(logcpm_resid)))
cat(sprintf("实际PC1解释方差是该基线的%.0f倍，PC1+PC2合计是该基线的%.0f倍\n",
            var_explained[1]/(1/nrow(logcpm_resid)), sum(var_explained[1:2])/(1/nrow(logcpm_resid))))

cat("\n=== PC1/PC2得分与已知捐献者协变量(age/Sex/exp_names)的关联(粗查是否已知因素驱动) ===\n")
pc_df <- data.frame(PC1 = pca$x[,1], PC2 = pca$x[,2], age = dm2$age, Sex = dm2$Sex, exp_names = dm2$exp_names, n_cells = dm2$n_cells)
cat(sprintf("PC1 ~ age: R²=%.3f\n", summary(lm(PC1 ~ age, pc_df))$r.squared))
cat(sprintf("PC1 ~ Sex: R²=%.3f\n", summary(lm(PC1 ~ Sex, pc_df))$r.squared))
cat(sprintf("PC1 ~ exp_names: R²=%.3f\n", summary(lm(PC1 ~ exp_names, pc_df))$r.squared))
cat(sprintf("PC1 ~ n_cells(该捐献者贡献的细胞数): R²=%.3f\n", summary(lm(PC1 ~ n_cells, pc_df))$r.squared))
cat(sprintf("PC2 ~ age: R²=%.3f\n", summary(lm(PC2 ~ age, pc_df))$r.squared))
cat(sprintf("PC2 ~ Sex: R²=%.3f\n", summary(lm(PC2 ~ Sex, pc_df))$r.squared))
cat(sprintf("PC2 ~ exp_names: R²=%.3f\n", summary(lm(PC2 ~ exp_names, pc_df))$r.squared))
cat(sprintf("PC2 ~ n_cells: R²=%.3f\n", summary(lm(PC2 ~ n_cells, pc_df))$r.squared))

cat("\n完成。\n")
sink()
