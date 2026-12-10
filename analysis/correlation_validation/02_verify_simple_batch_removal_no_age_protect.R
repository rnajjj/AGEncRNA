# 验证用户提出的思路：既然只关心mRNA-lncRNA相关性本身、不需要单独解释"这是age效应
# 还是batch效应"，那就不必用design=~age_c去保护age(那是rerun/09_aging_ncRNA/31号脚本
# 为衰老关联分析特意做的保护，本项目目标不同，不需要)。改用最简单的
# removeBatchEffect(batch=exp_names, batch2=Sex)，不传design——直接把batch的组内均值
# 整体去掉(纯分类变量，无共线性问题，估计稳定)，因为batch解释了88-94%的age方差，这个
# 操作会顺带带走几乎全部age效应，不需要单独估计一个不稳定的age系数。
# 验证方法：对cDC2(此前34号脚本发现PC1=52%方差且R²(age)=0.993的那个单元)重新算一遍
# 残差，做同样的PCA诊断，看PC1是否不再被age主导——如果验证通过，说明这个更简单的思路
# 解决了9月1-2日诊断出的"年龄主导性全局混杂"问题。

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
# filterByExpr仍按age_c+Sex+exp_names的design来判断基因是否表达充分留存，这一步只影响
# "留哪些基因"，跟后面的批次去除方式无关，沿用不变
design_filt <- model.matrix(~ age_c + Sex + exp_names, data = dm2)
y <- y[filterByExpr(y, design = design_filt), , keep.lib.sizes = FALSE]
y <- calcNormFactors(y, method = "TMM")
logcpm <- cpm(y, log = TRUE)

# 关键改动：不传design参数(或design只留截距)，不保护age，直接整体去掉batch+Sex的组内均值
logcpm_resid_simple <- removeBatchEffect(logcpm, batch = dm2$exp_names, batch2 = dm2$Sex)

out_txt <- file.path(PROJECT_ROOT, "corre_test/results/verify_simple_batch_removal_pca.txt")
sink(out_txt, split = TRUE)

cat(sprintf("cDC2: n_donors=%d, 校正后保留基因数=%d\n", nrow(dm2), nrow(logcpm_resid_simple)))
cat("(对照：09_aging_ncRNA/34号脚本用design=~age_c保护age的版本，PC1解释51.8%方差，PC1~age R²=0.993)\n\n")

pca <- prcomp(t(logcpm_resid_simple), center = TRUE, scale. = FALSE)
var_explained <- (pca$sdev^2) / sum(pca$sdev^2)
cat("=== 简单版(不保护age)：前10个主成分解释的方差比例 ===\n")
for (i in 1:10) cat(sprintf("PC%d: %.1f%%  (累计%.1f%%)\n", i, 100 * var_explained[i], 100 * sum(var_explained[1:i])))

pc_df <- data.frame(PC1 = pca$x[,1], PC2 = pca$x[,2], PC3 = pca$x[,3],
                     age = dm2$age, Sex = dm2$Sex, exp_names = dm2$exp_names, n_cells = dm2$n_cells)
cat("\n=== PC1/PC2/PC3与已知协变量的关联(R²) ===\n")
for (pc in c("PC1","PC2","PC3")) {
  cat(sprintf("%s ~ age: R²=%.3f | ~Sex: R²=%.3f | ~exp_names: R²=%.3f | ~n_cells: R²=%.3f\n",
              pc,
              summary(lm(as.formula(paste(pc,"~ age")), pc_df))$r.squared,
              summary(lm(as.formula(paste(pc,"~ Sex")), pc_df))$r.squared,
              summary(lm(as.formula(paste(pc,"~ exp_names")), pc_df))$r.squared,
              summary(lm(as.formula(paste(pc,"~ n_cells")), pc_df))$r.squared))
}

cat("\n=== 判读 ===\n")
cat("若PC1不再像34号脚本那样被age(R²=0.993)主导，说明'不保护age、直接整体去batch'这个\n")
cat("思路确实带走了几乎全部age相关的全局混杂结构，为后续mRNA-lncRNA相关性分析提供了\n")
cat("更干净、更稳定的残差矩阵。\n")
cat("完成。\n")
sink()
