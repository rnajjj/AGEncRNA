# Script 33 confirmed: in the cDC2 unit, the 99th percentile of the purely random permutation null distribution is already as high as 0.818 (N_PERM=200/3000
# give consistent results, not undersampling), and in the real data the best correlation coefficient of "fake target" genes is generally 0.78-0.91+, indicating that in the batch+age
# corrected residual matrix there may be some global latent factor that was not removed, making almost any two genes appear
# "correlated". This script runs PCA directly on the corrected residual expression matrix of cDC2 (all genes retained by filterByExpr, without separating mRNA/
# lncRNA), and looks at what fraction of total variance the first few PCs explain - if PC1/PC2 explain an abnormally high fraction
# (e.g. far above the baseline of "random expectation 1/n_donors with few genes and few samples"), a dominant global factor is directly confirmed.

# Data root (original workspace with the rds files and results/) is set by the AGENCRNA_ROOT environment variable; see configs/paths.example.env
PROJECT_ROOT <- Sys.getenv("AGENCRNA_ROOT")
if (!nzchar(PROJECT_ROOT)) stop("Please set the AGENCRNA_ROOT environment variable first")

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

cat(sprintf("cDC2: n_donors=%d, genes retained after correction=%d\n\n", nrow(dm2), nrow(logcpm_resid)))

pca <- prcomp(t(logcpm_resid), center = TRUE, scale. = FALSE)
var_explained <- (pca$sdev^2) / sum(pca$sdev^2)
cat("=== Variance proportion explained by the first 10 PCs ===\n")
for (i in 1:10) cat(sprintf("PC%d: %.1f%%  (cumulative %.1f%%)\n", i, 100*var_explained[i], 100*sum(var_explained[1:i])))

cat(sprintf("\nReference baseline: if %d genes were completely independent with no structure, each PC would theoretically explain on average variance≈%.2f%%(1/number of genes),\n",
            nrow(logcpm_resid), 100/nrow(logcpm_resid)))
cat(sprintf("In practice PC1 explains %.0f times this baseline variance, and PC1+PC2 together %.0f times this baseline\n",
            var_explained[1]/(1/nrow(logcpm_resid)), sum(var_explained[1:2])/(1/nrow(logcpm_resid))))

cat("\n=== PC1/PC2 scores vs known donor covariates (age/Sex/exp_names) (rough check whether known factors drive them) ===\n")
pc_df <- data.frame(PC1 = pca$x[,1], PC2 = pca$x[,2], age = dm2$age, Sex = dm2$Sex, exp_names = dm2$exp_names, n_cells = dm2$n_cells)
cat(sprintf("PC1 ~ age: R²=%.3f\n", summary(lm(PC1 ~ age, pc_df))$r.squared))
cat(sprintf("PC1 ~ Sex: R²=%.3f\n", summary(lm(PC1 ~ Sex, pc_df))$r.squared))
cat(sprintf("PC1 ~ exp_names: R²=%.3f\n", summary(lm(PC1 ~ exp_names, pc_df))$r.squared))
cat(sprintf("PC1 ~ n_cells(number of cells contributed by the donor): R²=%.3f\n", summary(lm(PC1 ~ n_cells, pc_df))$r.squared))
cat(sprintf("PC2 ~ age: R²=%.3f\n", summary(lm(PC2 ~ age, pc_df))$r.squared))
cat(sprintf("PC2 ~ Sex: R²=%.3f\n", summary(lm(PC2 ~ Sex, pc_df))$r.squared))
cat(sprintf("PC2 ~ exp_names: R²=%.3f\n", summary(lm(PC2 ~ exp_names, pc_df))$r.squared))
cat(sprintf("PC2 ~ n_cells: R²=%.3f\n", summary(lm(PC2 ~ n_cells, pc_df))$r.squared))

cat("\nDone.\n")
sink()
