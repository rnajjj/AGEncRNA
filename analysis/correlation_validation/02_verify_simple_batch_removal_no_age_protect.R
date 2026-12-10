# Verify the idea proposed by the user: since we only care about the mRNA-lncRNA correlation itself and do not need to separately explain "whether this is an age effect
# or a batch effect", there is no need to protect age with design=~age_c (that was a protection deliberately made in script 31 of rerun/09_aging_ncRNA
# for the aging-association analysis; this project has a different goal and does not need it). Instead use the simplest
# removeBatchEffect(batch=exp_names, batch2=Sex) without passing design -- directly remove the within-group means of batch
# as a whole (a purely categorical variable, no collinearity problem, stable estimates). Because batch explains 88-94% of the age variance, this
# operation also takes away almost all of the age effect, so there is no need to separately estimate an unstable age coefficient.
# Verification method: for cDC2 (the unit in which script 34 earlier found PC1=52% of variance and R²(age)=0.993), recompute the
# residuals and run the same PCA diagnostic to see whether PC1 is no longer dominated by age -- if the check passes, it means this simpler approach
# resolves the "age-dominant global confounding" problem diagnosed on September 1-2.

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
# filterByExpr still uses the age_c+Sex+exp_names design to decide whether genes are expressed enough to retain; this step only affects
# "which genes to keep" and is unrelated to the batch removal method used later; kept unchanged
design_filt <- model.matrix(~ age_c + Sex + exp_names, data = dm2)
y <- y[filterByExpr(y, design = design_filt), , keep.lib.sizes = FALSE]
y <- calcNormFactors(y, method = "TMM")
logcpm <- cpm(y, log = TRUE)

# Key change: do not pass the design argument (or keep only the intercept in design), do not protect age, directly remove the within-group means of batch+Sex as a whole
logcpm_resid_simple <- removeBatchEffect(logcpm, batch = dm2$exp_names, batch2 = dm2$Sex)

out_txt <- file.path(PROJECT_ROOT, "corre_test/results/verify_simple_batch_removal_pca.txt")
sink(out_txt, split = TRUE)

cat(sprintf("cDC2: n_donors=%d, genes retained after correction=%d\n", nrow(dm2), nrow(logcpm_resid_simple)))
cat("(Reference: the version in script 34 of 09_aging_ncRNA that protected age with design=~age_c had PC1 explaining 51.8% of variance, PC1~age R²=0.993)\n\n")

pca <- prcomp(t(logcpm_resid_simple), center = TRUE, scale. = FALSE)
var_explained <- (pca$sdev^2) / sum(pca$sdev^2)
cat("=== Simple version (age not protected): variance proportion explained by the first 10 principal components ===\n")
for (i in 1:10) cat(sprintf("PC%d: %.1f%%  (cumulative %.1f%%)\n", i, 100 * var_explained[i], 100 * sum(var_explained[1:i])))

pc_df <- data.frame(PC1 = pca$x[,1], PC2 = pca$x[,2], PC3 = pca$x[,3],
                     age = dm2$age, Sex = dm2$Sex, exp_names = dm2$exp_names, n_cells = dm2$n_cells)
cat("\n=== Association of PC1/PC2/PC3 with known covariates (R²) ===\n")
for (pc in c("PC1","PC2","PC3")) {
  cat(sprintf("%s ~ age: R²=%.3f | ~Sex: R²=%.3f | ~exp_names: R²=%.3f | ~n_cells: R²=%.3f\n",
              pc,
              summary(lm(as.formula(paste(pc,"~ age")), pc_df))$r.squared,
              summary(lm(as.formula(paste(pc,"~ Sex")), pc_df))$r.squared,
              summary(lm(as.formula(paste(pc,"~ exp_names")), pc_df))$r.squared,
              summary(lm(as.formula(paste(pc,"~ n_cells")), pc_df))$r.squared))
}

cat("\n=== Interpretation ===\n")
cat("If PC1 is no longer dominated by age (R²=0.993) as in script 34, this indicates that the approach of 'not protecting age, directly removing batch as a whole'\n")
cat("has indeed removed almost all of the age-related global confounding structure, providing a\n")
cat("cleaner, more stable residual matrix for the subsequent mRNA-lncRNA correlation analysis.\n")
cat("Done.\n")
sink()
