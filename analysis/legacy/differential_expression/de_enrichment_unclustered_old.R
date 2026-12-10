
# Found that I had forgotten to add agegroup earlier
# Convert the age column to numeric (values that cannot be converted become NA)
# Make a backup
seurat_obj@meta.data$age_copy <- seurat_obj@meta.data$age

seurat_obj@meta.data$age_copy <- as.numeric(as.character(seurat_obj@meta.data$age_copy))

# Create agegroup according to the rules
seurat_obj@meta.data$agegroup <- cut(
  seurat_obj@meta.data$age_copy,
  breaks = c(-Inf, 25, 45, 60, 75, Inf),  # age range intervals
  labels = c("1", "2", "3", "4", "5"),    # corresponding agegroup values
  right = TRUE                            # intervals are right-closed
)


# Load required packages
library(Seurat)
library(ggplot2)
library(Matrix)
library(dplyr)
library(ggplot2)

#Tool for automatic cell type annotation
library(SingleR)
library(celldex)

#Annotate gene types, labeling non-coding RNAs
library(biomaRt)
#Remove doublets
library(DoubletFinder)

# Progress bar
library(progressr)
# Data integration
library(harmony)

library(svglite)



# Load required R packages
library(limma)
library(edgeR)
library(clusterProfiler)
# T Wu, E Hu, S Xu, M Chen, P Guo, Z Dai, T Feng, L Zhou, W Tang, L Zhan, X Fu, S Liu, X Bo, and G Yu. clusterProfiler 4.0: A universal enrichment tool for interpreting omics data. The Innovation. 2021, 2(3):100141


library(org.Hs.eg.db)
library(multcomp)       # multiple comparison support
#library(AnnotationDbi)  # gene annotation support

seurat_obj <- readRDS("/root/union2/tezheng/objzhushiwanbi_geneanno1_50new.rds")
#########################################################################################################################################################

# Data extraction
# Make sure to extract the raw count matrix
counts_matrix <- GetAssayData(seurat_obj, layer = "counts")

# Get sample information
agegroup <- seurat_obj@meta.data$agegroup

# Make sure agegroup is a factor
agegroup <- as.factor(agegroup)

# When first creating the DGEList object
dge <- DGEList(counts = counts_matrix, group = agegroup)

# Filter samples by column
filtered_columns <- colSums(dge$counts) >= 1000
dge <- dge[, filtered_columns]
agegroup_filtered <- agegroup[filtered_columns]

# Filter genes by row
filtered_rows <- rowSums(dge$counts) >= 3
dge <- dge[filtered_rows, ]
# agegroup does not need updating because it only depends on sample filtering

# Normalization
dge <- calcNormFactors(dge)

# Build the design matrix
design <- model.matrix(~ agegroup_filtered - 1)  # remove the intercept term

# Estimate dispersion
dge <- estimateDisp(dge, design)

# Fit the GLM
fit <- glmQLFit(dge, design, robust = TRUE)

# Define contrasts
contrasts <- makeContrasts(
  Contr1 = agegroup2 - agegroup1,
  Contr2 = agegroup3 - agegroup1,
  Contr3 = agegroup4 - agegroup1,
  Contr4 = agegroup5 - agegroup1,
  levels = design
)

# Run differential expression analysis
fit2 <- glmQLFTest(fit, contrast = contrasts)

# Get differentially expressed genes
topTags(fit2, n = Inf, adjust = "BH")

# Perform multiple comparisons
# Use limma topTable for multiple comparisons
fit_limmavoom <- voom(dge, design, plot = FALSE)
fit_limmavoom <- lmFit(fit_limmavoom, design)
fit_limmavoom <- eBayes(fit_limmavoom)

# Define contrasts
contrasts_lima <- makeContrasts(
  Contr1 = agegroup2 - agegroup1,
  Contr2 = agegroup3 - agegroup1,
  Contr3 = agegroup4 - agegroup1,
  Contr4 = agegroup5 - agegroup1,
  levels = design
)

fit2_lima <- contrasts.fit(fit_limmavoom, contrasts_lima)
fit2_lima <- eBayes(fit2_lima)

# Get results
topTable(fit2_lima, coef = 1:4, adjust = "BH", number = Inf)

# Gene enrichment analysis
# Extract significantly differentially expressed genes
sig_genes <- rownames(topTags(fit2, n = Inf, adjust = "BH")$table[topTags(fit2, n = Inf, adjust = "BH")$table$FDR < 0.05,])

# Gene annotation
gene_ids <- select(org.Hs.eg.db, keys = sig_genes, columns = "ENTREZID", keytype = "SYMBOL")
gene_ids <- unique(gene_ids$ENTREZID)  # remove duplicates

# Specify the background gene set
universe <- unique(select(org.Hs.eg.db, keys = rownames(dge), columns = "ENTREZID", keytype = "SYMBOL")$ENTREZID)

# Run GO enrichment analysis
go_enrichment <- enrichGO(gene = gene_ids, 
                          universe = universe, 
                          ont = "BP", 
                          pvalueCutoff = 0.05, 
                          qvalueCutoff = 0.05, 
                          organism = "Homo sapiens")

# View results
head(go_enrichment)


















