# Co-expression network analysis

# Load packages
library(Seurat)        # single-cell data processing
library(WGCNA)         # co-expression network analysis
library(clusterProfiler)  # functional enrichment analysis
library(org.Hs.eg.db)  # human gene annotation database

# Enable parallel computing for speed-up (optional)
enableWGCNAThreads(nThreads = 30)
# disableWGCNAThreads()  # restore single-thread mode

### -------------------- 1. Data loading and preprocessing -------------------- 
# Read the Seurat object (assumed to contain all cell data)
bcell <- readRDS("/root/union2/tezheng/objzhushiwanbi_geneanno1_50new.rds")

# Extract the B cell subset (filter by celltype2 label)
bcell <- subset(bcell, subset = celltype2 == "B cell")

# Set the default assay to RNA (so that downstream steps use the RNA assay)
DefaultAssay(bcell) <- "RNA"

# Data normalization (WGCNA needs log-normalized or SCTransform data)
bcell <- NormalizeData(bcell, normalization.method = "LogNormalize", scale.factor = 10000)

bcell <- FindVariableFeatures(
  bcell, 
  selection.method = "vst", 
  nfeatures = 3000  # number of highly variable genes to select, e.g. 2000 or 3000
)

# Extract the list of highly variable genes
hvg <- VariableFeatures(bcell)
length(hvg)  # check the number




# 2.1 Extract the normalized expression matrix again (rows are genes, columns are cells)
expr_matrix <- GetAssayData(bcell, assay = "RNA", layer = "data")


### -------------------- 2. Gene filtering and data format conversion -------------------- 
# Filter low-expression genes (keep genes expressed in at least 10 cells)
keep_genes <- Matrix::rowSums(expr_matrix > 0) >= 10
expr_filtered <- expr_matrix[keep_genes, ]

# 2.3 Combine "low-expression gene filtering" with "highly variable genes"
#     Keep only genes that pass the low-expression filter and are also in the HVG list
common_genes <- intersect(rownames(expr_filtered), hvg)
expr_filtered <- expr_filtered[common_genes, ]
dim(expr_filtered)  # check the final number of remaining genes, 2740


# Transpose the matrix: WGCNA requires samples (cells) as rows and genes as columns
datExpr <- as.data.frame(t(as.matrix(expr_filtered)))


### -------------------- 3. Build the co-expression network -------------------- 
# Choose the soft threshold (power value)
powers <- c(1:20)  # test powers from 1 to 20
sft <- pickSoftThreshold(datExpr, 
                         powerVector = powers, 
                         networkType = "signed",  # signed network (distinguishes positive and negative correlations)
                         verbose = 5)

# Automatically choose the recommended power (if R^2 does not reach 0.8, pick the elbow manually)
beta <- sft$powerEstimate   # this time it was 14  10
if (is.na(beta)) {
  beta <- 6  # if automatic selection fails, specify manually (judge from the sft$fitIndices plot)
}

# Build the adjacency matrix (weighted correlation matrix)
adjacency <- adjacency(datExpr, 
                       power = beta, 
                       type = "signed")  # signed network




### -------------------- 4. Identify co-expression modules -------------------- 
# Compute the topological overlap matrix (TOM)
TOM <- TOMsimilarity(adjacency, TOMType = "signed")
dissTOM <- 1 - TOM  # convert to a dissimilarity matrix

# Hierarchical clustering of genes
geneTree <- hclust(as.dist(dissTOM), method = "average")

# Dynamic tree cut to define modules
dynamicMods <- cutreeDynamic(
  dendro = geneTree, 
  distM = dissTOM,
  deepSplit = 2,           # controls the cut depth (0-4, larger values give smaller modules)
  pamRespectsDendro = FALSE,
  minClusterSize = 30      # minimum number of genes per module (adjustable)
)

# Assign color labels to modules
moduleColors <- labels2colors(dynamicMods)

# Merge highly similar modules (correlation > 0.75)
ME_list <- moduleEigengenes(datExpr, colors = moduleColors)
MEs <- ME_list$eigengenes
MEDiss <- 1 - cor(MEs)
METree <- hclust(as.dist(MEDiss), method = "average")

merge_threshold <- 0.25  # corresponds to 1 - 0.75 = 0.25
merged <- mergeCloseModules(datExpr, 
                            moduleColors, 
                            cutHeight = merge_threshold)
finalModuleColors <- merged$colors



# Part 1: Extract based on the same module

# 1. Look up the module color of the non-coding RNA
# All genes (column names) correspond one-to-one with finalModuleColors
allGenes <- colnames(datExpr)
# Assume your non-coding RNA gene name is "lncRNA_X"
idx <- which(allGenes == "TALAM1")
myModuleColor <- finalModuleColors[idx]  # get the module color of this gene

# 2. Get all genes in the same module
coExprGenes <- allGenes[finalModuleColors == myModuleColor]

# 3. Further filter by correlation within the module

# Assume you have obtained the following
# coExprGenes: vector of all genes in the same module as "TALAM1"
# datExpr: expression matrix with samples (cells/samples) as rows and genes as columns

# 3.1. Extract the expression vector of "TALAM1"
targetGene <- "TALAM1"
target_expr <- datExpr[, targetGene]  # size: nSamples x 1

# 3.2. Extract the expression matrix of all genes in the module
module_expr <- datExpr[, coExprGenes] # size: nSamples x nGenesInModule

# 3.3. Compute the Pearson correlation between "TALAM1" and the other genes in the module
#    cor() returns a vector of correlation coefficients when given (vector, matrix)
gene_cor <- cor(target_expr, module_expr, method = "pearson", use = "pairwise.complete.obs")

# If the corresponding p-values are needed, use cor.test() or compute them in batch:
# Here is a demonstration of computing p-values in batch:
gene_pval <- apply(module_expr, 2, function(exprVec) {
  test_res <- cor.test(target_expr, exprVec, method = "pearson")
  test_res$p.value
})

# 3.4. Filter by thresholds, assuming absolute correlation > 0.5 and p-value < 0.01
cor_threshold <- 0.2
pval_threshold <- 0.05

selected_idx <- which(abs(gene_cor) > cor_threshold & gene_pval < pval_threshold)
coExprGenes_filtered <- coExprGenes[selected_idx]

# Print the filtered results
length(coExprGenes_filtered)
head(coExprGenes_filtered)






# Part 2: Filter directly using the adjacency matrix or TOM matrix

# 1. Locate the row/column of this non-coding RNA
allGenes <- colnames(datExpr)
idx <- which(allGenes == "TALAM1")

# 2. From the computed TOM matrix, extract the topological overlap between "TALAM1" and every gene
tomValues <- TOM[idx, ]  # returns a vector with the TOM values between "TALAM1" and all genes

# 3. Two common filtering strategies: set a threshold or take the Top N

## 3A. Filter by threshold
tom_threshold <- 0.1  # example threshold 0.1, adjustable according to the actual data distribution
selectedIdx_thr <- which(tomValues > tom_threshold)
selectedGenes_thr <- allGenes[selectedIdx_thr]

# View the results
length(selectedGenes_thr)
head(selectedGenes_thr)

## 3B. Pick the Top N (Top 50 as an example)
# First sort tomValues in descending order to find the genes with the largest values
tom_order <- order(tomValues, decreasing = TRUE)
topN <- 10  # take the 50 genes with the largest TOM values
selectedIdx_topN <- tom_order[1:topN]
selectedGenes_topN <- allGenes[selectedIdx_topN]

# View the results
length(selectedGenes_topN)
head(selectedGenes_topN)





### -------------------- 5. Association of modules with phenotype -------------------- 
# Goal: associate module eigengenes with phenotypes (e.g. cell subpopulations, disease status) to select biologically meaningful modules

# Assume the phenotype data are the subpopulation each cell belongs to (extracted from Seurat)
pheno_data <- bcell@meta.data$agegroup  # replace with your phenotype column name

# Compute module eigengenes (ME)
MEs <- moduleEigengenes(datExpr, colors = finalModuleColors)$eigengenes

# Compute the correlation coefficients and p-values between ME and the phenotype
moduleTraitCor <- cor(MEs, 
                      as.numeric(factor(pheno_data)),  # convert the phenotype to numeric
                      use = "pairwise.complete.obs")
moduleTraitPvalue <- corPvalueStudent(moduleTraitCor, 
                                      nSamples = nrow(datExpr))

# Visualize the association heatmap
textMatrix <- paste(signif(moduleTraitCor, 2), "\n(",
                    signif(moduleTraitPvalue, 1), ")", sep = "")
par(mar = c(6, 8.5, 3, 3))
labeledHeatmap(Matrix = moduleTraitCor,
               xLabels = "Phenotype",  # replace with the specific phenotype name
               yLabels = names(MEs),
               ySymbols = names(MEs),
               colorLabels = FALSE,
               colors = blueWhiteRed(50),
               textMatrix = textMatrix,
               setStdMargins = FALSE,
               cex.text = 0.5,
               zlim = c(-1,1),
               main = "Module-trait relationships")


### -------------------- 6. Key gene selection and functional annotation -------------------- 
# Extract the target module (e.g. the module most related to the phenotype)
target_module <- names(which.max(abs(moduleTraitCor)))  # select the module with the largest absolute correlation coefficient

# Get genes in the module
module_genes <- colnames(datExpr)[finalModuleColors == gsub("ME", "", target_module)]

# Select hub genes (genes with the highest intramodule connectivity)
geneModuleMembership <- as.data.frame(cor(datExpr, MEs, use = "p"))
MM_col <- paste0("ME", gsub("ME", "", target_module))
hub_genes <- names(sort(geneModuleMembership[, MM_col], decreasing = TRUE))[1:10]

# Functional enrichment analysis (GO as an example)
coding_genes <- intersect(hub_genes, keys(org.Hs.eg.db, keytype = "SYMBOL"))  # select coding genes
entrez_ids <- mapIds(org.Hs.eg.db, 
                     keys = coding_genes,
                     column = "ENTREZID", 
                     keytype = "SYMBOL")

ego <- enrichGO(gene = entrez_ids,
                OrgDb = org.Hs.eg.db,
                ont = "BP",  # biological process
                pAdjustMethod = "BH",
                pvalueCutoff = 0.05)

# Visualize enrichment results
dotplot(ego, showCategory=15, title="GO Biological Process")

# Save the hub gene list
write.csv(hub_genes, "hub_genes.csv", row.names = FALSE)



































































