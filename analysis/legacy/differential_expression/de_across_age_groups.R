
# Differential expression analysis across age groups for different cell populations

# 1. Load required packages
# Load the packages needed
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

# 2. Load the dataset to be processed
# Read the Seurat object from an RDS file (data source: user's local path)
seurat_obj <- readRDS("/root/union2/tezheng/objzhushiwanbi_geneanno1_50new.rds")

# 3. Extract a subset by cell type (function source: Seurat package)
# Data operated on: the celltype2 column in the meta.data of seurat_obj
seurat_obj <- subset(seurat_obj, subset = celltype2 == "CD4+ T cell")

# 4. Extract the expression matrix (function source: Seurat package)
# Data operated on: raw counts in the "RNA" Assay of seurat_obj
counts_matrix <- GetAssayData(seurat_obj, layer = "counts")

# Get sample age group information (data source: meta.data of seurat_obj)
agegroup <- seurat_obj@meta.data$agegroup
agegroup <- as.factor(agegroup)  # convert to factor (base R function)

# Create the DGEList object (function source: edgeR package)
# Data operated on: counts_matrix and agegroup
dge <- DGEList(counts = counts_matrix, group = agegroup)

# Filter samples by column (function source: edgeR package)
# Data operated on: counts matrix of the dge object (filter low-expression samples)
filtered_columns <- colSums(dge$counts) >= 1000
dge <- dge[, filtered_columns]
agegroup_filtered <- agegroup[filtered_columns]

# Filter genes by row (function source: edgeR package)
# Data operated on: counts matrix of the dge object (filter low-expression genes)
filtered_rows <- rowSums(dge$counts) >= 3
dge <- dge[filtered_rows, ]

# Normalization (function source: edgeR package)
# Data operated on: dge object (compute TMM normalization factors)
dge <- calcNormFactors(dge)

# Build the design matrix (function source: stats package, model.matrix)
# Data operated on: agegroup_filtered (build the linear model design matrix)
design <- model.matrix(~ agegroup_filtered - 1)

# Estimate dispersion (function source: edgeR package)
# Data operated on: dge object and design matrix
dge <- estimateDisp(dge, design)

# Fit the GLM (function source: edgeR package)
# Data operated on: dge object and design matrix (quasi-likelihood model)
fit <- glmQLFit(dge, design, robust = TRUE)

# 9. Define the contrast matrix (keeping the original group prefixes)
# -----------------------------------------------------------
contrasts <- makeContrasts(
  Age2_vs_Age1 = agegroup_filteredagegroup2 - agegroup_filteredagegroup1,
  Age3_vs_Age1 = agegroup_filteredagegroup3 - agegroup_filteredagegroup1,
  Age4_vs_Age1 = agegroup_filteredagegroup4 - agegroup_filteredagegroup1,
  Age5_vs_Age1 = agegroup_filteredagegroup5 - agegroup_filteredagegroup1,
  Age3_vs_Age2 = agegroup_filteredagegroup3 - agegroup_filteredagegroup2,
  Age4_vs_Age2 = agegroup_filteredagegroup4 - agegroup_filteredagegroup2,
  Age5_vs_Age2 = agegroup_filteredagegroup5 - agegroup_filteredagegroup2,
  Age4_vs_Age3 = agegroup_filteredagegroup4 - agegroup_filteredagegroup3,
  Age5_vs_Age3 = agegroup_filteredagegroup5 - agegroup_filteredagegroup3,
  Age5_vs_Age4 = agegroup_filteredagegroup5 - agegroup_filteredagegroup4,
  levels = design
)


# 11. Run differential analysis
# -----------------------------------------------------------
all_results <- list()
for (i in 1:ncol(contrasts)) {
  contrast_name <- colnames(contrasts)[i]
  fit_test <- glmQLFTest(fit, contrast = contrasts[, contrast_name])
  all_results[[contrast_name]] <- topTags(fit_test, n = Inf, adjust.method = "BH")$table
}

# 12. Select significant genes
# -----------------------------------------------------------
sig_genes_list <- lapply(all_results, function(df) {
  df <- df[df$FDR < 0.05 & abs(df$logFC) > 1, ]
  rownames(df)
})

# 13. Prepare the background gene set
# -----------------------------------------------------------
universe_genes <- rownames(dge)
universe_entrez <- mapIds(
  org.Hs.eg.db,
  keys = universe_genes,
  column = "ENTREZID",
  keytype = "SYMBOL",
  multiVals = "first"
) %>% na.omit()

# 14. Iterate over all contrasts for enrichment analysis
# -----------------------------------------------------------
for (contrast_name in names(sig_genes_list)) {
  # Skip empty results
  if (length(sig_genes_list[[contrast_name]]) == 0) next
  
  # Gene ID conversion
  sig_entrez <- mapIds(
    org.Hs.eg.db,
    keys = sig_genes_list[[contrast_name]],
    column = "ENTREZID",
    keytype = "SYMBOL",
    multiVals = "first"
  ) %>% na.omit()
  
  # GO enrichment analysis
  go_enrich <- enrichGO(
    gene = sig_entrez,
    universe = universe_entrez,
    OrgDb = org.Hs.eg.db,
    ont = "BP",
    pAdjustMethod = "BH",
    qvalueCutoff = 0.05
  )
  
  # Visualize GO results
  if (nrow(go_enrich) > 0) {
    print(dotplot(go_enrich, 
                  showCategory = 10, 
                  title = paste("GO Enrichment -", contrast_name)))
  }
  
  # KEGG enrichment analysis
  kegg_enrich <- enrichKEGG(
    gene = sig_entrez,
    universe = universe_entrez,
    organism = "hsa",
    pAdjustMethod = "BH",
    qvalueCutoff = 0.05
  )
  
  # Visualize KEGG results
  if (nrow(kegg_enrich) > 0) {
    print(dotplot(kegg_enrich, 
                  showCategory = 10, 
                  title = paste("KEGG Enrichment -", contrast_name)))
  }
}

# 15. Optional: GSEA analysis (each contrast must be handled separately)
# -----------------------------------------------------------
for (contrast_name in names(all_results)) {
  # Prepare the ranked gene list
  gene_rank <- all_results[[contrast_name]] %>% 
    dplyr::select(logFC) %>%
    deframe() %>%
    sort(decreasing = TRUE)
  
  # Convert to ENTREZID
  rank_entrez <- mapIds(
    org.Hs.eg.db,
    keys = names(gene_rank),
    column = "ENTREZID",
    keytype = "SYMBOL",
    multiVals = "first"
  ) %>% na.omit()
  
  names(gene_rank) <- rank_entrez
  
  # Run GSEA
  gsea_result <- gseKEGG(
    geneList = gene_rank,
    organism = "hsa",
    nPerm = 1000,
    minGSSize = 10,
    maxGSSize = 500,
    pvalueCutoff = 0.05,
    verbose = FALSE
  )
  
  # Visualize the top 3 pathways
  if (nrow(gsea_result) > 0) {
    print(gseaplot2(gsea_result, 
                    geneSetID = 1:3, 
                    title = paste("GSEA -", contrast_name)))
  }
}
































