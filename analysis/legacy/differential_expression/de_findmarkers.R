
# Analyze signature expression across age groups with findmarkers and findallmarkers

# Load the required packages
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

#library(svglite)

#library(clusterProfiler)
# T Wu, E Hu, S Xu, M Chen, P Guo, Z Dai, T Feng, L Zhou, W Tang, L Zhan, X Fu, S Liu, X Bo, and G Yu. clusterProfiler 4.0: A universal enrichment tool for interpreting omics data. The Innovation. 2021, 2(3):100141


#library(org.Hs.eg.db)
#library(multcomp)       # multiple comparison support
#library(AnnotationDbi)  # gene annotation support
####################################################################################################################################
####################################################################################################################################
####################################################################################################################################
# findallmarkers global operation
# 1. Read the Seurat object from an RDS file (data source: user's local path)
seurat_obj <- readRDS("/root/union2/tezheng/objzhushiwanbi_geneanno1_50new.rds")

# 2. Extract a subset by cell type (function source: Seurat package)
# Data operated on: the celltype2 column in the meta.data of seurat_obj
seurat_obj <- subset(seurat_obj, subset = celltype2 == "Dendritic cell")

# 3. Use FindAllMarkers to find differentially expressed genes by agegroup
# Make sure the grouping information is stored correctly in the meta.data of the Seurat object (e.g. the "agegroup" column)
Idents(seurat_obj) <- "agegroup"  # set the grouping identifier to "agegroup"

# Analyze with FindAllMarkers
markers <- FindAllMarkers(
  object = seurat_obj,
  only.pos = FALSE,          # whether to return only upregulated genes; FALSE returns both up- and downregulated genes
  logfc.threshold = 0.25,    # Log Fold Change threshold, default is 0.25
  min.pct = 0.1,             # minimum expression proportion threshold, to prevent low-expression genes from affecting the results
  test.use = "wilcox"        # differential analysis method to use, default is the Wilcoxon rank-sum test
)

# 4. Check the results
head(markers)  # view the first few rows of the results

# Write the cluster_markers results to a CSV file
write.csv(markers, file = "/root/union2/cellmarker/DC/allage_markers_DC.csv", row.names = FALSE)


####################################################################################################################################
####################################################################################################################################
####################################################################################################################################
# findmarkers pairwise comparison
# 1. Read the Seurat object from an RDS file (data source: user's local path)
seurat_obj <- readRDS("/root/union2/tezheng/objzhushiwanbi_geneanno1_50new.rds")

# 2. Extract a subset by cell type (function source: Seurat package)
# Data operated on: the celltype2 column in the meta.data of seurat_obj
seurat_obj <- subset(seurat_obj, subset = celltype2 == "Dendritic cell")

# 3. Use FindAllMarkers to find differentially expressed genes by agegroup
# Make sure the grouping information is stored correctly in the meta.data of the Seurat object (e.g. the "agegroup" column)
Idents(seurat_obj) <- "agegroup"  # set the grouping identifier to "agegroup"

# 5. Loop over pairwise comparisons, using FindMarkers to compare agegroup
for (i in 1:4) {
  for (j in (i + 1):5) {
    group1 <- i
    group2 <- j

    # Debug info: print the two groups currently being compared
    message("Comparing: group1 = ", group1, " vs group2 = ", group2)
    
    # Pairwise comparison
    markers <- FindMarkers(
      object = seurat_obj,
      ident.1 = group1,
      ident.2 = group2,
      logfc.threshold = 0.25,
      min.pct = 0.1,
      test.use = "wilcox"
    )
    
    # Generate the file name and save the results
    file_name <- paste0(
      "/root/union2/cellmarker/DC/age", 
      group1, "_", group2, "_markers_DC.csv"
    )
    write.csv(markers, file = file_name, row.names = TRUE)
  }
}



# Use code to quickly check whether genes are non-coding RNAs
###########################################################################################################################################################
# Convert the mixed list of gene names and gene IDs into a single gene ID list, then query in batch with ensembl to improve efficiency

# Set up the environment
install.packages("BiocManager")
BiocManager::install("biomaRt")

# Load biomaRt
library(biomaRt)

# Connect to the Ensembl database
ensembl <- useMart("ensembl", dataset = "hsapiens_gene_ensembl")

# Please read the following, extract the gene names and gene IDs, wrap each gene name or gene ID in English double quotes, and join them with English commas


# Input list of gene names or ENSG IDs
input_list <- c(
  "HBA2","HBA1","ENSG00000279483","ENSG00000272211","HBB","RPS10","LINC00910","HLA-B.1","TALAM1","JUND"
  )  # replace with your input list

# Separate ENSG IDs and gene names
ensg_ids <- input_list[grepl("^ENSG", input_list)]  # extract the entries that are already ENSG IDs
gene_names <- input_list[!grepl("^ENSG", input_list)]  # extract gene names

# Debug info
cat("Input list:\n")
print(input_list)
cat("\nItems identified as gene IDs:\n")
print(ensg_ids)
cat("\nItems identified as gene names:\n")
print(gene_names)

# Query the gene type of ENSG IDs
ensg_query_results <- if (length(ensg_ids) > 0) {
  getBM(
    attributes = c("ensembl_gene_id", "gene_biotype"),
    filters = "ensembl_gene_id",
    values = ensg_ids,
    mart = ensembl
  )
} else {
  data.frame(ensembl_gene_id = character(), gene_biotype = character())
}

# Debug info
cat("\nGene ID query results:\n")
print(ensg_query_results)

# Query the gene type of gene names
gene_query_results <- if (length(gene_names) > 0) {
  getBM(
    attributes = c("external_gene_name", "gene_biotype"),
    filters = "external_gene_name",
    values = gene_names,
    mart = ensembl
  )
} else {
  data.frame(external_gene_name = character(), gene_biotype = character())
}

# Debug info
cat("\nGene name query results:\n")
print(gene_query_results)

# Convert the query results into dictionary form
ensg_to_type <- setNames(ensg_query_results$gene_biotype, ensg_query_results$ensembl_gene_id)
gene_to_type <- setNames(gene_query_results$gene_biotype, gene_query_results$external_gene_name)

# Merge the input with the query results
output_list <- sapply(input_list, function(x) {
  if (grepl("^ENSG", x)) {
    # If it is an ENSG ID, query the gene type
    gene_type <- ifelse(x %in% names(ensg_to_type), ensg_to_type[[x]], NA)
    cat(sprintf("Gene ID: %s -> Gene Type: %s\n", x, gene_type))
    return(sprintf("%s\t%s", x, gene_type))
  } else {
    # If it is a gene name, query the gene type
    gene_type <- ifelse(x %in% names(gene_to_type), gene_to_type[[x]], NA)
    cat(sprintf("Gene name: %s -> Gene Type: %s\n", x, gene_type))
    return(sprintf("%s\t%s", x, gene_type))
  }
})

# Output results
cat("\nFinal output:\n")
cat(output_list, sep = "\n")





# Query the allage file
awk -F, '
BEGIN {OFS=","}
NR==1 {print; next}
{
    gsub(/\"/,"",$1); p_val = $1 + 0
    gsub(/\"/,"",$2); logfc = $2 + 0
    gsub(/\"/,"",$3); pct1 = $3 + 0
    gsub(/\"/,"",$4); pct2 = $4 + 0
    gsub(/\"/,"",$5); p_adj = $5 + 0
    gsub(/\"/,"",$6); clu = $6 + 0

    # Combine conditions with logical OR
    if (clu == 5 && p_val < 0.05 && p_adj < 0.05 && 
        ( (logfc > 2 && (pct1 - pct2) > 0.1) || 
          (logfc < -2 && (pct2 - pct1) > 0.1) )) {
        print $0
    }
}
' allage_markers_DC.csv | sort -t, -k2,2nr

# Query the file comparing two age groups
awk -F, '
BEGIN {OFS=","}
NR==1 {print; next}
{
    gsub(/\"/,"",$2); p_val = $2 + 0
    gsub(/\"/,"",$3); logfc = $3 + 0
    gsub(/\"/,"",$4); pct1 = $4 + 0
    gsub(/\"/,"",$5); pct2 = $5 + 0
    gsub(/\"/,"",$6); p_adj = $6 + 0

    # Combine conditions with logical OR
    if (p_val < 0.05 && p_adj < 0.05 && 
        ( (logfc > 2 && (pct1 - pct2) > 0.1) || 
          (logfc < -2 && (pct2 - pct1) > 0.1) )) {
        print $0
    }
}
' age4_5_markers_B.csv | sort -t, -k3,3nr

# # Please read the following, extract the gene names and gene IDs, wrap each gene name or gene ID in English double quotes, and join them with English commas

awk -F, 'index($1, "ENSG00000289380")' age3_4_markers_B.csv















