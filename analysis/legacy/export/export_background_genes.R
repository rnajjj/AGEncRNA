# Load required R packages
library(Seurat)
library(biomaRt)

# 1. Read data
seurat_obj <- readRDS("/root/union2/tezheng/objzhushiwanbi_geneanno1_50new.rds")

# 2. Filter B cell data
seurat_obj <- subset(seurat_obj, subset = celltype2 == "B cell")

# 3. Extract all detected gene names
gene_names <- rownames(seurat_obj)

# 4. Convert gene names to ENSG IDs with biomaRt (keep existing ENSG IDs)
# Initialize the bioinformatics database
mart <- useMart("ensembl", dataset = "hsapiens_gene_ensembl")

# Get the ENSG ID for each gene name
conversion <- getBM(
  attributes = c("ensembl_gene_id", "hgnc_symbol"),  # get ENSG ID and gene name
  filters = "hgnc_symbol",                          # gene name is the query filter
  values = gene_names,                              # input gene names
  mart = mart
)

# Create a mapping table from gene name to ENSG ID
gene_map <- setNames(conversion$ensembl_gene_id, conversion$hgnc_symbol)

# Iterate over gene_names, convert gene names to ENSG IDs, and keep existing ENSG IDs
converted_genes <- sapply(gene_names, function(gene) {
  if (startsWith(gene, "ENSG")) {
    return(gene)  # If it is already an ENSG ID, keep it as is
  } else if (gene %in% names(gene_map)) {
    return(gene_map[gene])  # If it is a gene name, convert it to an ENSG ID
  } else {
    return(NA)  # If no matching ENSG ID is found, mark as NA
  }
})

# Remove NA values
converted_genes <- na.omit(converted_genes)

# 5. Export the data, one ENSG ID per line
writeLines(converted_genes, con = "/root/union2/cellmarker/B/B_cell_ENSG_ids.txt")













































