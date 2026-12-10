
# Check whether the metadata contains nFeature_RNA and nCount_RNA
str(seurat_obj@meta.data)

# Compute log10GenesPerUMI
seurat_obj$log10GenesPerUMI <- log10(seurat_obj$nFeature_RNA / seurat_obj$nCount_RNA)

# Check whether the metadata was added successfully
str(seurat_obj@meta.data)


# biomart annotation
#################################################################################################################
# Part 6. Annotate genes for each object

# Connect to the Ensembl human gene annotation database; run this step separately
ensembl <- useEnsembl(biomart = "genes", dataset = "hsapiens_gene_ensembl")


# Annotate by gene name; copy the following directly between the two ## lines
# Extract all gene names -- added: also give gene_list a sequence number so annotation data can later be merged by sequence number

# The gene annotation code below is too long to paste into the R session; use  source("/root/anno.R")      
#No need to copy anything between the two single-# lines below
# The code has been copied into a file; just run the command in the comment
################################################################################################################
# Extract the names of all genes in RNA
gene_list <- rownames(seurat_obj[["RNA"]])   # Extract all gene names in RNA

# Add sequence numbers
gene_df <- data.frame(gene_name = gene_list, order = 1:length(gene_list))


# Split gene_list into gene IDs and gene names
# Use regular expressions to distinguish gene names (gene_name) from Ensembl gene IDs (ENSG)
# Extract gene names from the Seurat object
gene_list <- rownames(seurat_obj) 

# Add sequence numbers
gene_df <- data.frame(gene_name = gene_list, order = 1:length(gene_list))

# Split gene_list into gene IDs and gene names
# Use regular expressions to distinguish gene names (gene_name) from Ensembl gene IDs (ENSG)
gene_ids <- gene_df[grep("^ENSG", gene_df$gene_name), ]  # Gene IDs
gene_names <- gene_df[grep("^ENSG", gene_df$gene_name, invert = TRUE), ]  # Gene names

# Set query batches
batch_size <- 500  # Query 500 genes per batch to avoid query limits

### Query Ensembl gene IDs
if (nrow(gene_ids) > 0) {
  ensg_results <- data.frame()  # Create an empty data frame to store annotation results for ENSG gene IDs
  
  # Process all gene IDs in batches in a loop
  for (i in seq(1, nrow(gene_ids), by = batch_size)) {
    # Get the gene IDs of the current batch
    batch_ids <- gene_ids$gene_name[i:min(i + batch_size - 1, nrow(gene_ids))]
    
    # Query annotation using gene IDs
    annotated_batch <- getBM(
      attributes = c("ensembl_gene_id", "external_gene_name", "description", "chromosome_name", 
                     "start_position", "end_position", "gene_biotype"),  # Add gene_biotype
      filters = "ensembl_gene_id",    #Filter by ID
      values = batch_ids,
      mart = ensembl
    )
    
    # Store query results in the results data frame -- rbind merges them
    ensg_results <- rbind(ensg_results, annotated_batch)
  }
  
  # Merge annotation results back into gene_ids, keeping the order column
  gene_ids <- merge(gene_ids, ensg_results, by.x = "gene_name", by.y = "ensembl_gene_id", all.x = TRUE)
  
  # Sort by the order column to keep the original order unchanged
  gene_ids <- gene_ids[order(gene_ids$order), ]
}

### Query gene names
if (nrow(gene_names) > 0) {
  gene_name_results <- data.frame()  # Store annotation results for gene names
  
  # Process all gene names in batches in a loop
  for (i in seq(1, nrow(gene_names), by = batch_size)) {
    # Get the gene names of the current batch
    batch_names <- gene_names$gene_name[i:min(i + batch_size - 1, nrow(gene_names))]
    
    # Query annotation using gene names
    annotated_batch <- getBM(
      attributes = c("ensembl_gene_id", "external_gene_name", "description", "chromosome_name", 
                     "start_position", "end_position", "gene_biotype"),  # Add gene_biotype
      filters = "external_gene_name",
      values = batch_names,
      mart = ensembl
    )
    
    # Store query results in the results data frame
    gene_name_results <- rbind(gene_name_results, annotated_batch)
  }
  
  # Merge annotation results back into gene_names, keeping the order column
  gene_names <- merge(gene_names, gene_name_results, by.x = "gene_name", by.y = "external_gene_name", all.x = TRUE)
  
  # Sort by the order column to keep the original order unchanged
  gene_names <- gene_names[order(gene_names$order), ]
}

# Make sure gene_names and gene_ids have the same columns
missing_cols_in_gene_names <- setdiff(names(gene_ids), names(gene_names))
missing_cols_in_gene_ids <- setdiff(names(gene_names), names(gene_ids))

# Add missing columns to gene_names and fill with NA
if (length(missing_cols_in_gene_names) > 0) {
  gene_names[missing_cols_in_gene_names] <- NA
}

# Add missing columns to gene_ids and fill with NA
if (length(missing_cols_in_gene_ids) > 0) {
  gene_ids[missing_cols_in_gene_ids] <- NA
}

# Merge the annotation results of gene_names and gene_ids
all_genes_annotated <- rbind(gene_names, gene_ids)

# Sort by the order column to ensure the original order
all_genes_annotated <- all_genes_annotated[order(all_genes_annotated$order), ]

# Save the gene annotation data in the misc slot of the Seurat object
seurat_obj[["RNA"]]@misc$gene_annotation <- all_genes_annotated

#Up to here is the encapsulated command
##############################################################################################




##############################################################################################
##############################################################################################
# View the first few rows of the gene annotation data -- since the data come from the same experiment, the gene row names are identical, so the annotations are identical; no need to worry
head(seurat_obj[["RNA"]]@misc$gene_annotation)



# Prepare data for import into the web page



