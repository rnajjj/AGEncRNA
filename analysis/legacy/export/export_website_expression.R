# Export expression data needed by the website: marker genes
# Load packages
library(Seurat)
library(dplyr)

# Extract expression data for specific genes
# Extract the normalized expression matrix (using the data layer)
exp_matrix <- GetAssayData(seurat_obj, assay = "RNA", layer = "data")  # default is the RNA assay


# Define the target gene list (deduplicated)
target_genes <- c("CD4","CD3D","CD3E","CD3G","CD8A","CD8B",
                  "CD14","CD16","CD11b","HLA-DR","CD11c","CD123",
                  "CD15","CD3","CD33","CD66b","CD19","MS4A1",
                  "CD79A","CD27","CD38","IgD","NCAM1","GNLY",
                  "GZMB","SAMD3","DOCK2","KLRB1","CD56","NKG7",
                  "CD80","CD86","CD83","CLEC4C","IL3RA","NRP1")

# Check whether the genes exist and deduplicate
valid_genes <- intersect(target_genes, rownames(exp_matrix))
if (length(valid_genes) < length(target_genes)) {
  warning("The following genes are not present in the object: ", setdiff(target_genes, valid_genes))
}

# Get cell type annotations (assuming the metadata column is named 'celltype')
celltypes <- seurat_obj@meta.data$celltype2  # replace with the actual column name

# Compute average expression by cell type
avg_exp <- AverageExpression(seurat_obj, 
                             assays = "RNA", 
                             features = valid_genes,
                             group.by = "celltype2",  # replace with the actual column name
                             layer = "data")$RNA

# Convert to wide format (rows are cell types, columns are genes)
avg_exp_wide <- as.data.frame(t(avg_exp))  


output_path <- "/root/union2/output_database/avg_expression_results_new.tsv"  # replace with the actual path
write.table(avg_exp_wide, file = output_path, 
            sep = "\t", 
            col.names = c("Cell_Type", valid_genes),  
            row.names = TRUE,  # keep cell types as row names
            quote = FALSE)




# Continue by extracting expression rates
# Confirm the cell type column name (e.g. the actual column name is "CellType")
celltype_col <- "celltype2"  # replace with your metadata column name

# Get the cell type vector (make sure the column name is correct)
celltypes <- seurat_obj@meta.data[[celltype_col]]

# Extract the normalized expression matrix (logical values: TRUE if expressed, FALSE if not)
exp_binary <- GetAssayData(seurat_obj, assay = "RNA", layer = "data")[valid_genes, ] > 0


# Initialize the results data frame
prop_df <- data.frame(Cell_Type = unique(celltypes))

# Compute the proportion for each gene
for (gene in valid_genes) {
  # Count cells expressing the gene, grouped by cell type
  expr_counts <- tapply(exp_binary[gene, ], celltypes, sum)
  # Compute the total number of cells
  total_cells <- tapply(celltypes, celltypes, length)
  # Compute the proportion and add it to the data frame
  prop_df[[gene]] <- expr_counts[prop_df$Cell_Type] / total_cells[prop_df$Cell_Type]
}

# Handle NA values (if a cell type has no cells)
prop_df[is.na(prop_df)] <- 0

# Set the output path
output_prop_path <- "/root/union2/output_database/percent_expression_results.tsv"

# Write the file (keep row names)
write.table(prop_df, file = output_prop_path, 
            sep = "\t", 
            row.names = FALSE,  # the first column already contains the cell type
            col.names = c("Cell_Type", valid_genes), 
            quote = FALSE)










###################################################################################################################################################
# Export matrices, foreign-key form ___ sampled test version
# Extract the full expression matrix

library(Seurat)
library(Matrix)
library(readr)

seurat_obj <- readRDS("/root/union2/tezheng/objzhushiwanbi_geneanno1_50new11.rds")
# Assume seurat_obj is the processed Seurat object
# Extract gene names, cell IDs, and the expression matrix
gene_names <- rownames(sampled_seurat[["RNA"]])  # get row names (gene names) directly from the Assay object
cell_ids <- colnames(sampled_seurat[["RNA"]])    # get column names (cell IDs) directly from the Assay object
expression_matrix <- LayerData(sampled_seurat, assay = "RNA", layer = "data")  # extract the normalized data layer

# Export the gene list (deduplicated)
gene_df <- data.frame(name = unique(gene_names))
write_tsv(gene_df, "/root/union2/output_database/test/genes.tsv", col_names = FALSE)

# Export the cell list (deduplicated)
cell_df <- data.frame(cell_id = unique(cell_ids))
write_tsv(cell_df, "/root/union2/output_database/test/cells.tsv", col_names = FALSE)

# Convert to long format (non-zero values only, sparse matrix handling)
expression_long <- summary(as(expression_matrix, "dgCMatrix"))  # convert to sparse matrix triplets
expression_df <- data.frame(
  gene = gene_names[expression_long$i],
  cell = cell_ids[expression_long$j],
  value = expression_long$x
)

write_tsv(expression_df, "/root/union2/output_database/test/expression_long.tsv", col_names = FALSE)


Import gene data

bash
mysql -u [username] -p scRNA_db -e "
  LOAD DATA LOCAL INFILE 'genes.tsv'
  INTO TABLE gene
  (name);
"
Import cell data

bash
mysql -u [username] -p scRNA_db -e "
  LOAD DATA LOCAL INFILE 'cells.tsv'
  INTO TABLE cell
  (cell_id);
"
Import expression data (handle foreign keys via a temporary table)

bash
mysql -u [username] -p scRNA_db -e "
  -- Create temporary table
  CREATE TEMPORARY TABLE temp_expression (
    gene_name VARCHAR(100),
    cell_id VARCHAR(100),
    value FLOAT
  );

  -- Import data into the temporary table
  LOAD DATA LOCAL INFILE 'expression_long.tsv'
  INTO TABLE temp_expression
  (gene_name, cell_id, value);

  -- Insert into the final table (associate foreign keys)
  INSERT INTO expression (gene_id, cell_id, value)
  SELECT g.id, c.id, t.value
  FROM temp_expression t
  JOIN gene g ON t.gene_name = g.name
  JOIN cell c ON t.cell_id = c.cell_id;
"












# Single-cell data export

# Load required packages
library(Seurat)
library(dplyr)

# Assume your Seurat object is named seurat_obj
# Create a data frame containing all metadata and UMAP coordinates
export_df <- seurat_obj@meta.data %>%
  # Convert cell IDs from row names to a column
  tibble::rownames_to_column("cell_id") %>%
  # Select/rename required columns (adjust to your actual column names)
  dplyr::select(
    cell_id,
    celltype2,              # confirm the column name in the metadata matches
    sample_source,          # confirm the column name in the metadata matches
    sample_id,
    gender,
    age,
    nfeature_rna = nFeature_RNA,    # rename Seurat default column name
    ncount_rna = nCount_RNA,
    percent_mt = percent.mt,
    log10_genes_per_umi,    # if it does not exist it needs to be computed (see the comment below)
    seurat_cluster = seurat_clusters,
    age_group               # confirm the column name in the metadata matches
  ) %>%
  # Merge UMAP coordinates (make sure UMAP has been computed)
  bind_cols(
    as.data.frame(Embeddings(seurat_obj[["umap"]])) %>%
      setNames(c("umap_1", "umap_2"))
  )

# Check data preview
head(export_df)

# Export as CSV file
write.csv(export_df, "single_cell_export.csv", 
          row.names = FALSE,    # do not save row names
          quote = TRUE)         # keep quotes on character fields








# Export single-cell data
###############################################################################################################################################
# Developer mode
# Randomly sample the data, keeping only 1/25 of the original, for testing only

# Get all cell names
all_cells <- colnames(seurat_obj)

# Compute the sample size (rounded)
sample_size <- round(length(all_cells) * 1/25)

# Randomly sample cell names
set.seed(123) # for reproducibility
sampled_cells <- sample(all_cells, size = sample_size)

# Create the subset object (keeping all data layers)
sampled_seurat <- subset(seurat_obj, cells = sampled_cells)



# Data export workflow and code

library(Seurat)
library(dplyr)
library(magrittr)

# --------------------------
# Step 1: Extract metadata + UMAP coordinates
# --------------------------
metadata <- seurat_filtered@meta.data %>%
  tibble::as_tibble() %>%  # convert to tibble
  dplyr::select(
    cell_type = celltype2,     # assuming celltype2 is the original column name
    exp_names = exp_names,
    personid = personid,
    sample_id = sample_names,
    gender = gender,
    age = age,
    nfeature_rna = nFeature_RNA,
    ncount_rna = nCount_RNA,
    percent_mt = percent.mt,
    log10_genes_per_umi = log10GenesPerUMI,
    seurat_cluster = seurat_clusters,
    age_group = groupnew
  ) %>%
  mutate(cell_id = rownames(seurat_filtered@meta.data))  # take the row names of the original data directly

# Merge UMAP coordinates
umap_coords <- as.data.frame(seurat_filtered@reductions$umap@cell.embeddings) %>%
  mutate(cell_id = rownames(.))

full_data <- metadata %>%
  inner_join(umap_coords, by = "cell_id")

# --------------------------
# Step 2: Convert exp_names to study accessions
# --------------------------
# Define the mapping dictionary from exp_names to GSE
exp_mapping <- c(
  "2" = "PRJNA708200",
  "21" = "PRJNA1099287",
  "23" = "PRJNA1133168",
  "24" = "PRJNA1088429",
  "26" = "PRJNA978083",
  "27" = "PRJNA1053388",
  "28" = "PRJNA1020551",
  "34" = "PRJNA1023679",
  "35" = "PRJNA999595",
  "36" = "PRJNA940788",
  "42" = "PRJNA975614",
  "48" = "PRJNA903873",
  "53" = "PRJNA891322",
  "60" = "10x_Genomics",
  "62" = "PRJNA849954",
  "78" = "PRJNA1144917",
  "85" = "PRJEB51235",
  "99" = "PRJNA751391",
  "110" = "PRJNA940789"
)

# Add the source column to full_data
full_data <- full_data %>%
  mutate(
    # Convert exp_names to character (to match the dictionary key type)
    exp_str = as.character(exp_names),
    # Generate the source column from the mapping dictionary:
    # - - If exp_str is among the dictionary keys, return the corresponding study accession
    # - - Otherwise mark as "Unknown"
    source = case_when(
      exp_str %in% names(exp_mapping) ~ exp_mapping[exp_str],
      TRUE ~ "Unknown"  # default value
    ),
    # Drop the temporary column exp_str (if it does not need to be kept)
    .keep = "unused"
  )

# --------------------------
# Output check (optional)
# --------------------------
# View the exp_names to source mapping for the first 5 rows
head(full_data %>% select(exp_names, source), 5)

# Count the distribution of the source column
table(full_data$source)

# Remove column
full_data <- full_data %>%
  dplyr::select(-exp_str)

# Rename columns with the rename function
full_data <- full_data %>%
  dplyr::rename(sample_source = source)


# --------------------------
# Step 3: Data cleaning and type conversion
# --------------------------
final_data <- full_data %>%
  mutate(
    age = as.integer(age),          # make sure age is an integer
    gender = as.character(gender),  # convert gender to character
    across(c(nfeature_rna, ncount_rna, percent_mt, log10_genes_per_umi, umap_1, umap_2), as.numeric)
  ) %>%
  # Order columns according to the MySQL table structure
  dplyr::select(
    cell_id, cell_type, sample_source, sample_id,personid, 
    gender, age, nfeature_rna, ncount_rna, 
    percent_mt, log10_genes_per_umi, 
    seurat_cluster, age_group, umap_1, umap_2
  )

# --------------------------
# Step 4: Export as CSV
# --------------------------
write.csv(final_data, "/root/union2/output_database/final_single_cell_export.csv", row.names = FALSE, na = "")










###################################################################################################################################################
# Export matrices, foreign-key form ___ production version
# Extract the full expression matrix

library(Seurat)
library(Matrix)
library(readr)

seurat_obj <- readRDS("/root/union2/tezheng/objzhushiwanbi_geneanno1_50new11.rds")
# Assume seurat_obj is the processed Seurat object
# Extract gene names, cell IDs, and the expression matrix
gene_names <- rownames(seurat_filtered[["RNA"]])  # get row names (gene names) directly from the Assay object
cell_ids <- colnames(seurat_filtered[["RNA"]])    # get column names (cell IDs) directly from the Assay object
expression_matrix <- LayerData(seurat_filtered, assay = "RNA", layer = "data")  # extract the normalized data layer

# Export the gene list (deduplicated)
gene_df <- data.frame(name = unique(gene_names))
write_tsv(gene_df, "/root/union2/output_database/final_genes.tsv", col_names = FALSE)

# Export the cell list (deduplicated)
cell_df <- data.frame(cell_id = unique(cell_ids))
write_tsv(cell_df, "/root/union2/output_database/final_cells.tsv", col_names = FALSE)

# Convert to long format (non-zero values only, sparse matrix handling)
expression_long <- summary(as(expression_matrix, "dgCMatrix"))  # convert to sparse matrix triplets
expression_df <- data.frame(
  gene = gene_names[expression_long$i],
  cell = cell_ids[expression_long$j],
  value = expression_long$x
)

write_tsv(expression_df, "/root/union2/output_database/final_expression_long.tsv", col_names = FALSE)











