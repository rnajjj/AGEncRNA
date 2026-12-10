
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
metadata <- sampled_seurat@meta.data %>%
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
  mutate(cell_id = rownames(sampled_seurat@meta.data))  # take the row names of the original data directly

# Merge UMAP coordinates
umap_coords <- as.data.frame(sampled_seurat@reductions$umap@cell.embeddings) %>%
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
    # - If exp_str is among the dictionary keys, return the corresponding study accession
    # - Otherwise mark as "Unknown"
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
write.csv(final_data, "/root/union2/output_database/test/single_cell_export.csv", row.names = FALSE, na = "")




















#############################################
# Import into MySQL

# First copy the data into the MySQL-specific upload directory  D:\MySQL\Uploads\

# Log in to MySQL
mysql -u your_username -p

# Run the import (assuming database name ncRNA, table name single_cell_data)
USE ncRNA;

LOAD DATA LOCAL INFILE 'D:/MySQL/Uploads/single_cell_export.csv'   # LOCAL is not restricted by file location, but the transfer goes over the network, so it is slower
INTO TABLE single_cell_data
FIELDS
  TERMINATED BY ','       
  ENCLOSED BY '"'         
  ESCAPED BY '\\'         
LINES TERMINATED BY '\n'  
IGNORE 1 LINES
(cell_id, cell_type, sample_source, sample_id, gender, age, 
  nfeature_rna, ncount_rna, percent_mt, log10_genes_per_umi, 
  seurat_cluster, age_group, umap_1, umap_2);

# Prefer the non-LOCAL version
LOAD DATA INFILE 'D:/MySQL/Uploads/single_cell_export.csv'
INTO TABLE single_cell_data
FIELDS
  TERMINATED BY ','       
  ENCLOSED BY '"'         
  ESCAPED BY '\\'         
LINES TERMINATED BY '\n'  
IGNORE 1 LINES
(cell_id, cell_type, sample_source, sample_id, gender, age, 
  nfeature_rna, ncount_rna, percent_mt, log10_genes_per_umi, 
  seurat_cluster, age_group, umap_1, umap_2);

# Step 4: Verify the import result
# -------------------------------------------------------------------
SELECT COUNT(*) FROM single_cell_data;  -- check the total number of rows
SELECT * FROM single_cell_data LIMIT 5; -- spot-check random rows


