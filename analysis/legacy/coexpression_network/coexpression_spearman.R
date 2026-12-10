##################################################################################################################################################
##################################################################################################################################################
##################################################################################################################################################
# Test version
# Co-expression analysis

# Load required R packages
library(Seurat)        # single-cell data processing
library(dplyr)         # data manipulation
library(psych)         # correlation calculation

### 1. Import the B cell single-cell expression matrix (assumed to be a Seurat object)
# Read all single-cell data (example: B_cell_seurat.rds)
seurat_obj <- readRDS("/root/union2/tezheng/objzhushiwanbi_geneanno1_50new11.rds")

# Select the B cell expression data
CD4cell <- subset(seurat_obj, subset = celltype2 == "CD4+ T cell")

# Check the data: make sure the expression matrix exists and is non-empty
# Assume the raw data are stored in the RNA assay, and counts is the unnormalized matrix
DefaultAssay(bcell) <- "RNA"



### 2. Filter low-expression genes (keep genes expressed in at least 10 cells)
# Extract the counts matrix
counts <- GetAssayData(bcell, assay = "RNA", layer = "counts")

# Select genes expressed in at least 10 cells
genes_to_keep <- rownames(counts)[Matrix::rowSums(counts > 0) >= 10]

# Filter low-expression genes
bcell <- subset(bcell, features = genes_to_keep)



### 3. Data normalization (LogNormalize method)
bcell <- NormalizeData(
  object = bcell,
  normalization.method = "LogNormalize",  # commonly used normalization method for single-cell data
  scale.factor = 10000                    # scale factor, default value
)



### 4. Select the target non-coding RNAs and compute their Spearman correlation with all mRNAs
# Extract the normalized expression matrix (rows = genes, columns = cells)
exp_matrix <- GetAssayData(bcell, assay = "RNA", layer = "data")  # log-transformed data

# Define the list of target non-coding RNAs
target_ncRNAs <- c("7SK.4","ENSG00000280441","ENSG00000278996","ENSG00000257322","ENSG00000289100","ENSG00000272256","ENSG00000272211","CHASERR","ENSG00000289474","ENSG00000287351","ANKRD36BP1","ENSG00000265987","TALAM1","ENSG00000289380"

                    )

# Create an empty list to store all results
all_results <- list()

# Loop over each lncRNA ------------------------------------------------------------
# Use a for loop to iterate over each element of the target lncRNA list
# Initialize the counter and total count
total_ncRNAs <- length(target_ncRNAs)  # get the total number of target ncRNAs
processed_count <- 0                   # initialize the processed counter

# Loop over each ncRNA ------------------------------------------------------------
for (ncRNA in target_ncRNAs) {
  # Update the counter
  processed_count <- processed_count + 1
  
  # Debug info: show the current processing progress
  message("\nProcessing ncRNA ", processed_count, "/", total_ncRNAs, ": ", ncRNA,
          " (", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), ")")
  
  # Step 1: Data validation -----------------------------------------------------------
  if (!ncRNA %in% rownames(exp_matrix)) {
    warning_msg <- paste("Target RNA", ncRNA, "is not in the expression matrix, skipped")
    # Debug info: numbered warning message
    message("!! Warning [", processed_count, "/", total_ncRNAs, "]: ", warning_msg)
    warning(warning_msg)
    next
  }
  
  # Debug info: calculation start message
  message("√ Starting correlation calculation...")
  
  # Step 2: Compute correlations ---------------------------------------------------------
  cor_results <- psych::corr.test(
    x = t(as.matrix(exp_matrix)),
    y = as.vector(exp_matrix[ncRNA, ]),
    method = "spearman",
    adjust = "none"
  )
  
  # Check the length of the cor_results results
  message("Debug info: number of rows in cor_results$r: ", length(cor_results$r))
  message("Debug info: number of rows in cor_results$p: ", length(cor_results$p))
  message("Debug info: number of columns in exp_matrix: ", ncol(exp_matrix))
  
  if (length(cor_results$r) != nrow(exp_matrix) || length(cor_results$p) != nrow(exp_matrix)) {
    warning("cor_results length does not match the number of columns in exp_matrix, skipping the current ncRNA: ", ncRNA)
    next
  }
  
  # Step 3: Organize results -----------------------------------------------------------
  result_df <- data.frame(
    ncRNA = rep(ncRNA, nrow(exp_matrix)),  # make sure the lengths are consistent
    gene = rownames(exp_matrix),           # use gene names to make sure the row counts are consistent
    rho = as.vector(cor_results$r),        # make sure it is converted to a vector
    p.value = as.vector(cor_results$p)     # make sure it is converted to a vector
  )
  
  # Check the number of rows in result_df
  message("Debug info: number of rows in result_df: ", nrow(result_df))
  
  # Step 4: Multiple-testing correction -------------------------------------------------------
  result_df$FDR <- p.adjust(result_df$p.value, method = "BH")
  
  # Check the number of significant genes
  message("Debug info: number of significant genes (FDR < 0.1): ", 
          sum(result_df$FDR < 0.1, na.rm = TRUE))
  
  # Step 5: Filter significant results -------------------------------------------------------
  coexpressed_genes <- result_df %>%
    dplyr::filter(abs(rho) > 0.4 & FDR < 0.1) %>%
    dplyr::arrange(desc(abs(rho)))
  
  # Check the number of rows in coexpressed_genes
  message("Debug info: number of genes retained after filtering: ", nrow(coexpressed_genes),
          " (|rho|>0.4 & FDR<0.1)")
  
  # Step 6: Store results -----------------------------------------------------------
  all_results[[ncRNA]] <- coexpressed_genes
  
  # Debug info: current processing finished
  message("√ Done! Elapsed time: ", 
          round(system.time({})[3], 2), " s")  # actual timing statistics can be added here
}
# Merge all results
final_results <- do.call(rbind, all_results)

# Output the final results
write.csv(final_results, "/root/union2/cellmarker/B/all_coexpressed_genes.csv", row.names = FALSE)






##################################################################################################################################################
##################################################################################################################################################
##################################################################################################################################################
# Production version
# In this version, co-expression analysis is performed only in cells expressing the gene of interest, which should be more precise



# Co-expression analysis

# Load required R packages
library(Seurat)        # single-cell data processing
library(dplyr)         # data manipulation
library(psych)         # correlation calculation

### 1. Import the B cell single-cell expression matrix (assumed to be a Seurat object)
# Read all single-cell data (example: B_cell_seurat.rds)
bcell <- readRDS("/root/union2/tezheng/objzhushiwanbi_geneanno1_50new.rds")

# Select the B cell expression data
bcell <- subset(bcell, subset = celltype2 == "B cell")

# Check the data: make sure the expression matrix exists and is non-empty
# Assume the raw data are stored in the RNA assay, and counts is the unnormalized matrix
DefaultAssay(bcell) <- "RNA"



### 2. Filter low-expression genes (keep genes expressed in at least 10 cells)
# Extract the counts matrix
counts <- GetAssayData(bcell, assay = "RNA", layer = "counts")

# Select genes expressed in at least 10 cells
genes_to_keep <- rownames(counts)[Matrix::rowSums(counts > 0) >= 10]

# Filter low-expression genes
bcell <- subset(bcell, features = genes_to_keep)



### 3. Data normalization (LogNormalize method)
bcell <- NormalizeData(
  object = bcell,
  normalization.method = "LogNormalize",  # commonly used normalization method for single-cell data
  scale.factor = 10000                    # scale factor, default value
)



### 4. Select the target non-coding RNAs and compute their Spearman correlation with all mRNAs
# Extract the normalized expression matrix (rows = genes, columns = cells)
exp_matrix <- GetAssayData(bcell, assay = "RNA", layer = "data")  # log-transformed data

# Define the list of target non-coding RNAs
target_ncRNAs <- c("7SK.4","ENSG00000280441","ENSG00000278996","ENSG00000257322","ENSG00000289100","ENSG00000272256","ENSG00000272211","CHASERR","ENSG00000289474","ENSG00000287351","ANKRD36BP1","ENSG00000265987","TALAM1","ENSG00000289380"
                   
)

# Create an empty list to store all results
all_results <- list()

# Loop over each lncRNA ------------------------------------------------------------
# Use a for loop to iterate over each element of the target lncRNA list
# Initialize the counter and total count
total_ncRNAs <- length(target_ncRNAs)  # get the total number of target ncRNAs
processed_count <- 0                   # initialize the processed counter

# Loop over each ncRNA ------------------------------------------------------------
for (ncRNA in target_ncRNAs) {
  # Update the counter
  processed_count <- processed_count + 1
  
  # In each iteration, select the cell subpopulation expressing this ncRNA
  expressed_cells <- which(exp_matrix[ncRNA, ] > 0)
  sub_matrix <- exp_matrix[, expressed_cells]
  
  # Debug info: show the current processing progress
  message("\nProcessing ncRNA ", processed_count, "/", total_ncRNAs, ": ", ncRNA,
          " (", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), ")")
  
  # Step 1: Data validation -----------------------------------------------------------
  if (!ncRNA %in% rownames(sub_matrix)) {
    warning_msg <- paste("Target RNA", ncRNA, "is not in the expression matrix, skipped")
    # Debug info: numbered warning message
    message("!! Warning [", processed_count, "/", total_ncRNAs, "]: ", warning_msg)
    warning(warning_msg)
    next
  }
  
  # Debug info: calculation start message
  message("√ Starting correlation calculation...")
  
  # Step 2: Compute correlations ---------------------------------------------------------
  cor_results <- psych::corr.test(
    x = t(as.matrix(sub_matrix)),
    y = as.vector(sub_matrix[ncRNA, ]),
    method = "spearman",
    adjust = "none"
  )
  
  # Check the length of the cor_results results
  message("Debug info: number of rows in cor_results$r: ", length(cor_results$r))
  message("Debug info: number of rows in cor_results$p: ", length(cor_results$p))
  message("Debug info: number of columns in sub_matrix: ", ncol(sub_matrix))
  
  if (length(cor_results$r) != nrow(sub_matrix) || length(cor_results$p) != nrow(sub_matrix)) {
    warning("cor_results length does not match the number of columns in sub_matrix, skipping the current ncRNA: ", ncRNA)
    next
  }
  
  # Step 3: Organize results -----------------------------------------------------------
  result_df <- data.frame(
    ncRNA = rep(ncRNA, nrow(sub_matrix)),  # make sure the lengths are consistent
    gene = rownames(sub_matrix),           # use gene names to make sure the row counts are consistent
    rho = as.vector(cor_results$r),        # make sure it is converted to a vector
    p.value = as.vector(cor_results$p)     # make sure it is converted to a vector
  )
  
  # Check the number of rows in result_df
  message("Debug info: number of rows in result_df: ", nrow(result_df))
  
  # Step 4: Multiple-testing correction -------------------------------------------------------
  result_df$FDR <- p.adjust(result_df$p.value, method = "BH")
  
  # Check the number of significant genes
  message("Debug info: number of significant genes (FDR < 0.1): ", 
          sum(result_df$FDR < 0.1, na.rm = TRUE))
  
  # Step 5: Filter significant results -------------------------------------------------------
  coexpressed_genes <- result_df %>%
    dplyr::filter(abs(rho) > 0.4 & FDR < 0.1) %>%
    dplyr::arrange(desc(abs(rho)))
  
  # Check the number of rows in coexpressed_genes
  message("Debug info: number of genes retained after filtering: ", nrow(coexpressed_genes),
          " (|rho|>0.4 & FDR<0.1)")
  
  # Step 6: Store results -----------------------------------------------------------
  all_results[[ncRNA]] <- coexpressed_genes
  
  # Debug info: current processing finished
  message("√ Done! Elapsed time: ", 
          round(system.time({})[3], 2), " s")  # actual timing statistics can be added here
}
# Merge all results
final_results <- do.call(rbind, all_results)

# Output the final results
write.csv(final_results, "/root/union2/cellmarker/B/filtered_all_coexpressed_genes.csv", row.names = FALSE)



##################################################################################################################################################
##################################################################################################################################################
##################################################################################################################################################
# The computed co-expression modules need a second round of filtering, selecting strongly and positively correlated genes

# 1. Read the file filtered_all_coexpressed_genes.csv from the local D drive

# 2. The file has the following format, with 5 columns; this is the header content
"ncRNA","gene","rho","p.value","FDR"
"7SK.4","7SK.4",1,0,0
"7SK.4","MT-ATP6",-0.60518009627345,0,0
"7SK.4","ARHGAP15",-0.590377870237491,0,0
"7SK.4","MT-ND4",-0.578183801381857,2.64671006002407e-316,1.68959353456787e-312
"7SK.4","PRKCB",-0.575932935862819,2.68684037511334e-313,1.37216937957038e-309
"7SK.4","AFF3",-0.575754273763214,4.6439112221388e-313,1.97637121762191e-309
"7SK.4","BANK1",-0.569329122945878,1.30757094791807e-304,4.7698320221554e-301
"7SK.4","OSBPL10",-0.568334518802446,2.55753070819749e-303,8.16331832922787e-300
"7SK.4","ARHGAP24",-0.567429469025194,3.79379778528396e-302,1.07638473830251e-298

# 3. 
































