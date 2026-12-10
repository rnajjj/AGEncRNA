#############################################################################################################################
#############################################################################################################################
#############################################################################################################################
#############################################################################################################################
#############################################################################################################################
# Select age-related non-coding RNAs and test their statistical significance

# Load the required packages
library(Seurat)
library(ggplot2)
library(Matrix)
library(dplyr)
library(biomaRt)




#############################################################################################################################
# 1. Assign ages to 11 groups and number them, then check the number of cells in each group

# Create a copy column (keeping the original data)
seurat_obj$age2 <- as.numeric(seurat_obj$age)  # first convert to character to avoid factor-type problems

breaks <- c(0, 10, 20, 30, 40, 50, 60, 66, 70, 76, 80, Inf)
seurat_obj$groupnew <- cut(seurat_obj$age2,
                           breaks = breaks,
                           right = FALSE,
                           labels = FALSE)

# Create the grouping factor (including all possible group levels)
seurat_obj$groupnew2 <- factor(seurat_obj$groupnew, 
                                 levels = 1:11,  # make sure all groups are included
                                 labels = paste0("Group", 1:11))  # labels can be customized
table(seurat_obj$groupnew2, useNA = "always")
#Number of cells in each group
Group1  Group2  Group3  Group4  Group5  Group6  Group7  Group8  Group9 Group10 
43153   71429  103342   54062   92832   67709   40145   18821   21955   30402 
Group11    <NA> 
  15048       0 

saveRDS(seurat_obj,"/root/union2/tezheng/objzhushiwanbi_geneanno1_50new11.rds")



seurat_obj <- readRDS("/root/union2/tezheng/objzhushiwanbi_geneanno1_50new11.rds")
seurat_obj <- readRDS("/root/union2/tezheng/objzhushiwanbi_geneanno1_50new11_6celltype.rds")
#############################################################################################################################
# 2. For each cell type, do a preliminary gene screen
# Take CD4 as an example

# 2.1 Extract CD4+ T cells
cd4_cells <- subset(seurat_obj, subset = celltype2 == "CD4+ T cell")
cd4_cells <- subset(seurat_obj, subset = celltype2 == "NK cell")
cd4_cells <- subset(seurat_obj, subset = celltype2 == "CD8+ T cell")
cd4_cells <- subset(seurat_obj, subset = celltype2 == "Monocyte")
cd4_cells <- subset(seurat_obj, subset = celltype2 == "B cell")
cd4_cells <- subset(seurat_obj, subset = celltype2 == "Dendritic cell")

# Check the group distribution
table(cd4_cells$groupnew2)

# 2.2 Compute average expression
# For CD4+ T cells only
cd4_avg <- AggregateExpression(cd4_cells,
                               group.by = "groupnew2",
                               assays = "RNA",
                               slot = "data")$RNA

# 2.3 Trend analysis optimization
library(reshape2)

# Convert the matrix to long format (rows: gene-age group; columns: Gene, AgeGroup, Expression)
cd4_avg_long <- melt(as.matrix(cd4_avg), 
                     varnames = c("Gene", "AgeGroup"),
                     value.name = "Expression")

# Add a numeric age variable (assuming the age group is an ordered factor that must be converted to numeric)
cd4_avg_long$Age <- as.numeric(factor(cd4_avg_long$AgeGroup, levels = unique(cd4_avg_long$AgeGroup)))


# 2.4 Switch to using the mean age within each group
# Create the mapping from Group to age
group_age_mapping <- c(
  Group1 = 4.4,
  Group2 = 12.875,
  Group3 = 25.5,
  Group4 = 37.5,
  Group5 = 45.25,
  Group6 = 53.2,
  Group7 = 62,
  Group8 = 67.2,
  Group9 = 72.17,
  Group10 = 76.67,
  Group11 = 83
)

# Map AgeGroup to numeric age
cd4_avg_long$Age <- group_age_mapping[cd4_avg_long$AgeGroup]

# 2.5   3 kinds of model tests, selecting the top 100 significant genes for each
# Load required packages
library(purrr)
library(dplyr)
library(broom)
library(segmented)

###########################################################################################################
# Model without the turning-point y-coordinate
# Define the model-fitting function fit_models
fit_models <- function(gene_data) {
  
  # Save the age range and quantiles of this gene
  age_min <- min(gene_data$Age)
  age_max <- max(gene_data$Age)
  age_q10 <- quantile(gene_data$Age, 0.1)
  age_q90 <- quantile(gene_data$Age, 0.9)
  
  # Model 1: linear model
  lm_linear <- lm(Expression ~ Age, data = gene_data)
  
  # Model 2: quadratic model
  lm_quad <- lm(Expression ~ Age + I(Age^2), data = gene_data)
  
  # Model 3: piecewise linear model (breakpoint estimated automatically)
  lm_seg <- tryCatch({
    seg_model <- segmented(
      lm(Expression ~ Age, data = gene_data),
      seg.Z = ~Age,
      psi = median(gene_data$Age)  # initial breakpoint set to the median age
    )
    
    # ------------------------- New code: extract piecewise slopes -------------------------
    # Extract the piecewise slopes (before and after the breakpoint)
    slopes <- slope(seg_model)
    # Slope of the first segment (before the breakpoint)
    slope_before <- slopes$Age[1, "Est."]
    # Slope of the second segment (after the breakpoint)
    slope_after <- slopes$Age[2, "Est."]
    # ------------------------------------------------------------------------
    
    seg_model
  }, error = function(e) NULL)  # ignore fitting errors
  
  
  # Supplementary extraction of breakpoint information
  if (!is.null(lm_seg) && inherits(lm_seg, "segmented")) {
    psi_est <- lm_seg$psi[1, "Est."]
    psi_se <- lm_seg$psi[1, "St.Err"]
    # ------------------------- New code: save slopes -------------------------
    slope_before <- slope_before  # extracted above
    slope_after <- slope_after
  } else {
    psi_est <- NA_real_  # explicitly set the NA type to numeric
    psi_se <- NA_real_
    # ------------------------- New code: set slopes to NA -------------------------
    slope_before <- NA_real_
    slope_after <- NA_real_
  }
  
  # Extract the p-value of the piecewise model (compatible with naming across versions)
  p_seg <- NA
  if (!is.null(lm_seg)) {
    coef_table <- summary(lm_seg)$coefficients
    coef_names <- rownames(coef_table)
    
    # Match the piecewise term name (common patterns)
    seg_pattern <- "U1\\.Age|psi1\\.age|slope\\.change"
    seg_term <- grep(seg_pattern, coef_names, value = TRUE)
    
    if (length(seg_term) == 1) {
      p_seg <- coef_table[seg_term, 4]
    }
  }
  
  
  # Extract statistics
  results <- list(
    # Removed, otherwise it raises an error Gene = gene_data$Gene[1],  # take the first value directly (should be unique after grouping)
    # Linear model results
    p_linear = glance(lm_linear)$p.value[2],
    aic_linear = AIC(lm_linear),
    # Quadratic model results
    p_quad = glance(lm_quad)$p.value[3],
    aic_quad = AIC(lm_quad),
    # Piecewise model results (if the fit succeeded)
    # Should be changed to (extract the p-value of the slope-change term)
    p_seg = p_seg,
    aic_seg = if (!is.null(lm_seg)) AIC(lm_seg) else NA,
    
    # Added age statistics
    age_min = age_min,
    age_max = age_max,
    age_q10 = age_q10,
    age_q90 = age_q90,
    # Breakpoint information
    psi_est = psi_est,
    psi_se = psi_se,
    
    # Goodness-of-fit tests
    adj_r2_linear = glance(lm_linear)$adj.r.squared,
    adj_r2_quad = if (!is.null(lm_quad)) glance(lm_quad)$adj.r.squared else NA,
    adj_r2_seg = if (!is.null(lm_seg)) summary(lm_seg)$adj.r.squared else NA,
    
    # ------------------------- New fields: piecewise slopes -------------------------
    slope_before = slope_before,
    slope_after = slope_after
  )
  
  return(results)
}

########################################################################################################
# Model that computes the breakpoint y-coordinate



# Genome-wide batch analysis (processed by gene group)
results <- cd4_avg_long %>%
  group_by(Gene) %>%
  group_modify(~ as_tibble(fit_models(.x))) %>%
  ungroup()

print(results, n = 5, width = Inf)  # show the first 5 rows, without column truncation

# Compute the proportion of missing p-values for each model
results %>% 
  summarise(
    fail_linear = mean(is.na(p_linear)), 
    fail_quad = mean(is.na(p_quad)), 
    fail_seg = mean(is.na(p_seg))
  )


# Or a stricter approach: correct only for genes that were fitted successfully
valid_seg <- results %>% filter(!is.na(p_seg))  # extract successfully fitted genes

print(valid_seg, n = 5, width = Inf)  # show the first 5 rows, without column truncation



#############################################################################################
# p_seg FDR_seg
valid_seg$FDR_seg <- p.adjust(valid_seg$p_seg, method = "BH")  # multiple-testing correction

# dplyr::select explicitly uses dplyr's select function to avoid a conflict with MASS
results <- results %>% 
  left_join(valid_seg %>% dplyr::select(Gene, FDR_seg), by = "Gene")


# Count the number and proportion of significant genes
fdr_summary <- results %>%
  summarise(
    n_total = n(),                                  # total number of genes
    n_significant = sum(FDR_seg < 0.05, na.rm = TRUE),  # number of significant genes
    prop_significant = n_significant / sum(!is.na(FDR_seg))  # proportion among successfully fitted genes
  )

# Output results
print(fdr_summary)




# 2.6 Start filtering the model-fit data - the first group is mainly piecewise linear models
# 2.6.1 Basic filtering - make sure the piecewise model succeeded and is significant
#################################################################################################
# Select genes whose piecewise model succeeded and whose FDR is significant
valid_seg_ob <- valid_seg %>%
  filter(
    !is.na(aic_seg),          # piecewise model fitted successfully
    FDR_seg < 0.05,           # significant after multiple-testing correction
    !is.na(p_seg),            # breakpoint coefficient exists
    p_seg < 0.05              # breakpoint change is significant (raw p-value)
  )

nrow(valid_seg_ob)


###############################################################################################
# 2.6.3 Tiered filtering logic
final_genes <- valid_seg_ob %>%
  filter(
    # Additional reliability conditions
    psi_est > age_q10 & psi_est < age_q90,  # use the precomputed quantiles of this gene
    psi_se < (age_max - age_min) * 0.15,     # use the precomputed age span of this gene
    
    adj_r2_seg > 0.85                 # piecewise model explains at least 30% of the variance
  )
nrow(final_genes)
print(final_genes, n = 5, width = Inf)  # show the first 5 rows, without column truncation

# Plot a histogram of the adjusted R-squared distribution
ggplot(valid_seg_ob, aes(x = adj_r2_seg)) +
  geom_histogram(binwidth = 0.05, fill = "skyblue", color = "black") +
  geom_vline(xintercept = 0.3, color = "red", linetype = "dashed") +
  labs(
    title = "Distribution of Adjusted R² for Segmented Models",
    x = "Adjusted R-squared",
    y = "Number of Genes"
  ) +
  theme_minimal()

# View the merged data
print(final_genes, n = 5, width = Inf)


#############################################################################################################################
# Annotate gene types for them
# Select the Ensembl dataset (human genes)
ensembl <- useEnsembl(biomart = "genes", dataset = "hsapiens_gene_ensembl")

# Extract the list of genes to annotate
gene_list <- final_genes$Gene

# Query gene types in two rounds (compatible with gene names and Ensembl IDs)
# First attempt: query by gene name
gene_type_name <- getBM(
  attributes = c("external_gene_name", "gene_biotype"),
  filters = "external_gene_name",
  values = gene_list,
  mart = ensembl
) 


# Find unmatched genes
unmatched_genes <- setdiff(gene_list, gene_type_name$Gene)

# Second attempt: query by Ensembl ID
gene_type_id <- getBM(
  attributes = c("ensembl_gene_id", "gene_biotype"),
  filters = "ensembl_gene_id",
  values = unmatched_genes,
  mart = ensembl
)


# Rename the gene_type_id column
names(gene_type_id)[1] <- "Gene"
names(gene_type_id)[2] <- "gene_type"

# Rename the gene_type_id column
names(gene_type_name)[1] <- "Gene"
names(gene_type_name)[2] <- "gene_type"

# Merge the two data frames (stacked vertically)
gene_type_map <- bind_rows(gene_type_name, gene_type_id)

# View the merged results
head(gene_type_map)

final_genes <- final_genes %>%
  left_join(gene_type_map, by = "Gene")

# View results (show the first 5 rows)
print(final_genes, n = 5, width = Inf)

# Save results
#write.csv(final_genes, file = "/root/union2/xianzhugene/DC/gene_DC", row.names = FALSE)


# Method 1: use dplyr pipe operations
unique_gene_types <- final_genes %>%
  distinct(gene_type) %>%  # remove duplicates
  arrange(gene_type)       # sort alphabetically (optional)
  
# Print as a tidy table (suitable for viewing in the console)
print(unique_gene_types, n = Inf)  # show all rows

# Mt_tRNA	Mitochondrial tRNA, responsible for transporting amino acids
# lncRNA	Long non-coding RNA, involved in chromatin modification, transcriptional regulation, etc.
# miRNA	MicroRNA, regulates gene expression by binding to mRNA
# misc_RNA	Other unclassified non-coding RNAs (may include novel regulatory RNAs)
# snRNA	Small nuclear RNA, involved in pre-mRNA splicing
# snoRNA	Small nucleolar RNA, guides chemical modification of rRNA



# Select specific non-coding RNAs
ncrna_types <- c(
  "Mt_tRNA",    # mitochondrial tRNA
  "lncRNA",     # long non-coding RNA
  "miRNA",      # microRNA
  "misc_RNA",   # other unclassified non-coding RNAs
  "snRNA",      # small nuclear RNA
  "snoRNA",      # small nucleolar RNA
  "rRNA"
)

# Select non-coding RNA genes
ncrna_genes <- final_genes %>%
  filter(
    gene_type %in% ncrna_types,  # match the specified types
    !is.na(gene_type)            # exclude NA values (optional)
  )

# View a results overview
print(ncrna_genes, n = 5, width = Inf)

# Save results
write.csv(ncrna_genes, file = "/root/union2/xianzhugenenew/DC/ncrna_gene_DC", row.names = FALSE)

#############################################################################################################################
# Slope-based gene selection - 1. Select turning-point genes
turning_genes <- ncrna_genes %>%
  filter(
    psi_est >= 30 & psi_est <= 60,        # breakpoint between ages 40 and 60
    abs(slope_after - slope_before) > 0.3, # slopes before and after differ significantly
  ) %>%
  arrange(desc(abs(slope_after - slope_before)))  # sort by magnitude of change

# Output results
print(turning_genes, n = 5, width = Inf)

nrow(turning_genes)
# Save results
write.csv(turning_genes, file = "/root/union2/xianzhugenenew/DC/turning_DC", row.names = FALSE)

#############################################################################################################################
# Selection criteria - 2. Select positively correlated genes
persistent_genes <- ncrna_genes %>%
  filter(
    # Slope before the breakpoint > 0 and slope after the breakpoint > 0
    slope_before > 0 & slope_after > 0,
  )

nrow(persistent_genes)

# Save results
write.csv(persistent_genes, file = "/root/union2/xianzhugenenew/DC/persistent_genes_DC", row.names = FALSE)

#############################################################################################################################
# - 3. Select genes with sharp changes in old age
# Selection criterion 1: sharp increase in old age
up_in_old <- ncrna_genes %>%
  filter(
    psi_est > 60,                   # breakpoint lies in old age
    slope_after > abs(slope_before), # rate of increase after the breakpoint exceeds that before
    FDR_seg < 0.05,                 # piecewise model significant
    slope_after > 0                 # positive growth after the breakpoint
  )

nrow(up_in_old)

# Selection criterion 2: sharp decrease in old age
down_in_old <- ncrna_genes %>%
  filter(
    psi_est > 60,                   
    slope_after < -abs(slope_before), 
    FDR_seg < 0.05,
    slope_after < 0                 
  )

nrow(down_in_old)
#Plot the filtered genes

# View a results overview
print(up_in_old, n = 10, width = Inf)


# Save results
write.csv(up_in_old, file = "/root/union2/xianzhugenenew/DC/up_in_old_DC", row.names = FALSE)






# Extract expression data of specific genes
diaph1_data <- cd4_avg_long %>%
  filter(Gene == "ENSG00000258053") %>%
  # Make sure ages are sorted numerically
  arrange(Age)

# Basic line plot
p <- ggplot(diaph1_data, aes(x = Age, y = Expression)) +
  # Line + points
  geom_line(color = "#2c7bb6", linewidth = 1.2) +  # blue line
  geom_point(color = "#d7191c", size = 3) +        # red points
  # Smoothed trend line (optional)
  geom_smooth(method = "loess", formula = y ~ x, 
              se = TRUE, color = "#1a9641", alpha = 0.2) +  # green trend band
  # Title and axis labels
  labs(
    title = "Gene Expression in CD4+ T Cells Across Age Groups",
    subtitle = "Group averages with LOESS smoothing",
    x = "Age (years)",
    y = "Normalized Expression Level"
  ) +
  # Theme adjustments
  theme_bw(base_size = 12) +
  theme(
    plot.title = element_text(face = "bold", hjust = 0.5),
    plot.subtitle = element_text(hjust = 0.5, color = "gray40"),
    axis.title = element_text(face = "bold"),
    panel.grid.minor = element_blank()
  )

print(p)

output_dir <- "/root/union2/output_database/4types_expression"  # replace with the actual path

# Save as PNG
ggsave(
  filename = file.path(output_dir, "example_persist.png"),
  plot = p,                  # the plot object to save
  width = 11,                # width (inches)
  height = 7,                # height (inches)
  dpi = 300,                 # resolution (300 dpi is high definition)
  bg = "white"               # background color (avoids a transparent background)
)




#############################################################################################################################
#############################################################################################################################
#############################################################################################################################
#############################################################################################################################
#############################################################################################################################
# Find the co-expressed genes of significant non-coding RNAs and take the top few dozen for enrichment analysis, to infer the functions of the significant non-coding RNAs
# Co-expression analysis
# Load required R packages
### 1. Import data and extract CD4+ T cells  - usable in the R4 environment
library(Seurat)
library(dplyr)
library(WGCNA)  # efficient correlation calculation

#seurat_obj <- readRDS("/root/union2/tezheng/objzhushiwanbi_geneanno1_50new11.rds")
#cd4_cells <- subset(seurat_obj, subset = celltype2 == "B cell")
# Monocyte   CD4+ T cell

#mv final_results_mono final_results_mono.csv

# Extract gene names from the file_ Linux
tail -n +2 persistent_genes_DC | cut -d',' -f1 | paste -sd ',' | sed 's/,$//'
tail -n +2 turning_DC | cut -d',' -f1 | paste -sd ',' | sed 's/,$//'
tail -n +2 up_in_old_DC | cut -d',' -f1 | paste -sd ',' | sed 's/,$//'

# User-defined list of target ncRNAs
target_ncRNAs <- c("ENSG00000287348","PAXIP1-AS2","ENSG00000291144","ENSG00000287691","ENSG00000237604",
                   "ENSG00000287348","LARS2-AS1","EIF2B5-DT","ENSG00000289251","ENSG00000293372","LINC01257",
                   "ENSG00000287258","ENSG00000289594","ENSG00000287193","ENSG00000261026","ENSG00000259661",
                   "ENSG00000261471","ENSG00000277188","RN7SKP283","ENSG00000293592","ENSG00000291219","ENSG00000289029",
                   "ENSG00000236961","ENSG00000251127","COL4A2-AS1","ENSG00000228496")  

### 2. Filter low-expression genes (keep genes expressed in >=10 cells)
DefaultAssay(cd4_cells) <- "RNA"
counts <- GetAssayData(cd4_cells, assay = "RNA", layer = "counts")

genes_to_keep <- union(
  rownames(counts)[Matrix::rowSums(counts > 0) >= 10],  # condition for regular genes
  target_ncRNAs                                         # ncRNAs that are force-retained
)

cd4_cells <- subset(cd4_cells, features = genes_to_keep)

### 4. Select mRNAs and retain the target ncRNAs
# Extract protein-coding genes
rna_genes <- rownames(cd4_cells)[
  cd4_cells[["RNA"]]@misc$gene_annotation$gene_biotype == "protein_coding"
]



# Merge retained genes - keep both mRNAs and the target RNAs; their expression data are stored in cd4_cells
genes_to_keep <- union(rna_genes, target_ncRNAs)
cd4_cells <- subset(cd4_cells, features = genes_to_keep)

### 5. Efficient correlation calculation - extract the expression matrix from cd4_cells
exp_matrix <- GetAssayData(cd4_cells, assay = "RNA", layer = "data")



# Initialize the results list
all_results <- list()

i = 1

total = length(target_ncRNAs)

# Iterate over each ncRNA in the target ncRNA list
for (ncRNA in target_ncRNAs) {
  # Print progress information with a timestamp, example format: [14:32:45] Processing (3/20): MALAT1
  cat("\n[", format(Sys.time(), "%H:%M:%S"), "] Processing (", i, "/", total, "): ", ncRNA, "\n", sep="")
  
  # Check whether the current ncRNA is present in the row names of the expression matrix
  if (!ncRNA %in% rownames(exp_matrix)) {
    # If not present, output a warning and skip the remaining processing
    cat("!! Note: skipping ncRNA not present in the expression matrix, current progress ", i, "/", total, "\n", sep="")
    warning("Skipping ncRNA that does not exist: ", ncRNA)  # generate an R warning
    i <<- i + 1  # use global assignment to force-update the outer counter
    next         # go directly to the next loop iteration
  }
  
  # Compute the Spearman correlation between the current ncRNA and all genes
  cat("-- Computing Spearman correlation...")
  cor_res <- WGCNA::corAndPvalue(
    x = t(exp_matrix),           # transpose the expression matrix (rows are samples, columns are genes)
    y = exp_matrix[ncRNA, ],     # extract the expression vector of the current ncRNA
    method = "spearman"          # use the non-parametric Spearman correlation coefficient
  )
  # Print the dimensions of the result, e.g. Done (matrix dimensions: 20000x1)
  cat("Done (matrix dimensions: ", nrow(cor_res$cor), "x", ncol(cor_res$cor), ")\n", sep="")
  
  # Combine the results into a data frame
  result_df <- data.frame(
    ncRNA = ncRNA,                   # name of the ncRNA currently analyzed
    gene = rownames(exp_matrix),     # all gene names (from the matrix row names)
    rho = cor_res$cor,               # correlation coefficient
    p.value = cor_res$p,             # raw p-value
    stringsAsFactors = FALSE         # do not automatically convert to factors
  )
  cat("-- Raw results generated (", nrow(result_df), " rows)\n", sep="")  # print the number of data rows
  
  # Apply Benjamini-Hochberg multiple-testing correction to the p-values
  result_df$FDR <- p.adjust(result_df$p.value, method = "BH")
  cat("-- FDR correction done\n")
  
  # Sort in descending order, distinguishing positive and negative signs
  sorted_genes <- result_df[order(result_df$rho, decreasing = TRUE), ]
  
  # Select positively correlated genes (rho > 0)
  pos_cor_genes <- sorted_genes[sorted_genes$rho > 0, ]
  
  # Output the extreme values among the positively correlated genes
  cat("Max rho: ", 
      round(pos_cor_genes$rho[2], 3),  # take the first one (the maximum after sorting)
      ", min rho: ", 
      ifelse(nrow(pos_cor_genes) > 0, 
             round(pos_cor_genes$rho[nrow(pos_cor_genes)], 3), 
             "N/A"),  # handle the case with no positively correlated genes
      ")\n", sep="")
  
  # Store the results in the list, indexed by ncRNA name
  all_results[[ncRNA]] <- pos_cor_genes
  cat("-- Results saved (keeping ", nrow(pos_cor_genes), " positively correlated genes)\n", sep="")
  ############################ End of modification ############################
  
  # Show the current progress (i/total)
  cat("[Progress] ", i, "/", total,"\n", sep="")
  
  i = i + 1  # update the loop counter (note the difference from the global assignment at the !! Note line)
}
# Final completion output, counting the number of valid ones processed
cat("\n======== Processing complete, processed ", length(all_results), " valid ncRNAs ========\n")

# Merge all results
final_results <- do.call(rbind, all_results)
write.csv(final_results, file = "/root/union2/xianzhugeneall/DC/final_results_DC.csv", row.names = FALSE)
# Save results
write.csv(final_results, file = "/root/union2/xianzhugenenew/Monocyte/final_results_CD4.csv", row.names = FALSE)

# !!!!!!!!!!!!!!!!!!!!!! Should later be changed to saving as CSV, for easier downstream handling
# Save results
write.csv(final_results, file = "/root/union2/xianzhugene/B/final_results_Bbuchong.csv", row.names = FALSE)

# Save results
write.csv(final_results, file = "/root/union2/xianzhugene/B/final_results_B.csv", row.names = FALSE)


cd4_cells <- subset(seurat_obj, subset = celltype2 == "NK cell")
cd4_cells <- subset(seurat_obj, subset = celltype2 == "CD8+ T cell")
cd4_cells <- subset(seurat_obj, subset = celltype2 == "Monocyte")
cd4_cells <- subset(seurat_obj, subset = celltype2 == "B cell")
cd4_cells <- subset(seurat_obj, subset = celltype2 == "Dendritic cell")







