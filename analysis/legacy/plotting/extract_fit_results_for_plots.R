#Extract fit results used for plotting
# Load required packages
library(Seurat)
library(ggplot2)
library(Matrix)
library(dplyr)
library(biomaRt)
# 2.3 Trend analysis refinement
library(reshape2)


seurat_obj <- readRDS("/root/union2/tezheng/objzhushiwanbi_geneanno1_50new11.rds")
#############################################################################################################################
# 2. Preliminary gene screening for each cell type
# Using CD4 as an example

# 2.1 Extract CD4+ T cells
cd4_cells <- subset(seurat_obj, subset = celltype2 == "CD4+ T cell")
cd4_cells <- subset(seurat_obj, subset = celltype2 == "NK cell")
cd4_cells <- subset(seurat_obj, subset = celltype2 == "CD8+ T cell")
cd4_cells <- subset(seurat_obj, subset = celltype2 == "Monocyte")
cd4_cells <- subset(seurat_obj, subset = celltype2 == "B cell")
cd4_cells <- subset(seurat_obj, subset = celltype2 == "Dendritic cell")

# Check group distribution
table(cd4_cells$groupnew2)

# 2.2 Compute average expression
# For CD4+ T cells only
cd4_avg <- AggregateExpression(cd4_cells,
                               group.by = "groupnew2",
                               assays = "RNA",
                               slot = "data")$RNA

# Convert to a dense matrix (if not already converted)
cd4_avg_dense <- as.matrix(cd4_avg)

# Define the target gene list
target_genes <- c(
  "WAC-AS1","ADAMTSL4-AS2","AFG3L1P","CCDC13-AS2","ENSG00000291236","ENSG00000269958","ENSG00000253200","ENSG00000282772",
  "ENSG00000288856","ENSG00000273314","ENSG00000290515","ENSG00000286045","ENSG00000258623","ENSG00000259732","ENSG00000290846",
  "ENSG00000277581","ENSG00000289303","RNA5SP532","ENSG00000289835","FAM215A","ENSG00000293517","ENSG00000240040","ENSG00000226332",
  "ENSG00000228838","ENSG00000260304","ENSG00000286999","ENSG00000284994","LINC02109","RN7SKP130","LINC01143","ENSG00000236006",
  "ENSG00000293436","ENSG00000288773","LINC02637"
)

# Batch extraction (by row names)
gene_expression_batch <- cd4_avg_dense[target_genes, ]

# View results (matrix format)
gene_expression_batch

# Convert to a data frame and add a gene name column
gene_expression_df <- as.data.frame(gene_expression_batch) %>%
  tibble::rownames_to_column("Gene")

write.csv(gene_expression_df, file = "/root/union2/output_database/cellexpre/dcexpre.csv", row.names = FALSE)





# 2.3 Trend analysis refinement
library(reshape2)

# Convert the matrix to long format (rows: gene-age group; columns: Gene, AgeGroup, Expression)
cd4_avg_long <- melt(as.matrix(cd4_avg), 
                     varnames = c("Gene", "AgeGroup"),
                     value.name = "Expression")

# Add a numeric age variable (assuming age group is an ordered factor that needs conversion to numeric)
cd4_avg_long$Age <- as.numeric(factor(cd4_avg_long$AgeGroup, levels = unique(cd4_avg_long$AgeGroup)))


# 2.4 Use the mean age within each group instead
# Create a mapping from Group to age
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


# Try fitting piecewise linear models
# Load required packages
library(purrr)
library(dplyr)
library(broom)
library(segmented)

# Define the model-fitting function fit_models
fit_models <- function(gene_data) {
  
  # Save the age range and quantiles for this gene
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
      psi = median(gene_data$Age)  # Initial breakpoint set to the median age
    )
    
    # ------------------------- New code: extract segment slopes -------------------------
    # Extract segment slopes (before and after the breakpoint)
    slopes <- slope(seg_model)
    # First segment slope (before the breakpoint)
    slope_before <- slopes$Age[1, "Est."]
    # Second segment slope (after the breakpoint)
    slope_after <- slopes$Age[2, "Est."]
    # ------------------------------------------------------------------------
    
    seg_model
  }, error = function(e) NULL)  # Ignore fitting errors
  
  # Additionally extract breakpoint information
  if (!is.null(lm_seg) && inherits(lm_seg, "segmented")) {
    psi_est <- lm_seg$psi[1, "Est."]
    psi_se <- lm_seg$psi[1, "St.Err"]
    
    # ------------------------- New code: compute expression at the breakpoint -------------------------
    intercept <- coef(lm_seg)[1]                # Extract the intercept
    slope_before_seg <- coef(lm_seg)[2]          # Slope before the breakpoint
    expression_at_psi <- intercept + slope_before_seg * psi_est  # Compute expression at the breakpoint
    
    # ------------------------- New code: save slopes -------------------------
    slope_before <- slope_before  # Extracted above
    slope_after <- slope_after
  } else {
    psi_est <- NA_real_  # Explicitly set the NA type to numeric
    psi_se <- NA_real_
    
    expression_at_psi <- NA_real_  # New: set expression at the breakpoint to NA
    
    # ------------------------- New code: set slopes to NA -------------------------
    slope_before <- NA_real_
    slope_after <- NA_real_
  }
  
  # Extract the p-value of the segmented model (compatible with naming across versions)
  p_seg <- NA
  if (!is.null(lm_seg)) {
    coef_table <- summary(lm_seg)$coefficients
    coef_names <- rownames(coef_table)
    
    # Match the segmented term name (common patterns)
    seg_pattern <- "U1\\.Age|psi1\\.age|slope\\.change"
    seg_term <- grep(seg_pattern, coef_names, value = TRUE)
    
    if (length(seg_term) == 1) {
      p_seg <- coef_table[seg_term, 4]
    }
  }
  
  
  # Extract statistics
  results <- tibble(
    # Removed, otherwise it raises an error Gene = gene_data$Gene[1],  # Take the first value directly (should be unique after grouping)
    # Linear model results
    p_linear = glance(lm_linear)$p.value[2],
    aic_linear = AIC(lm_linear),
    # Quadratic model results
    p_quad = glance(lm_quad)$p.value[3],
    aic_quad = AIC(lm_quad),
    # Segmented model results (if the fit succeeded)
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
    
    # Goodness-of-fit test
    adj_r2_linear = glance(lm_linear)$adj.r.squared,
    adj_r2_quad = if (!is.null(lm_quad)) glance(lm_quad)$adj.r.squared else NA,
    adj_r2_seg = if (!is.null(lm_seg)) summary(lm_seg)$adj.r.squared else NA,
    
    # ------------------------- New field: segment slopes -------------------------
    slope_before = slope_before,
    slope_after = slope_after,
    
    expression_at_psi = expression_at_psi  # New: add expression at the breakpoint to the results
  )
  
  return(results)
}

# Define the target gene list
target_genes <- c(
  "ENSG00000258053.1","SYNE1.AS1.1","LSP1P5.1"
)

# Genome-wide batch analysis (changed to analyze target genes only)
results <- cd4_avg_long %>%
  filter(Gene %in% target_genes) %>%    # Filter target genes
  group_by(Gene) %>%
  group_modify(~ fit_models(.x)) %>%
  ungroup()


results$FDR_seg <- p.adjust(results$p_seg, method = "BH")  # Multiple-testing correction

# View results
print(results, n = 5, width = Inf)

write.csv(results, file = "/root/union2/output_database/nihenew/dcnihe.csv", row.names = FALSE)




















