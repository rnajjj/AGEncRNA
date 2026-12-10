# ------------------------------------------------------------------------------
# -----                                                                    -----
# -----                        AD APOE Project                             -----
# -----                                                                    -----
# -----                           Gate Lab                                 -----
# -----                     Northwestern University                        -----
# -----                                                                    -----
# ------------------------------------------------------------------------------
#
# Date: 08-16-2022
# Written by: Natalie Piehl
# Summary: Preprocess RNA with Seurat
#
#-------------------------------------------------------------------------------
# Initialization

# Load required R libraries
suppressMessages({
  library("plyr")  # Data manipulation and merging
  library("tidyverse")  # Data manipulation and visualization
  library("Seurat")  # Single-cell analysis
  library("ggthemes")  # ggplot2 themes
  library("ggrepel")  # Text labels
  library("grid")  # Plot layout
  library("DoubletFinder")  # Doublet detection
  library("doMC")  # Multicore parallel computing
  library("xlsx")  # Excel file reading and writing
  library("RColorBrewer")  # Color management
})

# Initialize input parameters
soupx_dir <- "/path/to/soupx/results/"  # Path to SoupX results
metadata_path <- "/path/to/metadata.xlsx"  # Path to metadata file
output_dir <- "/path/to/output/folder/"  # Output folder path
prefiltering_qc_plot_dir <- paste0(output_dir, "prefiltering_qc_plots/")  # Path for pre-filtering QC plots
postfiltering_qc_plot_dir <- paste0(output_dir, "postfiltering_qc_plots/")  # Path for post-filtering QC plots
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)  # Create output folder
dir.create(prefiltering_qc_plot_dir, showWarnings = FALSE, recursive = TRUE)  # Create pre-filtering QC plot folder
dir.create(postfiltering_qc_plot_dir, showWarnings = FALSE, recursive = TRUE)  # Create post-filtering QC plot folder

# Set the number of cores for parallel computing
registerDoMC(cores = 12)

#-------------------------------------------------------------------------------
# Generate Seurat objects

# Get the SoupX-corrected count folders
soupx_sample_dirs <- list.dirs(path = soupx_dir, full.names = TRUE, recursive = FALSE)  # Sample folder paths
samples <- list.dirs(path = soupx_dir, full.names = FALSE, recursive = FALSE)  # Sample names
samples

# Define a function to load Seurat objects
load_seurat <- function(dir) {
  counts <- Read10X(dir)  # Read the 10X count matrix
  project <- tail(unlist(strsplit(dir, "/")), 1)  # Extract the project name
  return(CreateSeuratObject(counts = counts, project = project,
                            min.cells = 3, min.features = 200))  # Create the Seurat object
}

# Apply the Seurat loading function to all samples
seurat_object_list <- sapply(soupx_sample_dirs, load_seurat)

#-------------------------------------------------------------------------------
# Detect doublets with DoubletFinder

# Define the doublet formation rate
doublet_formation_rate <- 0.054  # Doublet formation rate
print(paste0("Using doublet formation rate of ", doublet_formation_rate))

# Define the function that runs DoubletFinder
run_doubletfinder <- function(s) {
  ## Standard processing workflow
  s <- s %>% NormalizeData() %>% FindVariableFeatures() %>% ScaleData()  # Normalization and feature selection
  
  # Run TSNE clustering
  s <- RunPCA(s, features = VariableFeatures(object = s))  # PCA dimensionality reduction
  s <- FindNeighbors(s, dims = 1:12)  # Find neighbors
  s <- FindClusters(s, resolution = 0.3)  # Clustering
  s <- RunTSNE(s, dims = 1:12)  # TSNE dimensionality reduction
  
  ## Parameter sweep to determine pK (no ground-truth annotations) --------------------------------------
  sweep.res.list <- paramSweep_v3(s, PCs = 1:12, sct = FALSE)  # Parameter sweep
  sweep.stats <- summarizeSweep(sweep.res.list, GT = FALSE)  # Summarize sweep results
  bcmvn <- find.pK(sweep.stats)  # Determine the optimal pK
  max_index <- which.max(bcmvn$BCmetric)  # Find the index of the maximum BC value
  optimal_pK <- as.numeric(as.character(bcmvn[max_index, "pK"]))  # Optimal pK
  
  ## Compute the homotypic doublet proportion ----------------------------------------------
  annotations <- s@meta.data$seurat_clusters  # Get clustering results
  homotypic.prop <- modelHomotypic(annotations)  # Estimate the homotypic doublet proportion
  nExp_poi <- round(doublet_formation_rate*nrow(s@meta.data))  # Expected number of doublets
  nExp_poi.adj <- round(nExp_poi*(1-homotypic.prop))  # Adjusted number of doublets
  print(s)
  
  ## Run DoubletFinder with different classification stringencies ------------------------------
  s <- doubletFinder_v3(s, PCs = 1:12, pN = 0.25, pK = optimal_pK,
                        nExp = nExp_poi, reuse.pANN = FALSE, sct = FALSE)  # Run doublet detection
  
  ## Rename the classification column
  colnames(s@meta.data)[ grep("DF.classifications*", colnames(s@meta.data)) ] <- "DF.classifications"
  print(table(s[["DF.classifications"]]))  # Print doublet classification results
  
  return(s)
}

# Apply the DoubletFinder function to all samples
seurat_object_list <- mclapply(seurat_object_list, run_doubletfinder,
                               mc.cores = 12)

#-------------------------------------------------------------------------------
# Merge all Seurat objects

# Merge objects
s <- merge(seurat_object_list[[1]],
           unlist(seurat_object_list,
                  use.names = FALSE)[2:length(seurat_object_list)],
           add.cell.ids = samples,
           project = "AD_APOE")  # Merge by sample into one Seurat object
s

# Save the merged Seurat object
save(s, file = paste0(output_dir, "s_rawmerge"))

#-------------------------------------------------------------------------------
# Add metadata

# Load metadata
meta <- read.xlsx(metadata_path, sheetIndex = 3)  # Read metadata from Excel

# Extract cell barcodes and IDs
ids <- s[["orig.ident"]]

# Format metadata IDs
meta$id <- paste0("G", meta$Patient_ID)  # Generate metadata ID from patient ID
for (i in seq(nrow(meta))) {
  if (meta$Study_year[i] != 1) {
    meta$id[i] <- paste0(meta$id[i], "_y", meta$Study_year[i])  # Add study year
  }
}
meta[which(meta$id %in% c("G1241_y3", "G906_y3")),
     "id"] <- c("G1241_Y3", "G906_Y3")  # Correct the format of specific IDs
meta <- relocate(meta, id)  # Reorder columns

# Select metadata columns of interest
meta <- meta[,c("id", "Age", "Sex", "Diagnosis",
                "APOE_genotype", "Used_for_exp")]  # Extract columns of interest
names(meta) <- c("id", "Age", "Sex", "Diagnosis",
                 "APOE_genotype", "Experiment")  # Rename columns

# Map experiment types
meta$Experiment <- mapvalues(meta$Experiment,
                             from = c("", "N", "Y"),
                             to = c("RNA_ATAC_diffyear",
                                    "RNA",
                                    "RNA_ATAC"))  # Map experiment labels

# Add sorting days
meta$Sort_day <- c(rep(1,3), rep(2,4), rep(3,3), rep(4,7),
                   rep(5,7), rep(6,7), rep(7, 8), rep(8, 6), 3, rep(9,6))  # Add sorting days

# Remove all pANN columns
s@meta.data <- s@meta.data %>% select(-contains("pANN"))
s[["RNA_snn_res.0.3"]] <- NULL  # Remove a specific column
s[["seurat_clusters"]] <- NULL  # Remove clustering results

# Merge metadata onto cell barcodes
meta_bycell <- merge(ids, meta, all.x = TRUE,
                     by.x = "orig.ident", by.y = "id")  # Merge metadata
rownames(meta_bycell) <- rownames(ids)

# Add metadata
s <- AddMetaData(object = s,
                 metadata = meta_bycell)  # Add metadata to the Seurat object

# Set metadata factor levels
s@meta.data$Diagnosis <- factor(s@meta.data$Diagnosis,
                                levels = c("Healthy Control", "Alzheimers Disease"))  # Set disease factor
s@meta.data$Age <- factor(s@meta.data$Age,
                          levels = seq(100))  # Set age factor
s@meta.data$Sort_day <- factor(s@meta.data$Sort_day,
                               levels = seq(10))  # Set sorting-day factor

#-------------------------------------------------------------------------------
# Generate QC plots

# Compute mitochondrial gene percentage
s[["percent.mt"]] <- PercentageFeatureSet(s, pattern = "^MT-")  # Compute mitochondrial gene percentage

# Define the function that generates QC plots
run_qc <- function(qc_plot_dir) {
  # Cell count per sample
  Idents(s) <- 'orig.ident'
  cell_counts <- table(s[["orig.ident"]]) %>% as.data.frame
  myplot <- ggplot(cell_counts, aes(x = Var1, y = Freq, fill = Var1)) +
    geom_bar(stat="identity") +  # Draw bar chart
    theme_Publication_blank() +
    theme(legend.position = "none",
          axis.text.x = element_text(size = 8, angle = 90, hjust = 1, vjust = 0.5)) +
    scale_y_continuous(expand = c(0,0)) +
    labs(x = "Sample ID",
         y = "Number of Doublets",
         title = "Number of Cells per Sample ID")  # Set plot title and axis labels
  set_panel_size(myplot, file=paste0(qc_plot_dir, "nCells_ID.pdf"),
                 width=unit(8, "in"), height=unit(4, "in"))  # Save plot to PDF
  
  ...
  # (other QC plot sections in the code omitted)
}

# Run QC analysis
run_qc(prefiltering_qc_plot_dir)

#-------------------------------------------------------------------------------
# Filter and rerun QC analysis

# Filter single cells
s <- subset(s, subset = DF.classifications == "Singlet")  # Filter doublets
print("Before removing high mitochondrial content cells...")
s
# Remove cells with a high mitochondrial gene percentage
s <- subset(s, subset = percent.mt < 10)  # Set the mitochondrial gene threshold
print("After removing high mitochondrial content cells...")
s

# Rerun QC analysis
run_qc(postfiltering_qc_plot_dir)

#-------------------------------------------------------------------------------
# Run dimensionality reduction analysis

# Generate PCA showing batch effects
s <- NormalizeData(s,
                   normalization.method = "LogNormalize",
                   scale.factor = 10000)  # Normalize the data
s <- FindVariableFeatures(s,
                          selection.method = "vst",
                          nfeatures = 2000)  # Find variable genes
s <- ScaleData(s)  # Scale the data
s <- RunPCA(object = s)  # PCA dimensionality reduction

# Cluster cells
s <- FindNeighbors(s, dims = 1:12)  # Find neighbors
s <- FindClusters(s, resolution = 0.3)  # Clustering
s <- RunUMAP(s, dims = 1:12)  # UMAP dimensionality reduction

# ...
# (PCA and UMAP plotting sections omitted)

# Export the Seurat object
save(s, file = paste0(output_dir, "s_qced"))
