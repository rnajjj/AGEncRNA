#################################################################################################################################
# Integrate 20 individuals first, then integrate five sets of 20 into 100

# Load required packages
library(Seurat)
library(ggplot2)
library(Matrix)
library(dplyr)

#Automatic cell type annotation tool
library(SingleR)
library(celldex)

#Annotate gene types, labeling non-coding RNAs
library(biomaRt)
#Remove doublets
library(DoubletFinder)

library(progressr)


###########################################################################################################################
###########################################################################################################################
###########################################################################################################################
#Part 1. Import data and quality control

###########################################################################################################################
# 1. Read data
#   Set folders
# Batch 1: 21 individuals
data_dir <- c("/root/database2/result1/2/09/SRR13911909/outs/filtered_feature_bc_matrix",
              "/root/database2/result1/2/10/SRR13911910/outs/filtered_feature_bc_matrix",
              
              "/root/database2/result1/21/32/SRR28637332/outs/filtered_feature_bc_matrix",
              "/root/database2/result1/21/38/SRR28637338/outs/filtered_feature_bc_matrix",
              
              "/root/database2/result1/23/06/SRR29761106/outs/filtered_feature_bc_matrix",
              "/root/database2/result1/23/05/SRR29761105/outs/filtered_feature_bc_matrix",
              "/root/database2/result1/23/81/SRR29761081/outs/filtered_feature_bc_matrix",
              
              "/root/database2/result1/24/35/SRR28353035/outs/filtered_feature_bc_matrix",
              "/root/database2/result1/24/39/SRR28353039/outs/filtered_feature_bc_matrix",
              
              "/root/database2/result1/26/34/SRR24783234/outs/filtered_feature_bc_matrix",
              "/root/database2/result1/26/32/SRR24783232/outs/filtered_feature_bc_matrix",
              "/root/database2/result1/26/31/SRR24783231/outs/filtered_feature_bc_matrix",
              "/root/database2/result1/26/28/SRR24783228/outs/filtered_feature_bc_matrix",
              
              "/root/database2/result1/27/08/SRR27227508/outs/filtered_feature_bc_matrix",
              "/root/database2/result1/27/04/SRR27227504/outs/filtered_feature_bc_matrix",
              
              "/root/database2/result1/28/94/SRR26157794/outs/filtered_feature_bc_matrix",
              "/root/database2/result1/28/66/SRR26157766/outs/filtered_feature_bc_matrix",
              
              "/root/database2/result1/34/29/SRR26274129/outs/filtered_feature_bc_matrix",
              "/root/database2/result1/34/28/SRR26274128/outs/filtered_feature_bc_matrix",
            
              "/root/database2/result1/35/29/SRR25445829/outs/filtered_feature_bc_matrix",
              "/root/database2/result1/35/30/SRR25445830/outs/filtered_feature_bc_matrix"
)

###########################################################################################################################
#   Read data
# 2. Define sample names to label each sample; for convenience in later analysis, name the multiple samples of one individual here
# Dataset ID; head(sample_names) shows whether the renaming succeeded
#Delete cells of specific clusters -- the invert = TRUE argument keeps all cells except the specified clusters
sample_names <- c("SRR13911909","SRR13911910","SRR28637332","SRR28637338","SRR29761106","SRR29761105","SRR29761081",
                  "SRR28353035","SRR28353039","SRR24783234","SRR24783232","SRR24783231","SRR24783228","SRR27227508",
                  "SRR27227504","SRR26157794","SRR26157766","SRR26274129","SRR26274128","SRR25445829","SRR25445830"
                  )

exp_names <- c("2","2","21","21","23",
               "23","23","24","24","26",
               "26","26","26","27","27",
               "28","28","34","34","35","35")

age <- c("67","73","73","77","70",
         "67","76","17","12","69",
         "70","65","80","24","24",
         "53","49","55","48","15","15")

gender <- c("F","F","M","F","F",
            "M","F","F","M","M",
            "M","F","F","M","M",
            "F","F","F","M","None","None")


###############################################################################################################
# 3. Import data and create Seurat objects while keeping sample identifiers
# Create an empty list to store the Seurat object of each sample
scRNAlist <- list()

#Create objects in a loop
for (i in 1:length(data_dir)) {
  counts <- Read10X(data.dir = data_dir[i])    #Read everything in 10X format
  #Create an empty list, create objects in it one by one, and apply some filtering
  scRNAlist[[i]] <- CreateSeuratObject(counts = counts, min.cells = 3, min.features = 200)
  # Add the sample identifier to metadata
  scRNAlist[[i]]$sample_names <- sample_names[i]
  scRNAlist[[i]]$exp_names <- exp_names[i]  # Add sample information for subsequent batch-effect correction
  scRNAlist[[i]]$age <- age[i]
  scRNAlist[[i]]$gender <- gender[i]
  
  # Compute mitochondrial gene percentage
  scRNAlist[[i]][["percent.mt"]] <- PercentageFeatureSet(scRNAlist[[i]], pattern = "^MT-")
  
  # Filter by mitochondrial percentage of 20%
  scRNAlist[[i]] <- subset(scRNAlist[[i]], subset = percent.mt < 20)
}

################################################################################################################
# 4. Check each object in the list one by one and add quality control steps, paying special attention to non-coding RNAs

# Generate quality control plots
VlnPlot(scRNAlist[[1]], features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3)



#####################################################################################################################################
# 5. Filter doublets using DoubletFinder

# Enable the progress bar
handlers(global = TRUE)
# Create a list to store the filtered data
scRNAlist_filtered <- list()

# Doublet filtering step
# Use the progressr package to add a progress bar for monitoring loop progress

with_progress({
  # Create a progressor
  p <- progressor(steps = length(scRNAlist))
  
  # Start the doublet filtering step, processing each sample
  for (i in 1:length(scRNAlist)) {
    # Set the expected doublet rate, usually 7.5%
    doublet_rate <- 0.075  
    
    # Normalize the data using NormalizeData 
    scRNAlist[[i]] <- NormalizeData(scRNAlist[[i]])
    
    # Find highly variable genes in the sample to better capture the main information in later steps
    scRNAlist[[i]] <- FindVariableFeatures(scRNAlist[[i]])
    
    # Scale the data so that expression levels of all genes are on the same scale
    scRNAlist[[i]] <- ScaleData(scRNAlist[[i]])
    
    # Reduce dimensionality with principal component analysis (PCA) to extract the main variation 
    scRNAlist[[i]] <- RunPCA(scRNAlist[[i]])
    
    # Build the nearest-neighbor graph (FindNeighbors) and perform clustering (FindClusters) to assign a cluster label to each cell
    scRNAlist[[i]] <- FindNeighbors(scRNAlist[[i]], dims = 1:10)
    scRNAlist[[i]] <- FindClusters(scRNAlist[[i]], resolution = 0.4)
    
    # Run UMAP dimensionality reduction for visualization, to help inspect clustering and doublet detection results
    scRNAlist[[i]] <- RunUMAP(scRNAlist[[i]], dims = 1:10)
    
    # Step 1: Select the optimal pK value by scanning multiple pK parameters to compute doublet detection metrics under different conditions
    # Use paramSweep to run the pK parameter sweep and generate the parameter list sweep.res.list   
    sweep.res.list <- paramSweep(scRNAlist[[i]], PCs = 1:10, sct = FALSE)
    
    # Use summarizeSweep to summarize the sweep results and obtain doublet detection statistics for different pK values
    sweep.stats <- summarizeSweep(sweep.res.list, GT = FALSE)
    
    # Select the pK value with the maximum BCmetric from the sweep statistics as the optimal pK
    bcmvn <- find.pK(sweep.stats)    #A NULL display is normal
    pk_optimal <- as.numeric(bcmvn[which.max(bcmvn$BCmetric), "pK"])  
    # Step 2: Estimate the number of doublets, computing the expected number of doublets in the sample from the expected doublet rate  
    nExp_poi <- round(doublet_rate * ncol(scRNAlist[[i]]))
    
    # Step 3: Identify doublets with DoubletFinder, based on pN and the optimal pK #Calling doubletfinder generates "DF.classifications_" in meta.data
    scRNAlist[[i]] <- doubletFinder(    
      scRNAlist[[i]], PCs = 1:10, pN = 0.25, pK = pk_optimal, 
      nExp = nExp_poi, reuse.pANN = FALSE, sct = FALSE
    )

    # Get the name of the generated doublet classification column, usually starting with "DF.classifications_" and containing the specific pK and nExp parameter information
    classification_column <- colnames(scRNAlist[[i]]@meta.data)[grepl("DF.classifications_", colnames(scRNAlist[[i]]@meta.data))]

    # Print the doublet classification column name to confirm that each sample got its classification information correctly
    print(paste("DoubletFinder classification column for sample", i, ":", classification_column))
    
    # Use FetchData to get the column data and convert it to a vector -- to keep the format consistent
    scRNAlist[[i]]@meta.data$class_col <- as.vector(FetchData(scRNAlist[[i]], vars = classification_column)[,1])
    
    # Step 4: Keep non-doublets (i.e. "Singlet"), using subset to retain only cells labeled Singlet
    # Filter using the new column,
    scRNAlist_filtered[[i]] <- subset(scRNAlist[[i]], subset = class_col == "Singlet")
    
    # Update the progress bar to mark the current sample as processed
    p()
  }
})

##########################################################################################
# Debugging without a progress bar
# Start the doublet filtering step, processing each sample
for (i in 1:length(scRNAlist)) {
  # Set the expected doublet rate, usually 7.5% (adjust according to experimental data), used later to estimate the expected number of doublets
  doublet_rate <- 0.075  
  
  # Normalize the data using NormalizeData scRNAlist[[1]] <- NormalizeData(scRNAlist[[1]])
  scRNAlist[[i]] <- NormalizeData(scRNAlist[[i]])
  
  # Find highly variable genes in the sample to better capture the main information in later steps scRNAlist[[1]] <- FindVariableFeatures(scRNAlist[[1]])
  scRNAlist[[i]] <- FindVariableFeatures(scRNAlist[[i]])
  
  # Scale the data so that expression levels of all genes are on the same scale  scRNAlist[[1]] <- ScaleData(scRNAlist[[1]])
  scRNAlist[[i]] <- ScaleData(scRNAlist[[i]])
  
  # Reduce dimensionality with principal component analysis (PCA) to extract the main variation  scRNAlist[[1]] <- RunPCA(scRNAlist[[1]])
  scRNAlist[[i]] <- RunPCA(scRNAlist[[i]])
  
  # Build the nearest-neighbor graph (FindNeighbors) and perform clustering (FindClusters) to assign a cluster label to each cell
  # scRNAlist[[1]] <- FindNeighbors(scRNAlist[[1]], dims = 1:10)  scRNAlist[[1]] <- FindClusters(scRNAlist[[1]], resolution = 0.4)
  scRNAlist[[i]] <- FindNeighbors(scRNAlist[[i]], dims = 1:10)
  scRNAlist[[i]] <- FindClusters(scRNAlist[[i]], resolution = 0.4)
  
  # Run UMAP dimensionality reduction for visualization, to help inspect clustering and doublet detection results  scRNAlist[[1]] <- RunUMAP(scRNAlist[[1]], dims = 1:10)
  scRNAlist[[i]] <- RunUMAP(scRNAlist[[i]], dims = 1:10)
  
  # Step 1: Select the optimal pK value by scanning multiple pK parameters to compute doublet detection metrics under different conditions
  # Use paramSweep to run the pK parameter sweep and generate the parameter list sweep.res.list   sweep.res.list <- paramSweep(scRNAlist[[1]], PCs = 1:10, sct = FALSE)
  sweep.res.list <- paramSweep(scRNAlist[[i]], PCs = 1:10, sct = FALSE)
  
  # Use summarizeSweep to summarize the sweep results and obtain doublet detection statistics for different pK values sweep.stats <- summarizeSweep(sweep.res.list, GT = FALSE)
  sweep.stats <- summarizeSweep(sweep.res.list, GT = FALSE)
  
  # Select the pK value with the maximum BCmetric from the sweep statistics as the optimal pK
  bcmvn <- find.pK(sweep.stats)    #A NULL display is normal
  pk_optimal <- as.numeric(bcmvn[which.max(bcmvn$BCmetric), "pK"])  # Extract the optimal pK value
  
  # Step 2: Estimate the number of doublets, computing the expected number of doublets in the sample from the expected doublet rate  nExp_poi <- round(doublet_rate * ncol(scRNAlist[[1]]))
  nExp_poi <- round(doublet_rate * ncol(scRNAlist[[i]]))
  
  # Step 3: Identify doublets with DoubletFinder, based on pN and the optimal pK
  scRNAlist[[i]] <- doubletFinder(    #Calling doubletfinder generates "DF.classifications_" in meta.data
    scRNAlist[[i]], PCs = 1:10, pN = 0.25, pK = pk_optimal, 
    nExp = nExp_poi, reuse.pANN = FALSE, sct = FALSE
  )
  
#  scRNAlist[[1]] <- doubletFinder(    #Calling doubletfinder generates "DF.classifications_" in meta.data
#    scRNAlist[[1]], PCs = 1:10, pN = 0.25, pK = pk_optimal, 
#    nExp = nExp_poi, reuse.pANN = FALSE, sct = FALSE
#  )
  
  # Get the name of the generated doublet classification column, usually starting with "DF.classifications_" and containing the specific pK and nExp parameter information
  classification_column <- colnames(scRNAlist[[i]]@meta.data)[grepl("DF.classifications_", colnames(scRNAlist[[i]]@meta.data))]
 
  # classification_column <- colnames(scRNAlist[[1]]@meta.data)[grepl("DF.classifications_", colnames(scRNAlist[[1]]@meta.data))]  
  # Print the doublet classification column name to confirm that each sample got its classification information correctly
  print(paste("DoubletFinder classification column for sample", i, ":", classification_column))
  # print(paste("DoubletFinder classification column for sample", 1, ":", classification_column))
  
  # Use FetchData to get the column data and convert it to a vector -- to keep the format consistent
  scRNAlist[[i]]@meta.data$class_col <- as.vector(FetchData(scRNAlist[[i]], vars = classification_column)[,1])
  
  # Step 4: Keep non-doublets (i.e. "Singlet"), using subset to retain only cells labeled Singlet
  # Filter using the new column,
  scRNAlist_filtered[[i]] <- subset(scRNAlist[[i]], subset = class_col == "Singlet")

}
# Notes:
# - doublet_rate is the preset doublet rate; it affects the calculation of nExp
# - pk_optimal is the optimal pK selected from the pK sweep
# - doubletFinder_v3 labels doublets and classifies cells based on the pANN score

# Visualize the filtered UMAP to check doublet removal -- better placed after the loop finishes
DimPlot(scRNAlist_filtered[[1]], reduction = "umap", group.by = "sample_names") +
  ggtitle(paste("UMAP after doublet filtering for sample", sample_names[1]))


########################################################################################################################################
# Single-run validated cell workflow
# Set the expected doublet rate
doublet_rate <- 0.075  # Assume a doublet rate of 7.5%

# Select the first sample for debugging
sample_index <- 1  # Use the first sample, scRNAlist[[1]]

# Data normalization and feature selection
scRNAlist[[sample_index]] <- NormalizeData(scRNAlist[[sample_index]])
scRNAlist[[sample_index]] <- FindVariableFeatures(scRNAlist[[sample_index]])
scRNAlist[[sample_index]] <- ScaleData(scRNAlist[[sample_index]])

# Dimensionality reduction - PCA
scRNAlist[[sample_index]] <- RunPCA(scRNAlist[[sample_index]])

# Find nearest-neighbor cells and perform clustering
scRNAlist[[sample_index]] <- FindNeighbors(scRNAlist[[sample_index]], dims = 1:10)
scRNAlist[[sample_index]] <- FindClusters(scRNAlist[[sample_index]], resolution = 0.4)

# Run UMAP visualization
scRNAlist[[sample_index]] <- RunUMAP(scRNAlist[[sample_index]], dims = 1:10)

# Step 1: Select the optimal pK value
# Scan multiple pK parameters to determine the best value
sweep.res.list <- paramSweep(scRNAlist[[sample_index]], PCs = 1:10, sct = FALSE)
sweep.stats <- summarizeSweep(sweep.res.list, GT = FALSE)
bcmvn <- find.pK(sweep.stats)

# Select the best pK from the BCmetric (i.e. the maximum BCmetric)
pk_optimal <- as.numeric(bcmvn[which.max(bcmvn$BCmetric), "pK"])
print(paste("Optimal pK:", pk_optimal))  # Print the optimal pK value

# Step 2: Estimate the number of doublets
# Compute the expected number of doublets from experimental design and experience
nExp_poi <- round(doublet_rate * ncol(scRNAlist[[sample_index]]))
print(paste("Expected doublets:", nExp_poi))  # Print the expected number of doublets

# Step 3: Identify doublets with DoubletFinder
# Run doublet identification and label "Singlet" or "Doublet"
scRNAlist[[sample_index]] <- doubletFinder(
  scRNAlist[[sample_index]], PCs = 1:10, pN = 0.25, pK = pk_optimal, 
  nExp = nExp_poi, reuse.pANN = FALSE, sct = FALSE
)

# Check whether the doublet classification column was generated in metadata
head(scRNAlist[[sample_index]]@meta.data)

# Step 4: Keep non-doublets (i.e. "Singlet")
# Create a new Seurat object containing only non-doublets
scRNAlist_filtered[[sample_index]] <- subset(scRNAlist[[sample_index]], subset = DF.classifications_0.25_pK == "Singlet")

# Visualize the filtered UMAP to check doublet removal
DimPlot(scRNAlist_filtered[[sample_index]], reduction = "umap", group.by = "sample_names") +
  ggtitle(paste("UMAP after doublet filtering for sample", sample_names[sample_index]))


# Place after step 3,
# Get the name of the generated doublet classification column (usually starting with "DF.classifications_", followed by parameter information)
classification_column <- colnames(scRNAlist[[sample_index]]@meta.data)[grepl("DF.classifications_", colnames(scRNAlist[[sample_index]]@meta.data))]
print(paste("DoubletFinder classification column:", classification_column))  # Print the column name used for classification

# Visualization: plot UMAP split by Singlet and Doublet, with different colors
DimPlot(scRNAlist[[sample_index]], reduction = "umap", group.by = classification_column) +
  scale_color_manual(values = c("Singlet" = "blue", "Doublet" = "red")) +
  ggtitle(paste("UMAP showing Singlets vs Doublets for sample", sample_names[sample_index]))


# Re-check the filtered data
# Use VlnPlot to check the filtered data again to make sure the filtering worked well.
VlnPlot(scRNAlist_filtered[[1]], features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3)



###########################################################################################################################
###########################################################################################################################
###########################################################################################################################
#Part 2. Integrate the data of the 20 individuals























