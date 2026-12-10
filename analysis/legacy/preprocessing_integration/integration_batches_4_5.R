# Load required packages
library(Seurat)
library(ggplot2)
library(Matrix)
library(dplyr)
library(ggplot2)

#Automatic cell type annotation tool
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

library(svglite)


# Batch 4: 14 individuals
data_dir_part1 <- c("/root/database2/result1/105/934/SRR29319934/outs/filtered_feature_bc_matrix",
              "/root/database2/result1/105/933/SRR29319933/outs/filtered_feature_bc_matrix",
              
              "/root/database2/result1/105/851/SRR29319851/outs/filtered_feature_bc_matrix",
              "/root/database2/result1/105/850/SRR29319850/outs/filtered_feature_bc_matrix",
              
              "/root/database2/result1/105/770/SRR29319770/outs/filtered_feature_bc_matrix",
              "/root/database2/result1/105/769/SRR29319769/outs/filtered_feature_bc_matrix",
              
              "/root/database2/result1/105/843/SRR29319843/outs/filtered_feature_bc_matrix",
              "/root/database2/result1/105/842/SRR29319842/outs/filtered_feature_bc_matrix",
              
              "/root/database2/result1/105/831/SRR29319831/outs/filtered_feature_bc_matrix",
              "/root/database2/result1/105/830/SRR29319830/outs/filtered_feature_bc_matrix",
              
              "/root/database2/result1/109/14/SRR21728214/outs/filtered_feature_bc_matrix",
              
              "/root/database2/result1/109/13/SRR21728213/outs/filtered_feature_bc_matrix",
              
              "/root/database2/result1/109/94/SRR21728294/outs/filtered_feature_bc_matrix",
              
              "/root/database2/result1/109/93/SRR21728293/outs/filtered_feature_bc_matrix",
              
              "/root/database2/result1/109/92/SRR21728292/outs/filtered_feature_bc_matrix",
              
              "/root/database2/result1/109/91/SRR21728291/outs/filtered_feature_bc_matrix",
              
              "/root/database2/result1/111/29/SRR25445829/outs/filtered_feature_bc_matrix",
              
              "/root/database2/result1/111/30/SRR25445830/outs/filtered_feature_bc_matrix"
)

# Batch 5: 24 individuals ___ suspect too many rows caused the read to fail???
data_dir_part2 <- c("/root/database2/result1/110/53/SRR23698453/outs/filtered_feature_bc_matrix",
                    "/root/database2/result1/110/52/SRR23698452/outs/filtered_feature_bc_matrix",
                    "/root/database2/result1/110/69/SRR23698369/outs/filtered_feature_bc_matrix",
                    "/root/database2/result1/110/68/SRR23698368/outs/filtered_feature_bc_matrix",
                    "/root/database2/result1/110/67/SRR23698367/outs/filtered_feature_bc_matrix",
                    
                    "/root/database2/result1/110/63/SRR23698363/outs/filtered_feature_bc_matrix",
                    "/root/database2/result1/110/62/SRR23698362/outs/filtered_feature_bc_matrix",
                    "/root/database2/result1/110/61/SRR23698361/outs/filtered_feature_bc_matrix",
                    "/root/database2/result1/110/60/SRR23698360/outs/filtered_feature_bc_matrix",
                    "/root/database2/result1/110/59/SRR23698359/outs/filtered_feature_bc_matrix",
                    
                    "/root/database2/result1/110/58/SRR23698358/outs/filtered_feature_bc_matrix",
                    "/root/database2/result1/110/51/SRR23698351/outs/filtered_feature_bc_matrix",
                    "/root/database2/result1/110/50/SRR23698350/outs/filtered_feature_bc_matrix",
                    "/root/database2/result1/110/49/SRR23698349/outs/filtered_feature_bc_matrix",
                    "/root/database2/result1/110/48/SRR23698348/outs/filtered_feature_bc_matrix",
                    
                    "/root/database2/result1/110/47/SRR23698347/outs/filtered_feature_bc_matrix",
                    "/root/database2/result1/110/46/SRR23698346/outs/filtered_feature_bc_matrix",
                    "/root/database2/result1/110/81/SRR23698281/outs/filtered_feature_bc_matrix",
                    "/root/database2/result1/110/80/SRR23698280/outs/filtered_feature_bc_matrix",
                    "/root/database2/result1/110/79/SRR23698279/outs/filtered_feature_bc_matrix",
                    
                    "/root/database2/result1/110/269/SRR23698269/outs/filtered_feature_bc_matrix",
                    "/root/database2/result1/110/267/SRR23698267/outs/filtered_feature_bc_matrix"
)


data_dir_part3 <- c(
  "/root/database2/result1/110/263/SRR23698263/outs/filtered_feature_bc_matrix",
  "/root/database2/result1/110/262/SRR23698262/outs/filtered_feature_bc_matrix",
  
  "/root/database2/result1/110/260/SRR23698260/outs/filtered_feature_bc_matrix",
  "/root/database2/result1/110/259/SRR23698259/outs/filtered_feature_bc_matrix",
  "/root/database2/result1/110/5802/SRR23698258/outs/filtered_feature_bc_matrix",
  "/root/database2/result1/110/27/SRR23698427/outs/filtered_feature_bc_matrix",
  
  "/root/database2/result1/110/26/SRR23698426/outs/filtered_feature_bc_matrix",
  "/root/database2/result1/110/425/SRR23698425/outs/filtered_feature_bc_matrix",
  "/root/database2/result1/110/212/SRR23698212/outs/filtered_feature_bc_matrix",
  "/root/database2/result1/110/207/SRR23698207/outs/filtered_feature_bc_matrix",
  "/root/database2/result1/110/237/SRR23698237/outs/filtered_feature_bc_matrix",
  
  "/root/database2/result1/110/231/SRR23698231/outs/filtered_feature_bc_matrix",
  "/root/database2/result1/110/230/SRR23698230/outs/filtered_feature_bc_matrix",
  "/root/database2/result1/110/342/SRR23698342/outs/filtered_feature_bc_matrix",
  "/root/database2/result1/110/340/SRR23698340/outs/filtered_feature_bc_matrix",
  "/root/database2/result1/110/335/SRR23698335/outs/filtered_feature_bc_matrix",
  
  "/root/database2/result1/110/325/SRR23698325/outs/filtered_feature_bc_matrix",
  "/root/database2/result1/110/319/SRR23698319/outs/filtered_feature_bc_matrix",
  "/root/database2/result1/110/318/SRR23698318/outs/filtered_feature_bc_matrix",
  "/root/database2/result1/110/316/SRR23698316/outs/filtered_feature_bc_matrix",
  "/root/database2/result1/110/303/SRR23698303/outs/filtered_feature_bc_matrix"
)
data_dir <- c(data_dir_part1, data_dir_part2, data_dir_part3)

# Batch 4 integration   (trial)
sample_names <- c("SRR29319934","SRR29319933","SRR29319851","SRR29319850","SRR29319770","SRR29319769","SRR29319843","SRR29319842",
                  "SRR29319831","SRR29319830","SRR21728214","SRR21728213","SRR21728294","SRR21728293","SRR21728292","SRR21728291",
                  "SRR25445829","SRR25445830","SRR23698453","SRR23698452","SRR23698369","SRR23698368","SRR23698367","SRR23698363",
                  "SRR23698362","SRR23698361","SRR23698360","SRR23698359","SRR23698358","SRR23698351","SRR23698350","SRR23698349",
                  "SRR23698348","SRR23698347","SRR23698346","SRR23698281","SRR23698280","SRR23698279","SRR23698269","SRR23698267",
                  "SRR23698263","SRR23698262","SRR23698260","SRR23698259","SRR23698258","SRR23698427","SRR23698426","SRR23698425",
                  "SRR23698212","SRR23698207","SRR23698237","SRR23698231","SRR23698230","SRR23698342","SRR23698340","SRR23698335",
                  "SRR23698325","SRR23698319","SRR23698318","SRR23698316","SRR23698303"
)

#    
personid <- c("105_934","105_934","105_851","105_851","105_770","105_770","105_843","105_843","105_831","105_831",
              "109_14","109_13","109_94","109_93","109_92","109_91","111_29","111_30","110_454","110_454",
              "110_369","110_369","110_369","110_363","110_363","110_363","110_360","110_360","110_360","110_351",
              "110_351","110_351","110_348","110_348","110_348","110_281","110_281","110_281","110_269","110_269",
              "110_263","110_263","110_260","110_260","110_260","110_427","110_427","110_427","110_212","110_207",
              "110_237","110_231","110_230","110_342","110_340","110_335","110_325","110_319","110_318","110_316",
              "110_303"
)

# 
exp_names <- c("105","105","105","105","105","105","105","105","105","105",
               "109","109","109","109","109","109","111","111","110","110",
               "110","110","110","110","110","110","110","110","110","110",
               "110","110","110","110","110","110","110","110","110","110",
               "110","110","110","110","110","110","110","110","110","110",
               "110","110","110","110","110","110","110","110","110","110",
               "110"
)

# 
age <- c("40","40","42","42","39","39","37","37","40","40",
         "50","50","50","50","50","50","15","15","66","66",
         "79","79","79","82","82","82","63","63","63","68",
         "68","68","83","83","83","57","57","57","69","69",
         "87","87","83","83","83","87","87","87","82","83",
         "57","87","83","79","82","83","57","87","83","74",
         "87"
)

# 
gender <- c("M","M","M","M","F","F","M","M","M","M",
            "M","M","M","M","F","F","None","None","M","M",
            "M","M","M","M","M","M","F","F","F","F",
            "F","F","F","F","F","F","F","F","M","M",
            "M","M","F","F","F","M","M","M","M","M",
            "F","M","F","M","M","M","F","M","F","F",
            "M"
)

#  
agegroup <- c("2","2","2","2","2","2","2","2","2","2",
              "3","3","3","3","3","3","1","1","4","4",
              "5","5","5","5","5","5","4","4","4","4",
              "4","4","4","4","4","3","3","3","4","4",
              "5","5","5","5","5","5","5","5","5","5",
              "3","5","5","5","5","5","3","5","5","4",
              "5"
)


###############################################################################################################
# 3. Import data and create Seurat objects while keeping sample identifiers
# Create an empty list to store the Seurat object of each sample
scRNAlist <- list()

#Create objects in a loop
for (i in 1:length(data_dir)) {
  counts <- Read10X(data.dir = data_dir[i])    #Read everything in 10X format
  #Create an empty list, create objects in it one by one, and apply some filtering
  scRNAlist[[i]] <- CreateSeuratObject(counts = counts, min.cells = 3, min.features = 1)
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
    
    # Determine the number of effective PCs: compute the standard deviation of each PC and count those with standard deviation > 1
    pca_stdev <- scRNAlist[[i]]@reductions$pca@stdev
    num_effective_pcs <- sum(pca_stdev > 1)  # Number of PCs with standard deviation > 1
    
    # If fewer than 10 effective PCs, set the actual number of PCs accordingly
    num_pcs_to_use <- min(num_effective_pcs, 10)
    
    # Make sure UMAP uses at least 2 PCs -- is it even possible to have fewer than 2 PCs???
    num_pcs_to_use <- max(num_pcs_to_use, 2)
    
    # Adjust the dimensions used in FindNeighbors and UMAP according to the number of effective PCs
    scRNAlist[[i]] <- FindNeighbors(scRNAlist[[i]], dims = 1:num_pcs_to_use)
    scRNAlist[[i]] <- FindClusters(scRNAlist[[i]], resolution = 0.4)
    
    # Run UMAP dimensionality reduction for visualization, to help inspect clustering and doublet detection results
    scRNAlist[[i]] <- RunUMAP(scRNAlist[[i]], dims = 1:num_pcs_to_use)
    
    # Step 1: Select the optimal pK value by scanning multiple pK parameters to compute doublet detection metrics under different conditions
    sweep.res.list <- paramSweep(scRNAlist[[i]], PCs = 1:num_pcs_to_use, sct = FALSE)
    
    # Use summarizeSweep to summarize the sweep results and obtain doublet detection statistics for different pK values
    sweep.stats <- summarizeSweep(sweep.res.list, GT = FALSE)
    
    # Select the pK value with the maximum BCmetric from the sweep statistics as the optimal pK
    bcmvn <- find.pK(sweep.stats)    #A NULL display is normal
    pk_optimal <- as.numeric(bcmvn[which.max(bcmvn$BCmetric), "pK"])  
    
    # Step 2: Estimate the number of doublets, computing the expected number of doublets in the sample from the expected doublet rate  
    nExp_poi <- round(doublet_rate * ncol(scRNAlist[[i]]))
    
    # Step 3: Identify doublets with DoubletFinder, based on pN and the optimal pK
    scRNAlist[[i]] <- doubletFinder(    
      scRNAlist[[i]], PCs = 1:num_pcs_to_use, pN = 0.25, pK = pk_optimal, 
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





# For cells of batches 4 and 5, select the large clusters for dedicated re-clustering

# Extract cells of cluster 0
cluster_0_cells <- WhichCells(seurat_obj, idents = 0)
cluster_0_subset <- subset(seurat_obj, cells = cluster_0_cells)

# High-resolution clustering
cluster_0_subset <- FindNeighbors(cluster_0_subset, dims = 1:10)
cluster_0_subset <- FindClusters(cluster_0_subset, resolution = 1.0)

# Differential expression analysis
markers_cluster_0 <- FindAllMarkers(cluster_0_subset, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25)

# Check the differential gene results
head(markers_cluster_0)

# Visualize the subclusters
cluster_0_subset <- RunUMAP(cluster_0_subset, dims = 1:10)
DimPlot(cluster_0_subset, group.by = "seurat_clusters",label = TRUE, pt.size = 0.5)



#######################################
# Keep clusters with more than 500 cells

# Count the cells in each cluster
cluster_counts <- table(Idents(seurat_obj))

# Keep clusters with 500 or more cells
large_clusters <- names(cluster_counts[cluster_counts >= 500])

# Filter small clusters out of the Seurat object
seurat_obj_filtered <- subset(seurat_obj, idents = large_clusters)

DimPlot(seurat_obj_filtered, reduction = "umap", group.by = "batch")

DimPlot(seurat_obj_filtered, reduction = "umap", group.by = "seurat_clusters",label = TRUE, pt.size = 0.5)



# Compute neighbor relationships between cells based on the Harmony low-dimensional embedding
seurat_obj_filtered <- FindNeighbors(seurat_obj_filtered, reduction = "harmony", dims = 1:10, k.param = 200)
# Function: reduce the PCs to 10 and set the number of neighbors to 50

# Cluster the cells
seurat_obj_filtered <- FindClusters(seurat_obj_filtered, resolution = 5)
# Function: assign cells to different clusters by similarity (resolution controls clustering granularity)

# Run UMAP visualization based on the neighbors computed above
#seurat_obj <- RunUMAP(seurat_obj, reduction = "harmony", dims = 1:10)

seurat_obj_filtered <- RunUMAP(seurat_obj_filtered, reduction = "harmony", dims = 1:10, min.dist = 0.9, spread = 1.8)


table(Idents(seurat_obj_filtered))

cluster_markers <- FindAllMarkers(seurat_obj_filtered, only.pos = FALSE , min.pct = 0.2, logfc.threshold = 0.40)

# Write the cluster_markers results to a CSV file
write.csv(cluster_markers, file = "/root/union/photo/cluster_markers45filtered.csv", row.names = FALSE)

saveRDS(seurat_obj_filtered, file = "/root/union/newnewfilteredseurat_objfor45.rds")


# Compute neighbor relationships between cells based on the Harmony low-dimensional embedding
seurat_obj <- FindNeighbors(seurat_obj, reduction = "harmony", dims = 1:10, k.param = 25)
# Function: reduce the PCs to 10 and set the number of neighbors to 50

# Cluster the cells
seurat_obj <- FindClusters(seurat_obj, resolution = 1)
# Function: assign cells to different clusters by similarity (resolution controls clustering granularity)

# Run UMAP visualization based on the neighbors computed above
#seurat_obj <- RunUMAP(seurat_obj, reduction = "harmony", dims = 1:10)

seurat_obj <- RunUMAP(seurat_obj, reduction = "harmony", dims = 1:10, min.dist = 0.9, spread = 1.8)
# Function: rerun UMAP using the first 10 PCs



# Visualization -- try again after upgrading ggplot2
# Function: generate a UMAP plot colored by batch to assess integration. Ideally there should be no obvious separation between batch labels. DimPlot(seurat_obj2, reduction = "umap", group.by = "batch")
DimPlot(seurat_obj, reduction = "umap", group.by = "celltype1")

DimPlot(seurat_obj, reduction = "umap", group.by = "batch")

# Function: generate a UMAP plot colored by clustering result (seurat_clusters) to view the distribution of cell types. Ideally different cell types separate naturally.
# I also want cells colored by sample of origin, to judge whether integration succeeded
DimPlot(seurat_obj, reduction = "umap", group.by = "seurat_clusters",label = TRUE, pt.size = 0.5)









