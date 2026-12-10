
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

####################################################################################################################################################
# 1. Read data
# Batch 5: 24 individuals ___ suspect too many rows caused the read to fail???
data_dir_part1 <- c("/root/database2/result1/110/53/SRR23698453/outs/filtered_feature_bc_matrix",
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


data_dir_part2 <- c(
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
data_dir <- c(data_dir_part1, data_dir_part2)

# Batch 5 integration   (trial) ------
sample_names <- c("SRR23698453","SRR23698452","SRR23698369","SRR23698368","SRR23698367","SRR23698363","SRR23698362","SRR23698361","SRR23698360",
                  "SRR23698359","SRR23698358","SRR23698351","SRR23698350","SRR23698349","SRR23698348","SRR23698347","SRR23698346","SRR23698281",
                  "SRR23698280","SRR23698279","SRR23698269","SRR23698267","SRR23698263","SRR23698262","SRR23698260","SRR23698259","SRR23698258",
                  "SRR23698427","SRR23698426","SRR23698425","SRR23698212","SRR23698207","SRR23698237","SRR23698231","SRR23698230","SRR23698342",
                  "SRR23698340","SRR23698335","SRR23698325","SRR23698319","SRR23698318","SRR23698316","SRR23698303"
)
#  
personid <- c("110_454","110_454","110_369","110_369","110_369","110_363","110_363","110_363","110_360","110_360",
              "110_360","110_351","110_351","110_351","110_348","110_348","110_348","110_281","110_281","110_281",
              "110_269","110_269","110_263","110_263","110_260","110_260","110_260","110_427","110_427","110_427",
              "110_212","110_207","110_237","110_231","110_230","110_342","110_340","110_335","110_325","110_319",
              "110_318","110_316","110_303"
)
#  
exp_names <- c("110","110","110","110","110","110","110","110","110","110",
               "110","110","110","110","110","110","110","110","110","110",
               "110","110","110","110","110","110","110","110","110","110",
               "110","110","110","110","110","110","110","110","110","110",
               "110","110","110"
)
#  
age <- c("66","66","79","79","79","82","82","82","63","63",
         "63","68","68","68","83","83","83","57","57","57",
         "69","69","87","87","83","83","83","87","87","87",
         "82","83","57","87","83","79","82","83","57","87",
         "83","74","87"
)
#  
gender <- c("M","M","M","M","M","M","M","M","F","F",
            "F","F","F","F","F","F","F","F","F","F",
            "M","M","M","M","F","F","F","M","M","M",
            "M","M","F","M","F","M","M","M","F","M",
            "F","F","M"
)
# 
agegroup <- c("4","4","5","5","5","5","5","5","4","4",
              "4","4","4","4","4","4","4","3","3","3",
              "4","4","5","5","5","5","5","5","5","5",
              "5","5","3","5","5","5","5","5","3","5",
              "5","4","5"
)

###############################################################################################################
# 3. Import data and create Seurat objects while keeping sample identifiers

scRNAlist <- list()

for (i in 1:length(data_dir)) {
  
  # Print information about the sample currently being processed
  message(paste("Processing sample", i, "of", length(data_dir), "-", sample_names[i]))
  
  counts <- Read10X(data.dir = data_dir[i])
  scRNAlist[[i]] <- CreateSeuratObject(counts = counts, min.cells = 3, min.features = 1)  # Keep all genes and cells; not sure why, but the 200 filter from the original paper did not work
  
  # Add sample metadata
  scRNAlist[[i]]$sample_names <- sample_names[i]
  scRNAlist[[i]]$exp_names <- exp_names[i]
  scRNAlist[[i]]$age <- age[i]
  scRNAlist[[i]]$gender <- gender[i]
  scRNAlist[[i]]$personid <- personid[i]
  
  # Compute mitochondrial gene percentage
  scRNAlist[[i]][["percent.mt"]] <- PercentageFeatureSet(scRNAlist[[i]], pattern = "^MT-")
  
  # Keep cells with mitochondrial percentage < 10%
  scRNAlist[[i]] <- subset(scRNAlist[[i]], subset = percent.mt < 10)
}


# Filter out cells with nCount_RNA <= 0 or nFeature_RNA <= 0
for (i in seq_along(scRNAlist)) {
  scRNAlist[[i]] <- subset(scRNAlist[[i]], subset = nCount_RNA > 0 & nFeature_RNA > 0)
}

# Run SCTransform on each sample
for (i in seq_along(scRNAlist)) {
  scRNAlist[[i]] <- SCTransform(
    scRNAlist[[i]], 
    variable.features.n = 2000,  # Number of highly variable genes
    ncells = Inf,              # Use a subset of cells to avoid memory problems
    vars.to.regress = c("nCount_RNA", "nFeature_RNA", "percent.mt")  # Regress out technical factors
  )
  DefaultAssay(scRNAlist[[i]]) <- "SCT"
}

#####################################################################################################################################
# 4. Filter doublets using DoubletFinder

# Enable the progress bar
handlers(global = TRUE)
# Create a list to store the filtered data
scRNAlist_filtered <- list()

with_progress({
  # Create a progressor
  p <- progressor(steps = length(scRNAlist))
  
  # Start the doublet filtering step, processing each sample
  for (i in 1:length(scRNAlist)) {
    # Set the expected doublet rate, usually 7.5%
    doublet_rate <- 0.054  
    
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

# Run SCT normalization on all cells
for (i in names(scRNAlist_filtered)) {
  scRNAlist_filtered[[i]] <- SCTransform(scRNAlist_filtered[[i]],  # Run SCT normalization
                                         variable.features.n = 2000,  # Number of highly variable genes
                                         ncells = 10000,               # Use all cells for normalization
                                         vars.to.regress = c(        # Variables to regress out
                                           "nCount_RNA",             # Total RNA counts
                                           "nFeature_RNA",           # Number of detected genes
                                           "percent.mt"              # Mitochondrial gene percentage
                                         )
  )
  DefaultAssay(scRNAlist_filtered[[i]]) <- "SCT"  # Set the default assay to SCT
}

DefaultAssay(scRNAlist[[i]]) <- "SCT"



for (i in names(scRNAlist_filtered)) {
  DefaultAssay(scRNAlist_filtered[[i]]) <- "SCT"  # Set the default assay to SCT
}


# Prepare integration data -- select integration features
integration_features <- SelectIntegrationFeatures(object.list = scRNAlist_filtered,assay = rep("SCT", length(scRNAlist_filtered)))

scRNAlist_filtered <- PrepSCTIntegration(object.list = scRNAlist_filtered,                     # Prepare for integration
                              anchor.features = integration_features)

# Select reference datasets
reference_dataset <- which(names(scRNAlist_filtered) %in% c("SRR23698362", "SRR23698349"))  # Specify the reference datasets

# Find integration anchors
anchors <- FindIntegrationAnchors(object.list = scRNAlist_filtered,               # Find integration anchors
                                  normalization.method = "SCT",       # Use SCT normalization
                                  anchor.features = integration_features,
                                  reference = reference_dataset
)

# Integrate the data
seurat_obj <- IntegrateData(anchorset = anchors,                                # Run data integration
                   normalization.method = "SCT")










# Try batch 5 sample by sample


# 110_453
# Batch 5: 24 individuals ___ suspect too many rows caused the read to fail???
data_dir <- c("/root/database2/result1/110/53/SRR23698453/outs/filtered_feature_bc_matrix",
                    "/root/database2/result1/110/52/SRR23698452/outs/filtered_feature_bc_matrix"
)
                    
# Batch 5 integration   (trial)
sample_names <- c("SRR23698453","SRR23698452"
)

personid <- c("110_454","110_454"
)

exp_names <- c("110","110"
)

age <- c("66","66"
)

gender <- c("M","M"
)

agegroup <- c("4","4"
)


# 110_369
data_dir <- c(
                    "/root/database2/result1/110/69/SRR23698369/outs/filtered_feature_bc_matrix",
                    "/root/database2/result1/110/68/SRR23698368/outs/filtered_feature_bc_matrix",
                    "/root/database2/result1/110/67/SRR23698367/outs/filtered_feature_bc_matrix"                   
)


# Batch 5 integration   (trial)
sample_names <- c("SRR23698369","SRR23698368","SRR23698367"
)

personid <- c("110_369","110_369","110_369"
)

exp_names <- c("110","110","110"
)

age <- c("79","79","79"
)

gender <- c("M","M","M"
)

agegroup <- c("5","5","5"
)


###############################################################################################################
# 2. Import data and create Seurat objects while keeping sample identifiers
# Create an empty list to store the Seurat object of each sample
scRNAlist <- list()

#Create objects in a loop
for (i in 1:length(data_dir)) {
  counts <- Read10X(data.dir = data_dir[i])    #Read everything in 10X format
  #Create an empty list, create objects in it one by one, and apply some filtering
  scRNAlist[[i]] <- CreateSeuratObject(counts = counts, min.cells = 3, min.features = 200)  # Should this be set to 200 here? Filter afterwards instead
  # Add the sample identifier to metadata
  scRNAlist[[i]]$sample_names <- sample_names[i]
  scRNAlist[[i]]$exp_names <- exp_names[i]  # Add sample information for subsequent batch-effect correction
  scRNAlist[[i]]$age <- age[i]
  scRNAlist[[i]]$gender <- gender[i]
  
  scRNAlist[[i]]$personid <- personid[i]  #Batch 5 used this; I only remembered it then
  
  # Compute mitochondrial gene percentage
  scRNAlist[[i]][["percent.mt"]] <- PercentageFeatureSet(scRNAlist[[i]], pattern = "^MT-")
  
  # Filter by mitochondrial percentage of 20%
  scRNAlist[[i]] <- subset(scRNAlist[[i]], subset = percent.mt < 10)   # Batch 5 used 10
}

# 3. Filter doublets using DoubletFinder
# For merging batch 3, many datasets are small, so some computations fail; run them one by one in the list, and change the n_neighbors parameter if one fails
# Enable the progress bar
handlers(global = TRUE)
# Create a list to store the filtered data
scRNAlist_filtered <- list()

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

# Merge all samples -- merge the filtered samples into one Seurat object, adding identifiers to distinguish the source of each cell.
seurat_obj <- merge(
  scRNAlist_filtered[[1]],  # First sample
  y = scRNAlist_filtered[-1],  # Remaining samples
  add.cell.ids = sample_names  # Add an identifier to the cells of each sample, taken from the sample_names sample names
)

# Data preprocessing -- normalize the gene expression data, scaling expression values to relative values to remove the effect of sequencing depth.
seurat_obj <- NormalizeData(seurat_obj)

# Select highly variable genes -- identify the genes with the highest variability (highly variable genes), which usually drive the main biological differences.
seurat_obj <- FindVariableFeatures(seurat_obj, selection.method = "vst", nfeatures = 2000)

# Data scaling -- scale the data so gene expression values are on the same scale, for PCA and other downstream analyses.
seurat_obj <- ScaleData(seurat_obj)

# Principal component analysis -- run PCA on the highly variable genes to reduce dimensionality and extract the main variation.
seurat_obj <- RunPCA(seurat_obj, features = VariableFeatures(object = seurat_obj))

# Draw an Elbow plot to determine the number of PCs
ElbowPlot(seurat_obj, ndims = 50)

# Compute neighbor relationships between cells based on the PCA low-dimensional embedding                
seurat_obj <- FindNeighbors(seurat_obj, reduction = "pca", dims = 1:10, k.param = 30)
# Function: compute neighbor relationships using the first 10 PCs of PCA; k.param determines the number of nearest neighbors

# Cluster the cells
seurat_obj <- FindClusters(seurat_obj, resolution = 0.5)
# Function: assign cells to different clusters by similarity (resolution controls clustering granularity)

# Run UMAP dimensionality reduction visualization using the PCA embedding
seurat_obj <- RunUMAP(seurat_obj, reduction = "pca", dims = 1:10)

# Draw the UMAP plot
DimPlot(seurat_obj, reduction = "umap", label = TRUE, group.by = "seurat_clusters")


# Compute cluster features
cluster_markers <- FindAllMarkers(seurat_obj, only.pos = FALSE , min.pct = 0.2, logfc.threshold = 0.4)

# Write the cluster_markers results to a CSV file
write.csv(cluster_markers, file = "/root/union/photo/cluster_markers5_110_453.csv", row.names = FALSE)



# 1. Load 5 reference datasets suitable for fine-grained PBMC analysis -- only seurat needs to be changed; no need to reload
ref_monaco <- celldex::MonacoImmuneData()
ref_blueprint <- celldex::BlueprintEncodeData()
ref_human_primary <- celldex::HumanPrimaryCellAtlasData()
ref_dice <- celldex::DatabaseImmuneCellExpressionData()
ref_novershtern <- celldex::NovershternHematopoieticData()

# 2. Combine the 5 datasets for easier analysis
ref_list <- list(Monaco = ref_monaco, Blueprint = ref_blueprint, HPCA = ref_human_primary,
                 DICE = ref_dice, Novershtern = ref_novershtern)

# 3. Assuming you already have a Seurat object seurat_obj, extract the expression matrix
seurat_matrix <- GetAssayData(seurat_obj, layer = "data")

# 4. Annotate cell types with SingleR
singleR_results <- SingleR(test = seurat_matrix, ref = ref_list, 
                           labels = lapply(ref_list, function(ref) ref$label.main))

# 5. Add the annotation results to the Seurat object metadata
seurat_obj$SingleR_labels <- singleR_results$labels

# 6. Show the cell type annotation results with a UMAP plot
#    label.size adjusts the label font size; repel = TRUE tries to avoid label overlap
umap_plot2 <- DimPlot(seurat_obj, group.by = "SingleR_labels", label = TRUE, pt.size = 0.5, 
                      label.size = 3, repel = TRUE )


# 7. Save the image as a PNG file 
ggsave("/root/union/photo/singleR_plot5_110_453.png", plot = umap_plot2, width = 20, height = 15, dpi = 800) 
























