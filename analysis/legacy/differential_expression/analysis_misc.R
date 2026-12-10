@@@@#Last time the annotation was not finished; continue annotating next time. When you open the computer next time, enter R in Linux, type the command to load the previous results, and restore the previous workspace. Do not copy too much at once
#Activate R8 first, then enter R
conda activate R8
R

#Create dataset 2 in Rresult
#Load the required packages; copy the following 7 lines of code together
library(Seurat)
library(ggplot2)
library(Matrix)
library(dplyr)

#Tool for automatic cell type annotation
library(SingleR)
library(celldex)

#Annotate gene types, labeling non-coding RNAs
library(biomaRt)

#Load the object from last time; change the dataset name
load("/root/Rresult/2/R_workspace1.RData")




@@@New round of dataset annotation
#Activate R8 first, then enter R
conda activate R8
R

#Create dataset 2 in Rresult
#Load the required packages; copy the following 7 lines of code together
library(Seurat)
library(ggplot2)
library(Matrix)
library(dplyr)


#Tool for automatic cell type annotation
library(SingleR)
library(celldex)

#Annotate gene types, labeling non-coding RNAs
library(biomaRt)


###########################################################################################################################
###########################################################################################################################
###########################################################################################################################
#Part 1: Import data and quality control



###########################################################################################################################
# 1. Read data
#   Set the folder
data_dir <- c("/root/database2/result1/2/09/SRR13911909/outs/filtered_feature_bc_matrix",
              "/root/database2/result1/2/10/SRR13911910/outs/filtered_feature_bc_matrix"
              )



###########################################################################################################################
#   Read the data
# 2. Define sample names to label each sample; to simplify downstream analysis, name multiple samples from one person here
# Dataset number; head(sample_names) can be used to check whether the change succeeded
#Remove cells of specific clusters - the invert = TRUE parameter means keeping all cells except the specified clusters
sample_names <- c("SRR13911909","SRR13911910")
exp_names <- c("2","2")




################################################################################################################3-4 are all copied directly; open Xming from the Start menu, wait for the image transfer, and it is open once the icon appears in the bottom-right corner
# 3. Import the data and create the Seurat objects while keeping the sample identifier
# Create an empty list to store the Seurat object of each sample
scRNAlist <- list()

#Create the objects in a loop
for (i in 1:length(data_dir)) {
  counts <- Read10X(data.dir = data_dir[i])    #read everything in 10X format
  #Create an empty list, create the objects in it one by one, and apply some filtering at the same time
  scRNAlist[[i]] <- CreateSeuratObject(counts = counts, min.cells = 3, min.features = 200)
  # Add the sample identifier to metadata
  scRNAlist[[i]]$orig.ident <- sample_names[i]
  scRNAlist[[i]]$exp_names <- exp_names[i]  # add sample information for downstream batch effect correction
  
  # Compute the percentage of mitochondrial genes
  scRNAlist[[i]][["percent.mt"]] <- PercentageFeatureSet(scRNAlist[[i]], pattern = "^MT-")
}

################################################################################################################
# 4. Check each object in the list one by one and add quality control steps, paying particular attention to non-coding RNAs

# Generate quality control plots
VlnPlot(scRNAlist[[1]], features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3)
# Record the parameters you choose in the document; a warning at the end is normal, while an error means something went wrong



# 5. Filter the data again; run all of step 5 together
# Filter low-quality cells according to the following criteria:
# - nFeature_RNA: number of genes, i.e. the number of detected features. Used to filter low-expression or low-quality cells.
# - nCount_RNA: total number of RNA molecules in each cell. Used to filter cells with abnormally high or low RNA molecule counts.
# - percent.mt: proportion of mitochondrial gene expression. Used to filter cells with excessively high mitochondrial gene expression.

# Typically, nFeature_RNA is given a lower limit of 200 (to exclude low-quality cells) and an upper limit of 2500-3000 (to exclude possible doublets),
# percent.mt is generally given an upper limit of 5% or 10% (to exclude cells with excessively high mitochondrial gene expression).

# Create a list to store the filtered data
scRNAlist_filtered <- list()

# Filter the data in a loop - record the parameters you choose in the document; note: the metrics must be recorded in the cell annotation document; the lower limit does not need to be changed.
for (i in 1:length(scRNAlist)) {
  scRNAlist_filtered[[i]] <- subset(scRNAlist[[i]], subset = nFeature_RNA > 200 & nFeature_RNA < 3000 
                                    & percent.mt < 14 & nCount_RNA > 500 & nCount_RNA < 10000)
}
# Re-check the filtered data
# Use VlnPlot to check the filtered data again and make sure the filtering worked well.
VlnPlot(scRNAlist_filtered[[1]], features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3)



#################################################################################################################
#################################################################################################################
#################################################################################################################
# Part 2: Data processing and integration; no changes needed, copy together


# 1. Normalize one by one, select highly variable genes, and scale the data
for (i in 1:length(scRNAlist_filtered)) {
  # Data normalization
  scRNAlist_filtered[[i]] <- NormalizeData(scRNAlist_filtered[[i]], normalization.method = "LogNormalize", scale.factor = 10000)
  
  # Select highly variable genes
  scRNAlist_filtered[[i]] <- FindVariableFeatures(scRNAlist_filtered[[i]], selection.method = "vst", nfeatures = 3000)
  
  # Print the processing progress of the current object
  print(paste("Processed sample:", sample_names[i]))
}


#################################################################################################################
#################################################################################################################
#################################################################################################################
# Part 3: CCA integration of experiments from the same batch; no changes needed, copy together (for a single dataset copy only line 5; for multiple datasets copy the first four lines)

  
  # 1. Select the features used for integration
features <- SelectIntegrationFeatures(object.list = scRNAlist_filtered, nfeatures = 2000)
  
  # 2. Find integration anchors
anchors <- FindIntegrationAnchors(object.list = scRNAlist_filtered, anchor.features = features, reduction = "cca")
  
  # 3. Perform data integration
combined_data <- IntegrateData(anchorset = anchors)

# 4. Rename the object so that the original data are not modified
seurat_obj <- combined_data


#5. If there is a single dataset
seurat_obj <- scRNAlist_filtered[[1]]


#################################################################################################################
#################################################################################################################
#################################################################################################################
# Part 4: Cell clustering and annotation; copy 0-2 directly in full

#Data normalization

# 0 Data normalization
seurat_obj <- ScaleData(seurat_obj, features = rownames(seurat_obj))

# 1 Principal component analysis (PCA)
# RunPCA function performs principal component analysis (PCA), a common dimensionality reduction method used to capture the main directions of variation in the data.
# Here PCA is performed based on the highly variable genes selected earlier.
seurat_obj <- RunPCA(seurat_obj, features = VariableFeatures(object = seurat_obj))

# 2 Choose a meaningful number of principal components
# ElbowPlot function generates an "elbow plot" to help determine the optimal number of principal components for downstream analysis.
# In the plot, the principal components at the elbow usually explain the data variation most strongly.
ElbowPlot(seurat_obj)   

# 3 Nearest-neighbor search - needed for clustering analysis; copy 3-6 in full
# FindNeighbors function computes the distances between cells based on the PCA results to determine the neighbors of each cell.
# dims parameter specifies that the first n principal components are used for the neighbor search.
seurat_obj <- FindNeighbors(seurat_obj, dims = 1:5)   # record how many principal components were chosen; 10 is the downward elbow and needs to be changed


# 4 Cluster analysis - try to increase the resolution???
# FindClusters function performs clustering analysis based on the neighbor information, dividing the cells into different clusters.
# resolution parameter controls the granularity of the clustering; the larger the value, the finer the clusters.
seurat_obj <- FindClusters(seurat_obj, resolution = 1.0)

# 5 UMAP dimensionality reduction and visualization
# RunUMAP function performs UMAP dimensionality reduction based on the clustering results, mapping high-dimensional data into a low-dimensional space for visualization.
# UMAP is a commonly used dimensionality reduction method that preserves local structure well, which facilitates visualization of cell populations.
seurat_obj <- RunUMAP(seurat_obj, dims = 1:5, n.neighbors = 30, min.dist = 0.2)

# 6 Draw the UMAP plot - draw the cell clustering plot
# DimPlot function generates the UMAP dimensionality reduction plot, in which each point represents a cell and the colors represent different clusters.
# Generate the UMAP plot 
umap_plot <- DimPlot(seurat_obj, reduction = "umap", label = TRUE, pt.size = 0.5) 
# Save the image as a PNG file 
ggsave("/root/Rresult/2/umap_plot.png", plot = umap_plot, width = 8, height = 6, dpi = 300) 
#2 must be changed to the dataset number





#################################################################################################################
#################################################################################################################
#################################################################################################################
# Part 5: Automatic cell type annotation, preliminary processing, as a reference for manual annotation; change 7, copy 1-7 in full,

# 1. Load 5 reference datasets suitable for fine-grained PBMC analysis - only seurat needs to be changed, no need to load them repeatedly
ref_monaco <- celldex::MonacoImmuneData()
ref_blueprint <- celldex::BlueprintEncodeData()
ref_human_primary <- celldex::HumanPrimaryCellAtlasData()
ref_dice <- celldex::DatabaseImmuneCellExpressionData()
ref_novershtern <- celldex::NovershternHematopoieticData()

# 2. Merge the 5 datasets for easier analysis
ref_list <- list(Monaco = ref_monaco, Blueprint = ref_blueprint, HPCA = ref_human_primary,
                 DICE = ref_dice, Novershtern = ref_novershtern)

# 3. Assume you already have a Seurat object seurat_obj; extract the expression matrix
seurat_matrix <- GetAssayData(seurat_obj, layer = "data")

# 4. Annotate cell types with SingleR
singleR_results <- SingleR(test = seurat_matrix, ref = ref_list, 
                           labels = lapply(ref_list, function(ref) ref$label.main))

# 5. Add the annotation results to the metadata of the Seurat object
seurat_obj$SingleR_labels <- singleR_results$labels

# 6. Display the cell type annotation results on the UMAP plot
#    label.size can be used to adjust the label text size; repel = TRUE tries to avoid overlapping labels
umap_plot2 <- DimPlot(seurat_obj, group.by = "SingleR_labels", label = TRUE, pt.size = 0.5, 
                      label.size = 3, repel = TRUE )


# 7. Save the image as a PNG file 
ggsave("/root/Rresult/2/umap_plot2.png", plot = umap_plot2, width = 20, height = 15, dpi = 800) 

#Transfer the cell clustering image to the local machine
#Transfer the analysis results back; enter this on WSL. Create a new document on the D drive named dataset 2; change both 2s
rsync -avz -e 'ssh -p 2070' root@<SERVER_IP>:/root/Rresult/2/umap_plot.png /mnt/d/Rresult/2/


#################################################################################################################
#################################################################################################################
#################################################################################################################
# Part 6: Gene annotation for each object

# Connect to the Ensembl human gene annotation database; run this step separately
ensembl <- useEnsembl(biomart = "genes", dataset = "hsapiens_gene_ensembl")


# Annotate by gene name; copy the following directly into the two ## lines
# Extract all gene names - addition: also add a sequence number to gene_list so that the annotation data can later be merged by sequence number

# The gene annotation code below is too long to paste into an R session, so use   source("/root/anno.R")      
#No need to copy between the two single-line # separators below
# The code has already been copied into the file; just run the command in the comment
################################################################################################################
# Extract the names of all genes in the RNA assay
gene_list <- rownames(seurat_obj[["RNA"]])   # extract all gene names in the RNA assay
  
  # Add a sequence number
gene_df <- data.frame(gene_name = gene_list, order = 1:length(gene_list))
  
  
  # Split gene_list into gene IDs and gene names
  # Use a regular expression to distinguish gene names (gene_name) from Ensembl gene IDs (ENSG)
# Extract the gene names of the seurat object
gene_list <- rownames(seurat_obj) 

# Add a sequence number
gene_df <- data.frame(gene_name = gene_list, order = 1:length(gene_list))

# Split gene_list into gene IDs and gene names
# Use a regular expression to distinguish gene names (gene_name) from Ensembl gene IDs (ENSG)
gene_ids <- gene_df[grep("^ENSG", gene_df$gene_name), ]  # gene IDs
gene_names <- gene_df[grep("^ENSG", gene_df$gene_name, invert = TRUE), ]  # gene names

# Set the query batches
batch_size <- 500  # query 500 genes per batch to avoid query limits

### Query Ensembl gene IDs
if (nrow(gene_ids) > 0) {
  ensg_results <- data.frame()  # create an empty data frame - used to store the annotation results of ENSG gene IDs
  
  # Process all gene IDs in batches in a loop
  for (i in seq(1, nrow(gene_ids), by = batch_size)) {
    # Get the gene IDs of the current batch
    batch_ids <- gene_ids$gene_name[i:min(i + batch_size - 1, nrow(gene_ids))]
    
    # Run the annotation query using gene IDs
    annotated_batch <- getBM(
      attributes = c("ensembl_gene_id", "external_gene_name", "description", "chromosome_name", 
                     "start_position", "end_position", "gene_biotype"),  # add gene_biotype
      filters = "ensembl_gene_id",    #choose ID as the filter
      values = batch_ids,
      mart = ensembl
    )
    
    # Store the query results in the results data frame - rbind merge function
    ensg_results <- rbind(ensg_results, annotated_batch)
  }
  
  # Merge the annotation results back into gene_ids, keeping the order column
  gene_ids <- merge(gene_ids, ensg_results, by.x = "gene_name", by.y = "ensembl_gene_id", all.x = TRUE)
  
  # Sort by the order column to make sure the order is unchanged
  gene_ids <- gene_ids[order(gene_ids$order), ]
}

### Query gene names
if (nrow(gene_names) > 0) {
  gene_name_results <- data.frame()  # used to store the annotation results of gene names
  
  # Process all gene names in batches in a loop
  for (i in seq(1, nrow(gene_names), by = batch_size)) {
    # Get the gene names of the current batch
    batch_names <- gene_names$gene_name[i:min(i + batch_size - 1, nrow(gene_names))]
    
    # Run the annotation query using gene names
    annotated_batch <- getBM(
      attributes = c("ensembl_gene_id", "external_gene_name", "description", "chromosome_name", 
                     "start_position", "end_position", "gene_biotype"),  # add gene_biotype
      filters = "external_gene_name",
      values = batch_names,
      mart = ensembl
    )
    
    # Store the query results in the results data frame
    gene_name_results <- rbind(gene_name_results, annotated_batch)
  }
  
  # Merge the annotation results back into gene_names, keeping the order column
  gene_names <- merge(gene_names, gene_name_results, by.x = "gene_name", by.y = "external_gene_name", all.x = TRUE)
  
  # Sort by the order column to make sure the order is unchanged
  gene_names <- gene_names[order(gene_names$order), ]
}

# Make sure gene_names and gene_ids have the same columns
missing_cols_in_gene_names <- setdiff(names(gene_ids), names(gene_names))
missing_cols_in_gene_ids <- setdiff(names(gene_names), names(gene_ids))

# Add the missing columns to gene_names and fill them with NA
if (length(missing_cols_in_gene_names) > 0) {
  gene_names[missing_cols_in_gene_names] <- NA
}

# Add the missing columns to gene_ids and fill them with NA
if (length(missing_cols_in_gene_ids) > 0) {
  gene_ids[missing_cols_in_gene_ids] <- NA
}

# Merge the annotation results of gene_names and gene_ids
all_genes_annotated <- rbind(gene_names, gene_ids)

# Sort by the order column to preserve the original order
all_genes_annotated <- all_genes_annotated[order(all_genes_annotated$order), ]

# Save the gene annotation data into the misc slot of the Seurat object
seurat_obj[["RNA"]]@misc$gene_annotation <- all_genes_annotated

#Up to here is the packaged command
##############################################################################################

  


##############################################################################################
##############################################################################################
# View the first few rows of the gene annotation data - since the data come from the same experiment, the gene row names are identical and so are the gene annotations; no need to worry
head(seurat_obj[["RNA"]]@misc$gene_annotation)



# Here you can see which non-coding RNAs this dataset contains

# Get the gene annotation data; copy the first 4 lines together
gene_annotation <- seurat_obj[["RNA"]]@misc$gene_annotation

# Select genes whose gene_biotype contains "RNA"
rna_genes <- gene_annotation[grep("RNA", gene_annotation$gene_biotype, ignore.case = TRUE), ]

# Count each "RNA" type in gene_biotype
rna_biotype_counts <- table(rna_genes$gene_biotype)

# View gene_biotype and the corresponding counts
rna_biotype_counts

# Save the analysis object - what is saved now is the data of the whole project; the 2 needs to be changed
save.image(file = "/root/Rresult/2/R_workspace1.RData")








#############################################################################################################################
# Save the expression matrix
# Extract the expression matrix from the integrated slot; copy the 2 lines together
expr_matrix <- as.matrix(seurat_obj@assays$integrated@data)

# Export the expression matrix in TSV format; the dataset name needs to be changed
write.table(expr_matrix, file = "/root/Rresult/2/integrated_expression_matrix.tsv", sep = "\t", quote = FALSE, col.names = NA)








#################################################################################################################
#################################################################################################################
#################################################################################################################
# Part 7: Manual cell annotation - marker gene analysis + marker gene visualization - from here on, work on a single object



# 7.1 Marker gene analysis - this also requires loading the data; change the dataset name and then copy a section
# FindAllMarkers function identifies the signature genes (i.e. marker genes) of each cluster; these genes are expressed significantly higher in the specific cluster than in other clusters.
# only.pos parameter means only upregulated genes are considered, min.pct sets the minimum proportion of cells in which a gene is expressed, and logfc.threshold sets the minimum log fold change.
cluster_markers <- FindAllMarkers(seurat_obj, only.pos = FALSE , min.pct = 0.2, logfc.threshold = 0.45)

# Write the cluster_markers results to a CSV file
write.csv(cluster_markers, file = "/root/union/photo/cluster_markers1.csv", row.names = FALSE)



#Transfer the analysis results back using WSL; the dataset name needs to be changed
rsync -avz -e 'ssh -p 2070' root@<SERVER_IP>:/root/Rresult/2/umap_plot2.png /mnt/d/Rresult/2/




##################################################################################################################################
##################################################################################################################################
##################################################################################################################################
# Helper tools for manual cell annotation


# 3.8 Visualize marker genes - this is used to help determine cell types
# Use the FeaturePlot function to visualize the expression of specific genes on the UMAP.

# This helps determine the expression patterns of specific genes in different cell populations, from which cell types can be inferred.
FeaturePlot(seurat_obj, features = c("CD4")  )
# Replace with actual gene names	CD3-, NCAM1, NKG7, GZMB,


# DC cells
FeaturePlot(seurat_obj, features = c("CD11c","CD123","HLA-DR","CD80","CD86")  )




# Use plotting to quickly screen cell types; open Xming first and enter this in R, not in Linux. If XMING does not work, open http://<SERVER_IP>:3070/   and log in as root; loading is slow
@@@#Create dataset 2 in Rresult
#Load the required packages; copy the following 7 lines of code together
library(Seurat)
library(ggplot2)
library(Matrix)
library(dplyr)

#Tool for automatic cell type annotation
library(SingleR)
library(celldex)

#Annotate gene types, labeling non-coding RNAs
library(biomaRt)

#Change the dataset name
load("/root/Rresult/2/R_workspace1.RData")


# (1) helper T cells category
FeaturePlot(seurat_obj, features = c("CD3","CD4","IFN-gamma","IL-4","CCR4","CCR6","CD146","CD45","CD62L","CXCR3","IL-17","IL17Ra","Leu-3a"))

# (2) Memory series
# 2.1 Central memory T cell
FeaturePlot(seurat_obj, features = c("CD4","CD8","CD27","CD45RA","CD62L")  )

# 2.2 Effector memory T cell
FeaturePlot(seurat_obj, features = c("CD4","CD8","CD27","CD45RA","CD62L")  )

# 2.3 CD4+ memory T cell
FeaturePlot(seurat_obj, features = c("CD27","CCR7","IL7R")  )

# 2.4 Effector CD8+ memory T (Tem) cell
FeaturePlot(seurat_obj, features = c("CX3CR1","FCGR3A","GZMK","PDCD1","DUSP4")  )

# (3) Effector T cells
# Effector T cells and memory T cells are functionally continuous; effector T cells can turn into memory T cells after the immune response ends.
FeaturePlot(seurat_obj, features = c("CD4","CD8","CD27","CD45RA","CD62L")  )




# (4) General T cells
# 4.1 CD4-CD28- T cell  CD4-CD28+ T cell
FeaturePlot(seurat_obj, features = c("BCL2","CD18","CD25","CD30","CD45RA","CD57","CD95","Perforin")  )

# 4.2 CD4+ T cell
FeaturePlot(seurat_obj, features = c("CD4","CTLA4","FOXP3","GLUT1","IL2RA","LTB")  )

# 4.3 CD8+ T cells
FeaturePlot(seurat_obj, features = c("CD4","CD8","CD8A","CD8B","CD3D","GZMK","NKG7")  )

# (5) Naive CD4+ T cell
FeaturePlot(seurat_obj, features = c("ABLIM1","CCR7","ACTN1","C1orf162","C6orf48","CD55","EEF1B2","EIF3L","SELL","TCF7")  )

# (6) Naive CD8+ T cell


# (7) Regulatory T cells
# 7.1 Induced regulatory T (Treg) cell
FeaturePlot(seurat_obj, features = c("CD4","CD25","CD127","FOXP3")  )

# 7.2 Suppressor T cell
FeaturePlot(seurat_obj, features = c("CD4","CD11b","CD62L","CD8","Leu-2a")  )

# 7.3 CD4+CD25+ regulatory T cell
FeaturePlot(seurat_obj, features = c("CD4","CD25","CD3","CD45")  )

# 7.4 Effector regulatory T (Treg) cell
FeaturePlot(seurat_obj, features = c("CD4","CD25","CD49d")  )

# 7.5 Naive regulatory T (Treg) cell
FeaturePlot(seurat_obj, features = c("CD4","CD25","CD127","CD45RA")  )

# 7.6 Natural regulatory T (Treg) cell
FeaturePlot(seurat_obj, features = c("CD4","CD25","CD127","HELIOS")  )


# (8) B cells
# 8.1 Abnormal plasma cell
FeaturePlot(seurat_obj, features = c("CD138","CD38","CD56")  )

# 8.2 Plasma cell
FeaturePlot(seurat_obj, features = c("CD138","CD38","CD19","CD27","CD117","CD229","CD319","CD54","IgD")  )

# 8.3 Activated B cell
FeaturePlot(seurat_obj, features = c("CD5","TAGLN2")  )

# 8.4 Memory B cell
FeaturePlot(seurat_obj, features = c("CD27","CD19","IgD")  )

# 8.5 Naive B cell
FeaturePlot(seurat_obj, features = c("CD27","CD19","IgD","CD38")  )

# 8.6 Regulatory B cell
FeaturePlot(seurat_obj, features = c("CD1d","CD19")  )

# 8.7 Transitional B cell










#First look at the singleR annotation results in D-Rresult-dataset 2

#######################################################################################################
#  Ways to view the cluster feature sets; enter these in Linux, not in R. root@<host>:~/Rresult/2#
# This helps determine the expression patterns of specific genes in different cell populations, from which cell types can be inferred. Plotting# Use plotting to quickly screen cell types; open Xming first and enter this in R, not in Linux. If XMING does not work, open http://<SERVER_IP>:3070/   and log in as root; loading is slow
FeaturePlot(seurat_obj, features = c("CD4")  )

# Filter the cluster genes with grep ',\"1\",' cluster_markers.cs, changing it to cluster numbers 1, 2, 3; you can copy everything and ask GPT to tell which cells they are: summarize in Chinese: based on the following gene information, infer which specific PBMC cell type it may be, taking care to distinguish high expression from low expression. Enter these in # # Linux, not in R
###   awk -F, '$1 < 0.05 && ($2 > 0.1 || $2 < -0.1 ) && $6 == "\"1\""' cluster_markers100core5new.csv

#   awk -F, '$1 < 0.05 && ($2 > 0) && $6 == "\"4\""' cluster_markers4new.csv
#   awk -F, '$1 < 0.05 && ($2 > 0) && $6 == "\"36\""' allage_markers_CD4+Tcell.csv | sort -t, -k2,2nr

#   awk -F, '$6 == "\"1\""' age4_5_markers_CD4+Tcell.csv | sort -t, -k2,2nr

# awk -F, '($6 == "\"1\"") && ($2 > 2) && ($1 < 0.05) && ($5 < 0.05) && (($3 - $4) > 0.1)' allage_markers_CD4+Tcell.csv | sort -t, -k2,2nr


#  awk -F, '$1 == "\"TALAM1\""' age5_1_markers_CD4+Tcell.csv 











#   awk -F, '$6 == "\"8\""' cluster_markers45.csv

# Add a gene name filtering function; change the dataset name and gene name
#   awk -F, '$1 < 0.05 && ($2 > 0.5 || $2 < -0.5) && $6 == "\"10\"" && $7 == "\"CD\""' cluster_markers.csv

# Filter those containing the name, containing G (not preferred; cellmarker says it can be used when expression is low)
# awk -F, '$1 < 0.05 && ($2 > 0.1 || $2 < -0.1) && $6 == "\"23\"" && index($7, "CD16")' cluster_markers.csv


#Put it in the dataset 2 directory and use it there. Prefer this command; "CD" is the gene name pattern to filter for containing CD. Compare against the original paper first, and check cellmarker only if the paper does not have it. This is the first method; if it cannot be verified, use plotting as the second method. But sometimes plotting first is faster (plotting only suits CD4 CD8)
#If singleR predicts a CD series, directly check how many CD genes there are, since they are very characteristic. Change the dataset to 2
awk -F, '$1 < 0.05 && ($2 > 0.1) && $6 == "\"24\"" && index($7, "IL3RA")' cluster_markers100core5new.csv
awk -F, '$1 < 0.05 && ($2 > 0.1) && $6 == "\"24\"" && index($7, "FCER1A")' cluster_markers.csv
awk -F, '$1 < 0.05 && ($2 > 0.1) && $6 == "\"21\"" && index($7, "GZMB")' cluster_markers.csv
awk -F, '$1 < 0.05 && ($2 > 0.1) && $6 == "\"21\"" && index($7, "GZMB")' cluster_markers.csv

#CD14, CSTA, CXCL8, S100A8, S100A9, VCAN

#If there is really no other way, find which genes the cells highly express, then enter them into cellmarker to see what cells they are



###############################################################################################################
###############################################################################################################
###############################################################################################################
# Export the annotated object



#Name by cluster
# View the current clustering; enter this in R
table(Idents(seurat_obj))

#Remove cells of specific clusters - the invert = TRUE parameter means keeping all cells except the specified clusters.. not needed for now
seurat_obj <- subset(seurat_obj, idents = c(18,23,29), invert = TRUE)

# Create the mapping from clusters to cell types, from 0 to the last one, giving the cell type of each cluster, named according to the conventions in the notepad
cell_types <- c("NK cells","CD8+ T cells","CD4+ T cells","NK cells","Naive T cells","NK cells",
                "CD8+ T cells","Classical Monocytes","Intermediate Monocytes","Classical Monocytes","Dendritic cells","B cells",
                "B cells","CD4+ T cells","NK cells","Megakaryocyte","Monocytes","NK cells","CD8+ T cells","Erythroblast",
                "Classical Monocytes","NK cells","Dendritic cells","Classical Monocytes","Dendritic cells")



  #"Naive T cells","Naive T cells","Monocytes","CD4+ T cells","B cells","B cells",
  #              "CD8+ T cells","Naive CD4+ T cells","CD8+ T cells","T helper cells","NK cells","Monocytes",
   #             "CD8+ T cells","CD4+ T cells","Monocytes","Monocytes","NK cells","Monocytes","B cells","Classical Monocytes"
    #            "Dendritic cells","Intermediate Monocytes","Megakaryocyte","Erythroblast"
     #           )

#Naming convention  "T helper cells",
#"B cells", "Naive CD4+ T cells", "Naive CD8+ T cells","NK cells","Memory T cells","CD8+ T cells",
#"T helper cell","Memory T cells","B cells","Naive CD4+ T cells","T helper2 (Th2) cell","CD8+ T cells",
#"CD8+ T cells","CD8+ T cells","NK cells","CD4+ memory T cells","Monocytes","Naive CD8+ T cells",
#"Dendritic cells","NK cells"
#"Regulatory T (Treg) cells",
#"Dendritic cells", "CD8+ T cells","NK cells","CD4+ T memory cells","Monocytes","CD4+ T cells",
#"NK cells","B cells","NK cells","CD4+ T memory cells"

#Copy directly
#names(cell_types) <- levels(seurat_obj)

# Convert clusters to cell types; the two statements need no changes, copy directly
#seurat_obj <- RenameIdents(seurat_obj, cell_types)

# View the current clustering - check whether it has been changed to cell types. On success, cell type + count is shown
#  table(Idents(seurat_obj))







# 1_50

# Define a key-value vector in the format "cluster number=cell type"
cluster_to_celltype1 <- c(
  "0" = "T cell",
  "1" = "T cell",
  "2" = "NK cell",
  "3" = "T cell",
  "4" = "T cell",
  "5" = "Monocyte",
  "6" = "T cell",
  "7" = "T cell",
  "8" = "NK cell",
  "9" = "Monocyte",
  "10" = "T cell",
  "11" = "Monocyte",
  "12" = "NK cell",
  "13" = "B cell",
  "14" = "Monocyte",
  "15" = "T cell",
  "16" = "Monocyte",
  "17" = "B cell",
  "18" = "Monocyte",
  "19" = "T cell",
  "20" = "B cell",
  "21" = "T cell",
  "25" = "Monocyte",
  "29" = "B cell",
  "32" = "Dendritic cell",
  "33" = "Dendritic cell",
  "34" = "Monocyte",
  "38" = "B cell"
)
# 8 types in total  8 servers
cluster_to_celltype2 <- c(
  "0" = "CD4+ T cell",
  "1" = "CD4+ T cell",
  "2" = "NK cell",
  "3" = "CD8+ T cell",
  "4" = "CD8+ T cell",
  "5" = "Monocyte",
  "6" = "CD8+ T cell",
  "7" = "CD4+ T cell",
  "8" = "NK cell",
  "9" = "Monocyte",
  "10" = "CD8+ T cell",
  "11" = "Monocyte",
  "12" = "NK cell",
  "13" = "B cell",
  "14" = "Monocyte",
  "15" = "CD4+ T cell",
  "16" = "Monocyte",
  "17" = "B cell",
  "18" = "Monocyte",
  "19" = "T helper cell",
  "20" = "B cell",
  "21" = "Gamma-delta T cell",
  "25" = "Monocyte",
  "29" = "B cell",
  "32" = "Dendritic cell",
  "33" = "Dendritic cell",
  "34" = "Monocyte",
  "38" = "B cell"
)

"0" 
"1" 
"2"
"3"
"4"
"5"
"6"
"7"
"8"
"9"
"10"
"11"
"12"
"13"
"14"
"15"
"16"
"17"
"18"
"20"
"25"
"29"
"32"
"33"
"34"
"38"

# Create the vector matching cluster numbers to cell types
cluster_to_celltype3 <- c(
  "0" = "Central memory CD4+ T cell",
  "1" = "Central memory CD4+ T cell",
  "2" = "NK cell",
  "3" = "Effector memory CD8+ T cell",
  "4" = "Naive CD8+ T cell",
  "5" = "Classical Monocyte",
  "6" = "Effector memory CD8+ T cell",
  "7" = "Central memory CD4+ T cell",
  "8" = "NK cell",
  "9" = "CD14+ Monocyte",
  "10" = "Naive CD8+ T cell",
  "11" = "Classical Monocyte",
  "12" = "NK cell",
  "13" = "Naive B cell",
  "14" = "Classical Monocyte",
  "15" = "CD4+ T cell",
  "16" = "Classical Monocyte",
  "17" = "Naive B cell",
  "18" = "Non-classical Monocyte",
  "19" = "T helper cell",
  "20" = "B cell",
  "21" = "Gamma-delta T cell",
  "25" = "Classical Monocyte",
  "29" = "B cell",
  "32" = "Plasmacytoid Dendritic cell",
  "33" = "Type 1 Conventional Dendritic cell",
  "34" = "Classical Monocyte",
  "38" = "B cell"
)

cluster_to_celltype4 <- c(
  "0" = "Central memory CD4-positive, alpha-beta T cell",
  "1" = "Central memory CD4-positive, alpha-beta T cell",
  "2" = "Natural killer cell",
  "3" = "Effector memory CD8-positive, alpha-beta T cell",
  "4" = "Naive thymus-derived CD8-positive, alpha-beta T cell",
  "5" = "Classical monocyte",
  "6" = "Effector memory CD8-positive, alpha-beta T cell",
  "7" = "Central memory CD4-positive, alpha-beta T cell",
  "8" = "Natural killer cell",
  "9" = "CD14-positive monocyte",
  "10" = "Naive thymus-derived CD8-positive, alpha-beta T cell",
  "11" = "Classical monocyte",
  "12" = "Natural killer cell",
  "13" = "Naive B cell",
  "14" = "Classical monocyte",
  "15" = "Activated CD4-positive, alpha-beta T cell",
  "16" = "Classical monocyte",
  "17" = "Naive B cell",
  "18" = "Non-classical monocyte",
  "19" = "T follicular helper cell",
  "20" = "B cell",
  "21" = "Gamma-delta T cell",
  "25" = "Classical monocyte",
  "29" = "B cell",
  "32" = "Plasmacytoid dendritic cell",
  "33" = "Type 1 conventional dendritic cell",
  "34" = "Classical monocyte",
  "38" = "B cell"
)




# View the current clustering; enter this in R
table(Idents(seurat_obj))

#Remove cells of specific clusters - the invert = TRUE parameter means keeping all cells except the specified clusters.. not needed for now
seurat_obj <- subset(seurat_obj, idents = c(9,22,23,24,26,27,28,30,31,35,36,37,39,40,41), invert = TRUE)

# Make a backup
seurat_obj@meta.data$seurat_clusters_backup <- seurat_obj@meta.data$seurat_clusters
# Convert the `seurat_clusters` factor to character (to ensure consistent indexing)
seurat_obj@meta.data$seurat_clusters_backup <- as.character(seurat_obj@meta.data$seurat_clusters_backup)


# Create a new column `celltype1` to store the cell type
seurat_obj@meta.data$celltype1 <- NA
seurat_obj@meta.data$celltype2 <- NA
seurat_obj@meta.data$celltype3 <- NA
seurat_obj@meta.data$celltype4 <- NA

# Iterate over the `seurat_clusters` column and assign a cell type to each cell
seurat_obj@meta.data$celltype1 <- cluster_to_celltype1[as.character(seurat_obj@meta.data$seurat_clusters_backup)]
seurat_obj@meta.data$celltype2 <- cluster_to_celltype2[as.character(seurat_obj@meta.data$seurat_clusters_backup)]
seurat_obj@meta.data$celltype3 <- cluster_to_celltype3[as.character(seurat_obj@meta.data$seurat_clusters_backup)]
seurat_obj@meta.data$celltype4 <- cluster_to_celltype4[as.character(seurat_obj@meta.data$seurat_clusters_backup)]

str(seurat_obj@meta.data)

DimPlot(seurat_obj, reduction = "umap", group.by = "exp_names")
###############################################################################################################






#################################################################################################################
#################################################################################################################
#Export the information needed by the project; copy it above the single-line #, no changes needed
# First add the UMAP coordinate information to meta.data
umap_coordinates <- as.data.frame(seurat_obj@reductions$umap@cell.embeddings)
# Add the UMAP coordinates to meta.data
seurat_obj@meta.data$UMAP_1 <- umap_coordinates[, 1]
seurat_obj@meta.data$UMAP_2 <- umap_coordinates[, 2]

# Extract active.ident and add it to meta.data
seurat_obj@meta.data$Cell_Type <- as.character(seurat_obj@active.ident)

# Compute log10GenesPerUMI and add it to meta.data
seurat_obj@meta.data$log10GenesPerUMI <- log10(seurat_obj@meta.data$nFeature_RNA / seurat_obj@meta.data$nCount_RNA)

# Extract the column names (cell IDs) of the expression matrix (integrated)
cell_ids <- colnames(seurat_obj@assays$integrated@data)
# If they match, add the cell IDs to meta.data
seurat_obj@meta.data$Cell_ID <- cell_ids

# Extract the modified meta.data
meta_data_final <- seurat_obj@meta.data
# Select the required columns
selected_columns <- meta_data_final[, c("orig.ident",            # sample ID
                                        "nCount_RNA",           # RNA counts
                                        "nFeature_RNA",         # number of gene features
                                        "percent.mt",           # percentage of mitochondrial genes
                                        "integrated_snn_res.1", # clustering result
                                        "SingleR_labels",       # cell type label
                                        "UMAP_1",               # UMAP1 coordinate
                                        "UMAP_2",               # UMAP2 coordinate
                                        "Cell_Type",            # cell type
                                        "log10GenesPerUMI",     # log10GenesPerUMI computed value
                                        "Cell_ID")]             # cell ID


# Check whether the selected columns were extracted successfully
head(selected_columns)

# Save the selected columns as a TSV file; the 2 dataset names need to be changed
write.table(selected_columns, file = "/root/Rresult/2/project2meta_data_with_umap_and_celltype.tsv", sep = "\t", quote = FALSE, row.names = FALSE, col.names = TRUE)



seurat_obj2 <- seurat_obj

# View the current clustering; enter this in R
table(Idents(seurat_obj2))

#Remove cells of specific clusters - the invert = TRUE parameter means keeping all cells except the specified clusters; change the cell names inside c()
seurat_obj2 <- subset(seurat_obj2, idents = c("Megakaryocyte", "Erythroblast"), invert = TRUE)


###############################################################################################################
# 
# Split the Seurat object by orig.ident
seurat_obj_list <- SplitObject(seurat_obj2, split.by = "orig.ident")

# Check the data of the first sample, seurat_obj_list[1]. 2_SRR13911909 needs to be changed to the SRR accession, the former being the dataset number; try a few, and if they succeed then all will succeed
seurat_obj_list[["SRR13911909"]]  

# Check the data of the second sample
seurat_obj_list[["SRR13911910"]]        


###############################################################################################################
# Save the split results
# Save the first sample; change 35_29 to the SRR accession, and the dataset name must also be changed
saveRDS(seurat_obj_list[["SRR13911909"]], file = "/root/Rresult/2/seurat_obj_SRR13911909.rds")

# Save the second sample
saveRDS(seurat_obj_list[["SRR13911910"]], file = "/root/Rresult/2/seurat_obj_SRR13911910.rds")

# Save the third sample; all of them must be saved
saveRDS(seurat_obj_list[["34_29"]], file = "/root/Rresult/34/seurat_obj_34_29.rds")
#  Cell type annotations are stored in the Idents slot of the Seurat object

#Save the original favourite object again
save.image(file = "/root/Rresult/2/R_workspace2.RData")



###############################################################################################################
# Extract the modified meta.data of the single sample; needs to be repeated
meta_data_final <- seurat_obj_list[["SRR13911909"]]@meta.data
# Select the required columns
selected_columns <- meta_data_final[, c("orig.ident",            # sample ID
                                        "nCount_RNA",           # RNA counts
                                        "nFeature_RNA",         # number of gene features
                                        "percent.mt",           # percentage of mitochondrial genes
                                        "integrated_snn_res.1", # clustering result
                                        "SingleR_labels",       # cell type label
                                        "UMAP_1",               # UMAP1 coordinate
                                        "UMAP_2",               # UMAP2 coordinate
                                        "Cell_Type",            # cell type
                                        "log10GenesPerUMI",     # log10GenesPerUMI computed value
                                        "Cell_ID")]             # cell ID


# Check whether the selected columns were extracted successfully; the success signs are as follows, between the two ####
head(selected_columns)

######3> head(selected_columns)
                      orig.ident nCount_RNA nFeature_RNA percent.mt
AAACCTGAGAGCTGCA-1_1 SRR13911909       1300          776  13.769231
AAACCTGAGATCACGG-1_1 SRR13911909       2149         1205   3.676128
AAACCTGAGGATTCGG-1_1 SRR13911909       4223         1672   4.878049
AAACCTGAGGTCGGAT-1_1 SRR13911909       2576         1252   4.076087
AAACCTGAGGTGACCA-1_1 SRR13911909       2565         1253   3.040936
AAACCTGCAACGATGG-1_1 SRR13911909       3656         1888   2.489059
                     integrated_snn_res.1 SingleR_labels    UMAP_1   UMAP_2
AAACCTGAGAGCTGCA-1_1                    7      Monocytes  6.516212 6.649359
AAACCTGAGATCACGG-1_1                    3       NK cells -8.673282 7.434852
AAACCTGAGGATTCGG-1_1                   23      Monocytes  8.148005 3.434932
AAACCTGAGGTCGGAT-1_1                   20       NK cells  6.950914 3.816867
AAACCTGAGGTGACCA-1_1                   14       NK cells -5.203091 5.252329
AAACCTGCAACGATGG-1_1                    3       NK cells -9.154879 8.534122
                               Cell_Type log10GenesPerUMI              Cell_ID
AAACCTGAGAGCTGCA-1_1 Classical Monocytes       -0.2240816 AAACCTGAGAGCTGCA-1_1
AAACCTGAGATCACGG-1_1            NK cells       -0.2512494 AAACCTGAGATCACGG-1_1
AAACCTGAGGATTCGG-1_1 Classical Monocytes       -0.4023848 AAACCTGAGGATTCGG-1_1
AAACCTGAGGTCGGAT-1_1 Classical Monocytes       -0.3133415 AAACCTGAGGTCGGAT-1_1
AAACCTGAGGTGACCA-1_1            NK cells       -0.3111363 AAACCTGAGGTGACCA-1_1
#####AAACCTGCAACGATGG-1_1            NK cells       -0.2870042 AAACCTGCAACGATGG-1_1



# Save the selected columns as a TSV file; the name needs to be changed
write.table(selected_columns, file = "/root/Rresult/2/meta_data2.tsv", sep = "\t", quote = FALSE, row.names = FALSE, col.names = TRUE)




# Save the analysis object - what is saved now is the data of the whole project; the first 2 must be changed, it is the dataset number
save.image(file = "/root/Rresult/2/R_workspace3.RData")



































