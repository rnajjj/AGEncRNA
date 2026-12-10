
# Set the number of variable features
num_features <- 2000  # Select 2000 variable genes (adjustable)

for (i in 1:length(scRNAlist_filtered)) {
  scRNAlist_filtered[[i]] <- SCTransform(
    scRNAlist_filtered[[i]],
    vars.to.regress = c("percent.mt", "nCount_RNA","nFeature_RNA"),  # Regress out mitochondrial percentage and library size
    verbose = FALSE
  )
}

# Select integration features
integration_features <- SelectIntegrationFeatures(
  object.list = scRNAlist_filtered,
  nfeatures = num_features  # Use the number of variable features defined above
)

# Prepare for integration
scRNAlist_filtered <- PrepSCTIntegration(
  object.list = scRNAlist_filtered,
  anchor.features = integration_features
)

# Select reference samples (can be changed to the most representative samples in the data)
reference_samples <- c(1, 2)  # Use samples 1 and 2 as references

# Find integration anchors
anchors <- FindIntegrationAnchors(
  object.list = scRNAlist_filtered,
  normalization.method = "SCT",
  anchor.features = integration_features,
  reference = reference_samples
)

###########################______Version with parameters set
anchors <- FindIntegrationAnchors(
  object.list = scRNAlist_filtered,
  normalization.method = "SCT",
  anchor.features = integration_features,
  reference = reference_samples,
  k.anchor = 90  # Adjust as needed; default is 5
)


# Integrate the data
integrated_data <- IntegrateData(
  anchorset = anchors,
  normalization.method = "SCT",
  k.weight = 70  # Default is 100
)

# Set the default assay to "integrated"
DefaultAssay(integrated_data) <- "integrated"

# PCA dimensionality reduction -- the number of PCs probably needs to be chosen after this step
integrated_data <- RunPCA(integrated_data, verbose = FALSE)

ElbowPlot(integrated_data, ndims = 50) 

saveRDS(integrated_data,"/root/union2/SCT/integrated_data_forSCT1_50.rds")

# UMAP visualization
integrated_data <- RunUMAP(integrated_data, dims = 1:20)

# Clustering
integrated_data <- FindNeighbors(integrated_data, dims = 1:20,k.param = 50)
integrated_data <- FindClusters(integrated_data, resolution = 1)

# Inspect the results
DimPlot(integrated_data, reduction = "umap", label = TRUE, group.by = "seurat_clusters")
























