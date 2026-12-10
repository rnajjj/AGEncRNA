
# Publication-quality R figures


# 1. Overall cell clustering

my_colors <- c("CD4+ T cell" = "#B36C47",
               "NK cell" = "#FF6363",
               "Dendritic cell" = "#A563FF",
               "CD8+ T cell" = "#47B347",
               "Monocyte" = "#B3B347",
               "B cell" = "#63D1FF",
               "T helper cell" = "#B34747",
               "Gamma-delta T cell" = "#4747B3"
               )



seurat_obj <- readRDS("/root/union2/tezheng/objzhushiwanbi_geneanno1_50new11.rds")

# Method 1: directly exclude the target cell types
seurat_filtered <- subset(seurat_obj, 
                          subset = celltype2 != "T helper cell" & 
                            celltype2 != "Gamma-delta T cell")

saveRDS(seurat_filtered,"/root/union2/tezheng/objzhushiwanbi_geneanno1_50new11_6celltype.rds")

#Read data
seurat_obj <- readRDS("/root/union2/tezheng/objzhushiwanbi_geneanno1_50new11_6celltype.rds")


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

# Convert numbers to characters, then map, and remove the names attribute from the result
seurat_obj@meta.data$exp_names <- unname(exp_mapping[as.character(seurat_obj@meta.data$exp_names)])

# Verify the conversion
table(seurat_obj@meta.data$exp_names)  # Check the value distribution
sum(is.na(seurat_obj@meta.data$exp_names))  # Make sure there are no NA values




safe_colors <- c( "CD4+ T cell" = "#007BA7", 
                  "NK cell" = "#66CDAA", 
                  "Dendritic cell" = "#FF0000", 
                  "CD8+ T cell" = "#87CEEB", 
                  "Monocyte" = "#FFA07A", 
                  "B cell" = "#98FB98" )

DimPlot(seurat_filtered, 
        reduction = "umap", 
        group.by = "celltype2",
        cols = safe_colors,     # Custom colors
        #label = TRUE,         # Show labels
        #repel = TRUE              # Prevent label overlap
        
) 

DimPlot(seurat_obj, 
        reduction = "umap", 
        group.by = "exp_names",
        #label = TRUE,         # Show labels
        #repel = TRUE              # Prevent label overlap
        
) 


X <- DimPlot(seurat_obj, 
             reduction = "umap", 
             group.by = "exp_names",
             #label = TRUE,         # Show labels
             #repel = TRUE
)    


# Convert exp_names to an ordered factor
seurat_filtered$exp_names <- factor(
  seurat_filtered$exp_names,
  levels = sort(unique(as.numeric(seurat_filtered$exp_names)))
)

# Plot (original code unchanged)
DimPlot(seurat_filtered, 
        reduction = "umap", 
        group.by = "exp_names",
        # label = TRUE, 
        # repel = TRUE
)

X <- DimPlot(seurat_filtered, 
             reduction = "umap", 
             group.by = "exp_names",
             # label = TRUE, 
             # repel = TRUE
)



output_dir <- "/root/union2/graph"  # Replace with the actual path

# Save as PNG
ggsave(
  filename = file.path(output_dir, "DimPlot_zhenghe_for_paper_new.png"),
  plot = X,                  # Plot object to save
  width = 11,                # Width (inches)
  height = 7,                # Height (inches)
  dpi = 2400,                 # Resolution (300 dpi is high quality)
  bg = "white"               # Background color (avoids a transparent background)
)



# 2. Batch-effect integration plot

X <- DimPlot(seurat_obj, 
        reduction = "umap", 
        group.by = "seurat_clusters",
)         # Prevent label overlap

output_dir <- "/root/union2/graph"  # Replace with the actual path

# Save as PNG
ggsave(
  filename = file.path(output_dir, "DimPlot_cluster.png"),
  plot = X,                  # Plot object to save
  width = 11,                # Width (inches)
  height = 7,                # Height (inches)
  dpi = 600,                 # Resolution (300 dpi is high quality)
  bg = "white"               # Background color (avoids a transparent background)
)





