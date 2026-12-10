
# 高标准绘制R图片


# 1. 细胞总体聚类效果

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

# 方法1: 直接排除目标细胞类型
seurat_filtered <- subset(seurat_obj, 
                          subset = celltype2 != "T helper cell" & 
                            celltype2 != "Gamma-delta T cell")

saveRDS(seurat_filtered,"/root/union2/tezheng/objzhushiwanbi_geneanno1_50new11_6celltype.rds")

#读取数据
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

# 将数字转换为字符后映射，并移除结果中的名称属性
seurat_obj@meta.data$exp_names <- unname(exp_mapping[as.character(seurat_obj@meta.data$exp_names)])

# 验证转换结果
table(seurat_obj@meta.data$exp_names)  # 检查值分布
sum(is.na(seurat_obj@meta.data$exp_names))  # 确保没有NA值




safe_colors <- c( "CD4+ T cell" = "#007BA7", 
                  "NK cell" = "#66CDAA", 
                  "Dendritic cell" = "#FF0000", 
                  "CD8+ T cell" = "#87CEEB", 
                  "Monocyte" = "#FFA07A", 
                  "B cell" = "#98FB98" )

DimPlot(seurat_filtered, 
        reduction = "umap", 
        group.by = "celltype2",
        cols = safe_colors,     # 自定义颜色
        #label = TRUE,         # 显示标签
        #repel = TRUE              # 防止标签重
        
) 

DimPlot(seurat_obj, 
        reduction = "umap", 
        group.by = "exp_names",
        #label = TRUE,         # 显示标签
        #repel = TRUE              # 防止标签重
        
) 


X <- DimPlot(seurat_obj, 
             reduction = "umap", 
             group.by = "exp_names",
             #label = TRUE,         # 显示标签
             #repel = TRUE
)    


# 将 exp_names 转换为有序因子
seurat_filtered$exp_names <- factor(
  seurat_filtered$exp_names,
  levels = sort(unique(as.numeric(seurat_filtered$exp_names)))
)

# 绘图（原代码保持不变）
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



output_dir <- "/root/union2/graph"  # 替换为实际路径

# 保存为PNG
ggsave(
  filename = file.path(output_dir, "DimPlot_zhenghe_for_paper_new.png"),
  plot = X,                  # 指定要保存的图形对象
  width = 11,                # 宽度（英寸）
  height = 7,                # 高度（英寸）
  dpi = 2400,                 # 分辨率（300dpi为高清）
  bg = "white"               # 背景色（避免透明背景）
)



# 2.批次效果整合图

X <- DimPlot(seurat_obj, 
        reduction = "umap", 
        group.by = "seurat_clusters",
)         # 防止标签重叠

output_dir <- "/root/union2/graph"  # 替换为实际路径

# 保存为PNG
ggsave(
  filename = file.path(output_dir, "DimPlot_cluster.png"),
  plot = X,                  # 指定要保存的图形对象
  width = 11,                # 宽度（英寸）
  height = 7,                # 高度（英寸）
  dpi = 600,                 # 分辨率（300dpi为高清）
  bg = "white"               # 背景色（避免透明背景）
)





