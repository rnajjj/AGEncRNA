# 加载需要的包
library(Seurat)
library(ggplot2)
library(Matrix)
library(dplyr)
library(ggplot2)

#自动注释细胞类型工具
library(SingleR)
library(celldex)

#注释基因类型，标注非编码RNA
library(biomaRt)
#去除双细胞
library(DoubletFinder)

# 进度条
library(progressr)
# 数据整合
library(harmony)

library(svglite)


# 第4批14个人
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

# 第5批24个人___怀疑行数过多，导致读取失败？？？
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

# 第4批整合   尝试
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
# 3. 导入数据并创建Seurat对象，同时保留样本标识符
# 创建一个空的列表用于存储各样本的Seurat对象
scRNAlist <- list()

#循环创建对象
for (i in 1:length(data_dir)) {
  counts <- Read10X(data.dir = data_dir[i])    #把所有内容用10X方式读取
  #创建空列表，在列表中逐个创建对象，同时做一定的筛选
  scRNAlist[[i]] <- CreateSeuratObject(counts = counts, min.cells = 3, min.features = 1)
  # 添加样本标识符到metadata
  scRNAlist[[i]]$sample_names <- sample_names[i]
  scRNAlist[[i]]$exp_names <- exp_names[i]  # 添加样本信息，用于后续批次效应校正
  scRNAlist[[i]]$age <- age[i]
  scRNAlist[[i]]$gender <- gender[i]
  
  # 计算线粒体基因百分比
  scRNAlist[[i]][["percent.mt"]] <- PercentageFeatureSet(scRNAlist[[i]], pattern = "^MT-")
  
  # 过滤线粒体比例 20%
  scRNAlist[[i]] <- subset(scRNAlist[[i]], subset = percent.mt < 20)
}


with_progress({
  # 创建进度器
  p <- progressor(steps = length(scRNAlist))
  
  # 开始双细胞过滤步骤，对每个样本进行处理
  for (i in 1:length(scRNAlist)) {
    # 设置期望的双细胞比例，通常设置为 7.5%
    doublet_rate <- 0.075  
    
    # 数据标准化，使用 NormalizeData 对样本进行归一化处理 
    scRNAlist[[i]] <- NormalizeData(scRNAlist[[i]])
    
    # 查找样本中的高变基因，以便在后续步骤中更好地捕捉数据中的主要信息
    scRNAlist[[i]] <- FindVariableFeatures(scRNAlist[[i]])
    
    # 对数据进行缩放，以确保各基因的表达水平在相同的尺度上
    scRNAlist[[i]] <- ScaleData(scRNAlist[[i]])
    
    # 通过主成分分析 (PCA) 进行数据降维，提取主要的变异信息
    scRNAlist[[i]] <- RunPCA(scRNAlist[[i]])
    
    # 判断有效主成分数量：计算每个主成分的标准差，选择主成分的标准差大于1的个数
    pca_stdev <- scRNAlist[[i]]@reductions$pca@stdev
    num_effective_pcs <- sum(pca_stdev > 1)  # 标准差大于1的主成分数量
    
    # 如果有效主成分少于10个，则设置实际主成分数量
    num_pcs_to_use <- min(num_effective_pcs, 10)
    
    # 确保 UMAP 使用的主成分数量至少为 2————竟然还有主成分小于2的？？？
    num_pcs_to_use <- max(num_pcs_to_use, 2)
    
    # 根据有效主成分数量调整 FindNeighbors 和 UMAP 中使用的维度数
    scRNAlist[[i]] <- FindNeighbors(scRNAlist[[i]], dims = 1:num_pcs_to_use)
    scRNAlist[[i]] <- FindClusters(scRNAlist[[i]], resolution = 0.4)
    
    # 运行 UMAP 降维以便进行可视化，帮助观察聚类和双细胞检测结果
    scRNAlist[[i]] <- RunUMAP(scRNAlist[[i]], dims = 1:num_pcs_to_use)
    
    # 步骤 1: 选择最优 pK 值，通过扫描多个 pK 参数来计算不同条件下的双细胞检测指标
    sweep.res.list <- paramSweep(scRNAlist[[i]], PCs = 1:num_pcs_to_use, sct = FALSE)
    
    # 使用 summarizeSweep 汇总扫描结果，得到不同 pK 值下的双细胞检测统计指
    sweep.stats <- summarizeSweep(sweep.res.list, GT = FALSE)
    
    # 从扫描统计中选择 BCmetric 指标的最大值对应的 pK 值作为最佳 pK
    bcmvn <- find.pK(sweep.stats)    #显示NULL是正常的
    pk_optimal <- as.numeric(bcmvn[which.max(bcmvn$BCmetric), "pK"])  
    
    # 步骤 2: 估算双细胞数量，依据期望的双细胞比例计算样本中的预期双细胞数量  
    nExp_poi <- round(doublet_rate * ncol(scRNAlist[[i]]))
    
    # 步骤 3: 使用 DoubletFinder 识别双细胞，根据 pN 和最佳 pK 值检测双细胞
    scRNAlist[[i]] <- doubletFinder(    
      scRNAlist[[i]], PCs = 1:num_pcs_to_use, pN = 0.25, pK = pk_optimal, 
      nExp = nExp_poi, reuse.pANN = FALSE, sct = FALSE
    )
    
    # 获取生成的双细胞分类列名，通常以 "DF.classifications_" 开头，并包含特定的 pK 和 nExp 参数信息
    classification_column <- colnames(scRNAlist[[i]]@meta.data)[grepl("DF.classifications_", colnames(scRNAlist[[i]]@meta.data))]
    
    # 打印获取的双细胞分类列名，用于确认每个样本正确获取到分类信息
    print(paste("DoubletFinder classification column for sample", i, ":", classification_column))
    
    # 使用 FetchData 函数获取列数据，并将其转换为 vector 格式——为了保持格式一致
    scRNAlist[[i]]@meta.data$class_col <- as.vector(FetchData(scRNAlist[[i]], vars = classification_column)[,1])
    
    # 步骤 4: 筛选出非双细胞（即“Singlet”），使用 subset 函数仅保留被标记为 Singlet 的细胞
    # 使用新列进行筛选,
    scRNAlist_filtered[[i]] <- subset(scRNAlist[[i]], subset = class_col == "Singlet")
    
    # 更新进度条，标记当前样本处理完成
    p()
  }
})





# 对第4，第5批次的细胞，要选取大聚落进行专门聚类

# 提取聚落 0 的细胞
cluster_0_cells <- WhichCells(seurat_obj, idents = 0)
cluster_0_subset <- subset(seurat_obj, cells = cluster_0_cells)

# 高分辨率聚类
cluster_0_subset <- FindNeighbors(cluster_0_subset, dims = 1:10)
cluster_0_subset <- FindClusters(cluster_0_subset, resolution = 1.0)

# 差异表达分析
markers_cluster_0 <- FindAllMarkers(cluster_0_subset, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25)

# 检查差异基因结果
head(markers_cluster_0)

# 可视化子聚落
cluster_0_subset <- RunUMAP(cluster_0_subset, dims = 1:10)
DimPlot(cluster_0_subset, group.by = "seurat_clusters",label = TRUE, pt.size = 0.5)



#######################################
# 筛选出细胞数量大于500的聚落

# 计算每个聚落的细胞数量
cluster_counts <- table(Idents(seurat_obj))

# 筛选出细胞数量大于等于 500 的聚落
large_clusters <- names(cluster_counts[cluster_counts >= 500])

# 从 Seurat 对象中过滤掉小聚落
seurat_obj_filtered <- subset(seurat_obj, idents = large_clusters)

DimPlot(seurat_obj_filtered, reduction = "umap", group.by = "batch")

DimPlot(seurat_obj_filtered, reduction = "umap", group.by = "seurat_clusters",label = TRUE, pt.size = 0.5)



# 基于 Harmony 的低维嵌入计算细胞之间的邻近关系
seurat_obj_filtered <- FindNeighbors(seurat_obj_filtered, reduction = "harmony", dims = 1:10, k.param = 200)
# 功能：将主成分减少到 10，并将邻居数量设置为 50

# 对细胞进行聚类分析
seurat_obj_filtered <- FindClusters(seurat_obj_filtered, resolution = 5)
# 功能：按照细胞的相似性将它们分配到不同的簇（resolution 控制聚类粒度）

# 运行 UMAP 可视化，基于之前的邻居计算
#seurat_obj <- RunUMAP(seurat_obj, reduction = "harmony", dims = 1:10)

seurat_obj_filtered <- RunUMAP(seurat_obj_filtered, reduction = "harmony", dims = 1:10, min.dist = 0.9, spread = 1.8)


table(Idents(seurat_obj_filtered))

cluster_markers <- FindAllMarkers(seurat_obj_filtered, only.pos = FALSE , min.pct = 0.2, logfc.threshold = 0.40)

# 将cluster_markers结果写入CSV文件
write.csv(cluster_markers, file = "/root/union/photo/cluster_markers45filtered.csv", row.names = FALSE)

saveRDS(seurat_obj_filtered, file = "/root/union/newnewfilteredseurat_objfor45.rds")


# 基于 Harmony 的低维嵌入计算细胞之间的邻近关系
seurat_obj <- FindNeighbors(seurat_obj, reduction = "harmony", dims = 1:10, k.param = 25)
# 功能：将主成分减少到 10，并将邻居数量设置为 50

# 对细胞进行聚类分析
seurat_obj <- FindClusters(seurat_obj, resolution = 1)
# 功能：按照细胞的相似性将它们分配到不同的簇（resolution 控制聚类粒度）

# 运行 UMAP 可视化，基于之前的邻居计算
#seurat_obj <- RunUMAP(seurat_obj, reduction = "harmony", dims = 1:10)

seurat_obj <- RunUMAP(seurat_obj, reduction = "harmony", dims = 1:10, min.dist = 0.9, spread = 1.8)
# 功能：使用前 10 个主成分重新运行 UMAP



# 可视化——————升级ggplot2后再尝试
# 功能：生成 UMAP 可视化图，按批次（batch）查看整合效果。理想情况下，批次标签之间应该没有明显分离。 DimPlot(seurat_obj2, reduction = "umap", group.by = "batch")
DimPlot(seurat_obj, reduction = "umap", group.by = "celltype1")

DimPlot(seurat_obj, reduction = "umap", group.by = "batch")

# 功能：生成 UMAP 可视化图，按聚类结果（seurat_clusters）查看细胞类型的分布。理想情况下，不同细胞类型应该自然分开。
# 同时我想要细胞按照不同的样本来源采取不同的颜色，以便我判断是否整合成功
DimPlot(seurat_obj, reduction = "umap", group.by = "seurat_clusters",label = TRUE, pt.size = 0.5)









