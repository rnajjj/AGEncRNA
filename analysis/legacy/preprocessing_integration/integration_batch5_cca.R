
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

####################################################################################################################################################
# 1.读取数据
# 第5批24个人___怀疑行数过多，导致读取失败？？？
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

# 第5批整合   尝试——————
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
# 3. 导入数据并创建Seurat对象，同时保留样本标识符

scRNAlist <- list()

for (i in 1:length(data_dir)) {
  
  # 输出当前正在处理的样本信息
  message(paste("Processing sample", i, "of", length(data_dir), "-", sample_names[i]))
  
  counts <- Read10X(data.dir = data_dir[i])
  scRNAlist[[i]] <- CreateSeuratObject(counts = counts, min.cells = 3, min.features = 1)  # 保留所有基因和细胞，不知道为什么，使用原文章200过滤并不能成功
  
  # 添加样本元信息
  scRNAlist[[i]]$sample_names <- sample_names[i]
  scRNAlist[[i]]$exp_names <- exp_names[i]
  scRNAlist[[i]]$age <- age[i]
  scRNAlist[[i]]$gender <- gender[i]
  scRNAlist[[i]]$personid <- personid[i]
  
  # 计算线粒体基因比例
  scRNAlist[[i]][["percent.mt"]] <- PercentageFeatureSet(scRNAlist[[i]], pattern = "^MT-")
  
  # 筛选线粒体比例 < 10% 的细胞
  scRNAlist[[i]] <- subset(scRNAlist[[i]], subset = percent.mt < 10)
}


# 过滤掉 nCount_RNA <= 0 或 nFeature_RNA <= 0 的细胞
for (i in seq_along(scRNAlist)) {
  scRNAlist[[i]] <- subset(scRNAlist[[i]], subset = nCount_RNA > 0 & nFeature_RNA > 0)
}

# 对每个样本运行 SCTransform
for (i in seq_along(scRNAlist)) {
  scRNAlist[[i]] <- SCTransform(
    scRNAlist[[i]], 
    variable.features.n = 2000,  # 高变基因数量
    ncells = Inf,              # 使用部分细胞，避免内存问题
    vars.to.regress = c("nCount_RNA", "nFeature_RNA", "percent.mt")  # 回归技术因素
  )
  DefaultAssay(scRNAlist[[i]]) <- "SCT"
}

#####################################################################################################################################
# 4. 使用 DoubletFinder 过滤双细胞

# 启用进度条
handlers(global = TRUE)
# 创建列表存储过滤后数据
scRNAlist_filtered <- list()

with_progress({
  # 创建进度器
  p <- progressor(steps = length(scRNAlist))
  
  # 开始双细胞过滤步骤，对每个样本进行处理
  for (i in 1:length(scRNAlist)) {
    # 设置期望的双细胞比例，通常设置为 7.5%
    doublet_rate <- 0.054  
    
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

# 对所有细胞运行 SCT 标准化
for (i in names(scRNAlist_filtered)) {
  scRNAlist_filtered[[i]] <- SCTransform(scRNAlist_filtered[[i]],  # 运行 SCT 标准化
                                         variable.features.n = 2000,  # 高变基因数量
                                         ncells = 10000,               # 使用所有细胞进行标准化
                                         vars.to.regress = c(        # 需要回归的变量
                                           "nCount_RNA",             # 总 RNA 计数
                                           "nFeature_RNA",           # 检测到的基因数
                                           "percent.mt"              # 线粒体基因百分比
                                         )
  )
  DefaultAssay(scRNAlist_filtered[[i]]) <- "SCT"  # 设置默认 Assay 为 SCT
}

DefaultAssay(scRNAlist[[i]]) <- "SCT"



for (i in names(scRNAlist_filtered)) {
  DefaultAssay(scRNAlist_filtered[[i]]) <- "SCT"  # 设置默认 Assay 为 SCT
}


# 准备整合数据——选择整合特征
integration_features <- SelectIntegrationFeatures(object.list = scRNAlist_filtered,assay = rep("SCT", length(scRNAlist_filtered)))

scRNAlist_filtered <- PrepSCTIntegration(object.list = scRNAlist_filtered,                     # 准备整合
                              anchor.features = integration_features)

# 选择参考数据集
reference_dataset <- which(names(scRNAlist_filtered) %in% c("SRR23698362", "SRR23698349"))  # 指定参考数据集

# 寻找整合锚点
anchors <- FindIntegrationAnchors(object.list = scRNAlist_filtered,               # 寻找整合锚点
                                  normalization.method = "SCT",       # 使用SCT标准化
                                  anchor.features = integration_features,
                                  reference = reference_dataset
)

# 整合数据
seurat_obj <- IntegrateData(anchorset = anchors,                                # 运行数据整合
                   normalization.method = "SCT")










# 第5批次一个个样本试试


# 110_453
# 第5批24个人___怀疑行数过多，导致读取失败？？？
data_dir <- c("/root/database2/result1/110/53/SRR23698453/outs/filtered_feature_bc_matrix",
                    "/root/database2/result1/110/52/SRR23698452/outs/filtered_feature_bc_matrix"
)
                    
# 第5批整合   尝试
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


# 第5批整合   尝试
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
# 2. 导入数据并创建Seurat对象，同时保留样本标识符
# 创建一个空的列表用于存储各样本的Seurat对象
scRNAlist <- list()

#循环创建对象
for (i in 1:length(data_dir)) {
  counts <- Read10X(data.dir = data_dir[i])    #把所有内容用10X方式读取
  #创建空列表，在列表中逐个创建对象，同时做一定的筛选
  scRNAlist[[i]] <- CreateSeuratObject(counts = counts, min.cells = 3, min.features = 200)  # 这里似乎应该设置为200？事后再筛选了
  # 添加样本标识符到metadata
  scRNAlist[[i]]$sample_names <- sample_names[i]
  scRNAlist[[i]]$exp_names <- exp_names[i]  # 添加样本信息，用于后续批次效应校正
  scRNAlist[[i]]$age <- age[i]
  scRNAlist[[i]]$gender <- gender[i]
  
  scRNAlist[[i]]$personid <- personid[i]  #第5批使用了这个，才想起来
  
  # 计算线粒体基因百分比
  scRNAlist[[i]][["percent.mt"]] <- PercentageFeatureSet(scRNAlist[[i]], pattern = "^MT-")
  
  # 过滤线粒体比例 20%
  scRNAlist[[i]] <- subset(scRNAlist[[i]], subset = percent.mt < 10)   # 第5批次用的10
}

# 3. 使用 DoubletFinder 过滤双细胞
# 针对第3批次的合并，由于有很多小数据集，所以有些计算不能成功，所以需要列表中一个一个地跑，如果不成功就修改n_neighbors参数
# 启用进度条
handlers(global = TRUE)
# 创建列表存储过滤后数据
scRNAlist_filtered <- list()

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

# 合并所有样本————将过滤后的样本合并成一个 Seurat 对象，并通过添加标识符区分每个样本的细胞来源。
seurat_obj <- merge(
  scRNAlist_filtered[[1]],  # 第一个样本
  y = scRNAlist_filtered[-1],  # 剩余样本
  add.cell.ids = sample_names  # 为每个样本的细胞添加标识符，来源于 sample_names 样本名称
)

# 数据预处理————对细胞的基因表达数据进行归一化处理，将表达值标准化为相对值，以消除测序深度的影响。
seurat_obj <- NormalizeData(seurat_obj)

# 选取高变量基因————识别具有最高变异性的基因（高可变基因），这些基因通常驱动主要的生物学差异。
seurat_obj <- FindVariableFeatures(seurat_obj, selection.method = "vst", nfeatures = 2000)

# 数据缩放————对数据进行缩放，将基因表达值调整到相同的尺度，以便进行 PCA 和其他下游分析。
seurat_obj <- ScaleData(seurat_obj)

# 主成分分析————对高可变基因进行主成分分析 (PCA)，降维并提取主要的变异信息。
seurat_obj <- RunPCA(seurat_obj, features = VariableFeatures(object = seurat_obj))

# 绘制 Elbow 图以确定主成分数量
ElbowPlot(seurat_obj, ndims = 50)

# 基于 PCA 的低维嵌入计算细胞之间的邻近关系                
seurat_obj <- FindNeighbors(seurat_obj, reduction = "pca", dims = 1:10, k.param = 30)
# 功能：使用 PCA 的前 10 个主成分计算邻近关系，k.param 决定最近邻居数量

# 对细胞进行聚类分析
seurat_obj <- FindClusters(seurat_obj, resolution = 0.5)
# 功能：按照细胞的相似性将它们分配到不同的簇（resolution 控制聚类粒度）

# 使用 PCA 的嵌入结果进行 UMAP 降维可视化
seurat_obj <- RunUMAP(seurat_obj, reduction = "pca", dims = 1:10)

# 绘制 UMAP 图
DimPlot(seurat_obj, reduction = "umap", label = TRUE, group.by = "seurat_clusters")


# 计算聚落特征
cluster_markers <- FindAllMarkers(seurat_obj, only.pos = FALSE , min.pct = 0.2, logfc.threshold = 0.4)

# 将cluster_markers结果写入CSV文件
write.csv(cluster_markers, file = "/root/union/photo/cluster_markers5_110_453.csv", row.names = FALSE)



# 1. 加载5个适合PBMC精细分析的参考数据集——只需要更改seurat，不需要重复加载
ref_monaco <- celldex::MonacoImmuneData()
ref_blueprint <- celldex::BlueprintEncodeData()
ref_human_primary <- celldex::HumanPrimaryCellAtlasData()
ref_dice <- celldex::DatabaseImmuneCellExpressionData()
ref_novershtern <- celldex::NovershternHematopoieticData()

# 2. 将5个数据集集合并便于分析
ref_list <- list(Monaco = ref_monaco, Blueprint = ref_blueprint, HPCA = ref_human_primary,
                 DICE = ref_dice, Novershtern = ref_novershtern)

# 3. 假设你已经有一个Seurat对象seurat_obj，提取表达矩阵
seurat_matrix <- GetAssayData(seurat_obj, layer = "data")

# 4. 使用SingleR进行细胞类型注释
singleR_results <- SingleR(test = seurat_matrix, ref = ref_list, 
                           labels = lapply(ref_list, function(ref) ref$label.main))

# 5. 将注释结果添加到Seurat对象的元数据中
seurat_obj$SingleR_labels <- singleR_results$labels

# 6. 使用UMAP图展示细胞类型注释结果
#    label.size 可以调整标签文字大小，repel = TRUE 会尝试避免标签重叠
umap_plot2 <- DimPlot(seurat_obj, group.by = "SingleR_labels", label = TRUE, pt.size = 0.5, 
                      label.size = 3, repel = TRUE )


# 7. 保存图片为 PNG 文件 
ggsave("/root/union/photo/singleR_plot5_110_453.png", plot = umap_plot2, width = 20, height = 15, dpi = 800) 
























