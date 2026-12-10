#################################################################################################################################
# 20个人先整合，5个20个人整合到100个

# 加载需要的包
library(Seurat)
library(ggplot2)
library(Matrix)
library(dplyr)

#自动注释细胞类型工具
library(SingleR)
library(celldex)

#注释基因类型，标注非编码RNA
library(biomaRt)
#去除双细胞
library(DoubletFinder)

library(progressr)


###########################################################################################################################
###########################################################################################################################
###########################################################################################################################
#一、导入数据 质量控制

###########################################################################################################################
# 1. 读取数据
#   设置文件夹
# 第一批21个人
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
#   读取数据
# 2. 定义样本名称，用于标记每个样本，为了方便后续分析，在此将一个人的多个样本命名
# 数据集编号,head(sample_names),可以查看有没有改成功
#删除特定聚类的细胞——invert = TRUE 参数表示保留除了指定聚类之外的所有其他细胞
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
# 3. 导入数据并创建Seurat对象，同时保留样本标识符
# 创建一个空的列表用于存储各样本的Seurat对象
scRNAlist <- list()

#循环创建对象
for (i in 1:length(data_dir)) {
  counts <- Read10X(data.dir = data_dir[i])    #把所有内容用10X方式读取
  #创建空列表，在列表中逐个创建对象，同时做一定的筛选
  scRNAlist[[i]] <- CreateSeuratObject(counts = counts, min.cells = 3, min.features = 200)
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

################################################################################################################
# 4. 逐个检查列表中每个对象的情况，添加质量控制步骤，特别关注非编码 RNA

# 生成质量控制的可视化图
VlnPlot(scRNAlist[[1]], features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3)



#####################################################################################################################################
# 5. 使用 DoubletFinder 过滤双细胞

# 启用进度条
handlers(global = TRUE)
# 创建列表存储过滤后数据
scRNAlist_filtered <- list()

# 双细胞过滤步骤
# 使用 progressr 包添加进度条，方便监控循环处理的进展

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
    
    # 构建最近邻网络（FindNeighbors）并执行聚类分析（FindClusters），为每个细胞分配一个聚类标签
    scRNAlist[[i]] <- FindNeighbors(scRNAlist[[i]], dims = 1:10)
    scRNAlist[[i]] <- FindClusters(scRNAlist[[i]], resolution = 0.4)
    
    # 运行 UMAP 降维以便进行可视化，帮助观察聚类和双细胞检测结果
    scRNAlist[[i]] <- RunUMAP(scRNAlist[[i]], dims = 1:10)
    
    # 步骤 1: 选择最优 pK 值，通过扫描多个 pK 参数来计算不同条件下的双细胞检测指标
    # 使用 paramSweep 执行 pK 参数扫描，并生成参数列表 sweep.res.list   
    sweep.res.list <- paramSweep(scRNAlist[[i]], PCs = 1:10, sct = FALSE)
    
    # 使用 summarizeSweep 汇总扫描结果，得到不同 pK 值下的双细胞检测统计指
    sweep.stats <- summarizeSweep(sweep.res.list, GT = FALSE)
    
    # 从扫描统计中选择 BCmetric 指标的最大值对应的 pK 值作为最佳 pK
    bcmvn <- find.pK(sweep.stats)    #显示NULL是正常的
    pk_optimal <- as.numeric(bcmvn[which.max(bcmvn$BCmetric), "pK"])  
    # 步骤 2: 估算双细胞数量，依据期望的双细胞比例计算样本中的预期双细胞数量  
    nExp_poi <- round(doublet_rate * ncol(scRNAlist[[i]]))
    
    # 步骤 3: 使用 DoubletFinder 识别双细胞，根据 pN 和最佳 pK 值检测双细胞#调用doubletfinder函数会生成"DF.classifications_"，位于meta.data
    scRNAlist[[i]] <- doubletFinder(    
      scRNAlist[[i]], PCs = 1:10, pN = 0.25, pK = pk_optimal, 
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

##########################################################################################
# 无进度条的调试
# 开始双细胞过滤步骤，对每个样本进行处理
for (i in 1:length(scRNAlist)) {
  # 设置期望的双细胞比例，通常设置为 7.5%（根据实验数据调整），用于后续估算预期双细胞数量
  doublet_rate <- 0.075  
  
  # 数据标准化，使用 NormalizeData 对样本进行归一化处理 scRNAlist[[1]] <- NormalizeData(scRNAlist[[1]])
  scRNAlist[[i]] <- NormalizeData(scRNAlist[[i]])
  
  # 查找样本中的高变基因，以便在后续步骤中更好地捕捉数据中的主要信息 scRNAlist[[1]] <- FindVariableFeatures(scRNAlist[[1]])
  scRNAlist[[i]] <- FindVariableFeatures(scRNAlist[[i]])
  
  # 对数据进行缩放，以确保各基因的表达水平在相同的尺度上  scRNAlist[[1]] <- ScaleData(scRNAlist[[1]])
  scRNAlist[[i]] <- ScaleData(scRNAlist[[i]])
  
  # 通过主成分分析 (PCA) 进行数据降维，提取主要的变异信息  scRNAlist[[1]] <- RunPCA(scRNAlist[[1]])
  scRNAlist[[i]] <- RunPCA(scRNAlist[[i]])
  
  # 构建最近邻网络（FindNeighbors）并执行聚类分析（FindClusters），为每个细胞分配一个聚类标签
  # scRNAlist[[1]] <- FindNeighbors(scRNAlist[[1]], dims = 1:10)  scRNAlist[[1]] <- FindClusters(scRNAlist[[1]], resolution = 0.4)
  scRNAlist[[i]] <- FindNeighbors(scRNAlist[[i]], dims = 1:10)
  scRNAlist[[i]] <- FindClusters(scRNAlist[[i]], resolution = 0.4)
  
  # 运行 UMAP 降维以便进行可视化，帮助观察聚类和双细胞检测结果  scRNAlist[[1]] <- RunUMAP(scRNAlist[[1]], dims = 1:10)
  scRNAlist[[i]] <- RunUMAP(scRNAlist[[i]], dims = 1:10)
  
  # 步骤 1: 选择最优 pK 值，通过扫描多个 pK 参数来计算不同条件下的双细胞检测指标
  # 使用 paramSweep 执行 pK 参数扫描，并生成参数列表 sweep.res.list   sweep.res.list <- paramSweep(scRNAlist[[1]], PCs = 1:10, sct = FALSE)
  sweep.res.list <- paramSweep(scRNAlist[[i]], PCs = 1:10, sct = FALSE)
  
  # 使用 summarizeSweep 汇总扫描结果，得到不同 pK 值下的双细胞检测统计指标 sweep.stats <- summarizeSweep(sweep.res.list, GT = FALSE)
  sweep.stats <- summarizeSweep(sweep.res.list, GT = FALSE)
  
  # 从扫描统计中选择 BCmetric 指标的最大值对应的 pK 值作为最佳 pK
  bcmvn <- find.pK(sweep.stats)    #显示NULL是正常的
  pk_optimal <- as.numeric(bcmvn[which.max(bcmvn$BCmetric), "pK"])  # 提取最佳 pK 值
  
  # 步骤 2: 估算双细胞数量，依据期望的双细胞比例计算样本中的预期双细胞数量  nExp_poi <- round(doublet_rate * ncol(scRNAlist[[1]]))
  nExp_poi <- round(doublet_rate * ncol(scRNAlist[[i]]))
  
  # 步骤 3: 使用 DoubletFinder 识别双细胞，根据 pN 和最佳 pK 值检测双细胞
  scRNAlist[[i]] <- doubletFinder(    #调用doubletfinder函数会生成"DF.classifications_"，位于meta.data
    scRNAlist[[i]], PCs = 1:10, pN = 0.25, pK = pk_optimal, 
    nExp = nExp_poi, reuse.pANN = FALSE, sct = FALSE
  )
  
#  scRNAlist[[1]] <- doubletFinder(    #调用doubletfinder函数会生成"DF.classifications_"，位于meta.data
#    scRNAlist[[1]], PCs = 1:10, pN = 0.25, pK = pk_optimal, 
#    nExp = nExp_poi, reuse.pANN = FALSE, sct = FALSE
#  )
  
  # 获取生成的双细胞分类列名，通常以 "DF.classifications_" 开头，并包含特定的 pK 和 nExp 参数信息
  classification_column <- colnames(scRNAlist[[i]]@meta.data)[grepl("DF.classifications_", colnames(scRNAlist[[i]]@meta.data))]
 
  # classification_column <- colnames(scRNAlist[[1]]@meta.data)[grepl("DF.classifications_", colnames(scRNAlist[[1]]@meta.data))]  
  # 打印获取的双细胞分类列名，用于确认每个样本正确获取到分类信息
  print(paste("DoubletFinder classification column for sample", i, ":", classification_column))
  # print(paste("DoubletFinder classification column for sample", 1, ":", classification_column))
  
  # 使用 FetchData 函数获取列数据，并将其转换为 vector 格式——为了保持格式一致
  scRNAlist[[i]]@meta.data$class_col <- as.vector(FetchData(scRNAlist[[i]], vars = classification_column)[,1])
  
  # 步骤 4: 筛选出非双细胞（即“Singlet”），使用 subset 函数仅保留被标记为 Singlet 的细胞
  # 使用新列进行筛选,
  scRNAlist_filtered[[i]] <- subset(scRNAlist[[i]], subset = class_col == "Singlet")

}
# 备注：
# - doublet_rate 是设定的双细胞比例，影响 nExp 的计算
# - pk_optimal 是经过 pK 扫描选出的最优 pK 值
# - doubletFinder_v3 标记双细胞，并根据 pANN 分数判断细胞类型

# 可视化过滤后的 UMAP，检查双细胞去除效果——放在循环完成之后吧
DimPlot(scRNAlist_filtered[[1]], reduction = "umap", group.by = "sample_names") +
  ggtitle(paste("UMAP after doublet filtering for sample", sample_names[1]))


########################################################################################################################################
# 单次验证过的细胞流程
# 设置期望的双细胞比例
doublet_rate <- 0.075  # 假设双细胞比例为 7.5%

# 选择第一个样本进行调试
sample_index <- 1  # 使用第一个样本，scRNAlist[[1]]

# 数据标准化和特征选择
scRNAlist[[sample_index]] <- NormalizeData(scRNAlist[[sample_index]])
scRNAlist[[sample_index]] <- FindVariableFeatures(scRNAlist[[sample_index]])
scRNAlist[[sample_index]] <- ScaleData(scRNAlist[[sample_index]])

# 降维分析 - PCA
scRNAlist[[sample_index]] <- RunPCA(scRNAlist[[sample_index]])

# 找到最近邻细胞并进行聚类分析
scRNAlist[[sample_index]] <- FindNeighbors(scRNAlist[[sample_index]], dims = 1:10)
scRNAlist[[sample_index]] <- FindClusters(scRNAlist[[sample_index]], resolution = 0.4)

# 运行 UMAP 可视化
scRNAlist[[sample_index]] <- RunUMAP(scRNAlist[[sample_index]], dims = 1:10)

# 步骤 1: 选择最优 pK 值
# 扫描多个 pK 参数以确定最佳值
sweep.res.list <- paramSweep(scRNAlist[[sample_index]], PCs = 1:10, sct = FALSE)
sweep.stats <- summarizeSweep(sweep.res.list, GT = FALSE)
bcmvn <- find.pK(sweep.stats)

# 从 BCmetric 指标中选择最佳 pK（即 BCmetric 的最大值）
pk_optimal <- as.numeric(bcmvn[which.max(bcmvn$BCmetric), "pK"])
print(paste("Optimal pK:", pk_optimal))  # 输出最优 pK 值

# 步骤 2: 估算双细胞数量
# 根据实验设计和经验，计算期望双细胞数
nExp_poi <- round(doublet_rate * ncol(scRNAlist[[sample_index]]))
print(paste("Expected doublets:", nExp_poi))  # 输出预计的双细胞数量

# 步骤 3: 使用 DoubletFinder 识别双细胞
# 运行双细胞识别并标记“Singlet”或“Doublet”
scRNAlist[[sample_index]] <- doubletFinder(
  scRNAlist[[sample_index]], PCs = 1:10, pN = 0.25, pK = pk_optimal, 
  nExp = nExp_poi, reuse.pANN = FALSE, sct = FALSE
)

# 检查 metadata 中是否生成了双细胞分类列
head(scRNAlist[[sample_index]]@meta.data)

# 步骤 4: 筛选出非双细胞（即“Singlet”）
# 创建新的 Seurat 对象仅包含非双细胞
scRNAlist_filtered[[sample_index]] <- subset(scRNAlist[[sample_index]], subset = DF.classifications_0.25_pK == "Singlet")

# 可视化过滤后的 UMAP，检查双细胞去除效果
DimPlot(scRNAlist_filtered[[sample_index]], reduction = "umap", group.by = "sample_names") +
  ggtitle(paste("UMAP after doublet filtering for sample", sample_names[sample_index]))


# 放在步骤3之后，
# 获取生成的双细胞分类列名（通常以 "DF.classifications_" 开头，后面带有参数信息）
classification_column <- colnames(scRNAlist[[sample_index]]@meta.data)[grepl("DF.classifications_", colnames(scRNAlist[[sample_index]]@meta.data))]
print(paste("DoubletFinder classification column:", classification_column))  # 打印出用于分类的列名

# 可视化：绘制按 Singlet 和 Doublet 分类的 UMAP，赋予不同颜色
DimPlot(scRNAlist[[sample_index]], reduction = "umap", group.by = classification_column) +
  scale_color_manual(values = c("Singlet" = "blue", "Doublet" = "red")) +
  ggtitle(paste("UMAP showing Singlets vs Doublets for sample", sample_names[sample_index]))


# 重新检查过滤后的数据
# 使用VlnPlot再次检查过滤后的数据，确保过滤效果良好。
VlnPlot(scRNAlist_filtered[[1]], features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3)



###########################################################################################################################
###########################################################################################################################
###########################################################################################################################
#二、对20人数据进行整合























