@@@@#上次没注释完，下次继续注释。下次打开电脑时，进入Linux的R，输入指令，加载上次的结果，恢复之前的工作空间。一次不要复制太多
#先激活R8，进入R
conda activate R8
R

#在Rresult里新建数据集2
#加载所需的包，以下7行代码一起复制
library(Seurat)
library(ggplot2)
library(Matrix)
library(dplyr)

#自动注释细胞类型工具
library(SingleR)
library(celldex)

#注释基因类型，标注非编码RNA
library(biomaRt)

#加载上次的对象，改数据集名称
load("/root/Rresult/2/R_workspace1.RData")




@@@新的一轮数据集注释
#先激活R8，进入R
conda activate R8
R

#在Rresult里新建数据集2
#加载所需的包，以下7行代码一起复制
library(Seurat)
library(ggplot2)
library(Matrix)
library(dplyr)


#自动注释细胞类型工具
library(SingleR)
library(celldex)

#注释基因类型，标注非编码RNA
library(biomaRt)


###########################################################################################################################
###########################################################################################################################
###########################################################################################################################
#一、导入数据 质量控制



###########################################################################################################################
# 1. 读取数据
#   设置文件夹
data_dir <- c("/root/database2/result1/2/09/SRR13911909/outs/filtered_feature_bc_matrix",
              "/root/database2/result1/2/10/SRR13911910/outs/filtered_feature_bc_matrix"
              )



###########################################################################################################################
#   读取数据
# 2. 定义样本名称，用于标记每个样本，为了方便后续分析，在此将一个人的多个样本命名
# 数据集编号,head(sample_names),可以查看有没有改成功
#删除特定聚类的细胞——invert = TRUE 参数表示保留除了指定聚类之外的所有其他细胞
sample_names <- c("SRR13911909","SRR13911910")
exp_names <- c("2","2")




################################################################################################################3-4都直接复制，要在开始菜单打开xming，等待图片传输，右下角出现图标就算打开了
# 3. 导入数据并创建Seurat对象，同时保留样本标识符
# 创建一个空的列表用于存储各样本的Seurat对象
scRNAlist <- list()

#循环创建对象
for (i in 1:length(data_dir)) {
  counts <- Read10X(data.dir = data_dir[i])    #把所有内容用10X方式读取
  #创建空列表，在列表中逐个创建对象，同时做一定的筛选
  scRNAlist[[i]] <- CreateSeuratObject(counts = counts, min.cells = 3, min.features = 200)
  # 添加样本标识符到metadata
  scRNAlist[[i]]$orig.ident <- sample_names[i]
  scRNAlist[[i]]$exp_names <- exp_names[i]  # 添加样本信息，用于后续批次效应校正
  
  # 计算线粒体基因百分比
  scRNAlist[[i]][["percent.mt"]] <- PercentageFeatureSet(scRNAlist[[i]], pattern = "^MT-")
}

################################################################################################################
# 4. 逐个检查列表中每个对象的情况，添加质量控制步骤，特别关注非编码 RNA

# 生成质量控制的可视化图
VlnPlot(scRNAlist[[1]], features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3)
# 在文档中记录你选择的参数，最后出现warning是正常，error是出问题



# 5. 再次数据过滤，整个5一起跑
# 根据以下标准过滤低质量的细胞：
# - nFeature_RNA：基因数量，即检测到的特征数量。用于过滤低表达或低质量细胞。
# - nCount_RNA：每个细胞中的总RNA分子数。用于过滤异常高或低RNA分子数的细胞。
# - percent.mt：线粒体基因的表达比例。用于过滤线粒体基因表达过高的细胞。

# 通常，nFeature_RNA设置下限为200（排除低质量细胞）和上限为2500-3000（排除可能的双细胞），
# percent.mt一般设置上限为5%或10%（排除线粒体基因表达过高的细胞）。

# 创建列表存储过滤后数据
scRNAlist_filtered <- list()

# 循环过滤数据——在文档中记录你选择的参数，注意！指标要记在细胞注释文档里；下限不用改。。
for (i in 1:length(scRNAlist)) {
  scRNAlist_filtered[[i]] <- subset(scRNAlist[[i]], subset = nFeature_RNA > 200 & nFeature_RNA < 3000 
                                    & percent.mt < 14 & nCount_RNA > 500 & nCount_RNA < 10000)
}
# 重新检查过滤后的数据
# 使用VlnPlot再次检查过滤后的数据，确保过滤效果良好。
VlnPlot(scRNAlist_filtered[[1]], features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3)



#################################################################################################################
#################################################################################################################
#################################################################################################################
# 二、数据处理与整合，不用改一起复制


# 1. 逐个标准化、选择高变异基因并进行数据缩放
for (i in 1:length(scRNAlist_filtered)) {
  # 数据归一化
  scRNAlist_filtered[[i]] <- NormalizeData(scRNAlist_filtered[[i]], normalization.method = "LogNormalize", scale.factor = 10000)
  
  # 选择高变异基因
  scRNAlist_filtered[[i]] <- FindVariableFeatures(scRNAlist_filtered[[i]], selection.method = "vst", nfeatures = 3000)
  
  # 打印当前对象的处理进度
  print(paste("Processed sample:", sample_names[i]))
}


#################################################################################################################
#################################################################################################################
#################################################################################################################
# 三、CCA整合同一批次的实验，不用改一起复制（单个数据只复制第五行，多个数据复制前四行）

  
  # 1. 选择用于整合的特征
features <- SelectIntegrationFeatures(object.list = scRNAlist_filtered, nfeatures = 2000)
  
  # 2. 查找整合锚点
anchors <- FindIntegrationAnchors(object.list = scRNAlist_filtered, anchor.features = features, reduction = "cca")
  
  # 3. 执行数据整合
combined_data <- IntegrateData(anchorset = anchors)

# 4.换个名字，同时不修改原始数据
seurat_obj <- combined_data


#5.如果是单个数据
seurat_obj <- scRNAlist_filtered[[1]]


#################################################################################################################
#################################################################################################################
#################################################################################################################
# 四、细胞聚类与注释，0-2全部直接复制

#数据标准化

# 0 数据标准化
seurat_obj <- ScaleData(seurat_obj, features = rownames(seurat_obj))

# 1 主成分分析（PCA）
# RunPCA函数执行主成分分析（PCA），这是常见的降维方法，用于捕捉数据中的主要变异方向。
# 这里基于之前选择的高变异基因进行PCA分析。
seurat_obj <- RunPCA(seurat_obj, features = VariableFeatures(object = seurat_obj))

# 2 选择有意义的主成分数
# ElbowPlot函数生成“肘部图”，帮助确定用于下游分析的最佳主成分数量。
# 在图中，拐点处的主成分通常表示对数据变异的解释最有力。
ElbowPlot(seurat_obj)   

# 3 最近邻居查找——是为了聚类分析，3-6全部复制
# FindNeighbors函数基于PCA降维结果，计算细胞之间的距离，从而确定每个细胞的邻居。
# dims参数表示使用前n个主成分进行邻居查找。
seurat_obj <- FindNeighbors(seurat_obj, dims = 1:5)   # 记录选择了几个主成分，10是向下的拐点，需要改


# 4 聚类分析————尝试提高分辨度？？？
# FindClusters函数执行基于邻居信息的聚类分析，将细胞分成不同的聚类群体。
# resolution参数控制聚类的颗粒度，值越大，聚类越细致。
seurat_obj <- FindClusters(seurat_obj, resolution = 1.0)

# 5 UMAP降维和可视化
# RunUMAP函数基于聚类结果进行UMAP降维，将高维数据映射到低维空间，以便进行可视化。
# UMAP是一种常用的降维方法，能够很好地保留局部结构，便于细胞群体的可视化。
seurat_obj <- RunUMAP(seurat_obj, dims = 1:5, n.neighbors = 30, min.dist = 0.2)

# 6 绘制UMAP图——————绘制细胞聚类图
# DimPlot函数生成UMAP降维图，其中每个点表示一个细胞，颜色表示不同的聚类群体。
# 生成 UMAP 图 
umap_plot <- DimPlot(seurat_obj, reduction = "umap", label = TRUE, pt.size = 0.5) 
# 保存图片为 PNG 文件 
ggsave("/root/Rresult/2/umap_plot.png", plot = umap_plot, width = 8, height = 6, dpi = 300) 
#2要改成数据集编号





#################################################################################################################
#################################################################################################################
#################################################################################################################
# 五、自动注释细胞类型，初步处理，作为手动注释的参考，7改一下，1-7全复制，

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
ggsave("/root/Rresult/2/umap_plot2.png", plot = umap_plot2, width = 20, height = 15, dpi = 800) 

#传输细胞聚类的图片到本地
#传回分析结果，在wsl上输入.在d盘新建文档命名为数据集2，改2个2
rsync -avz -e 'ssh -p 2070' root@<SERVER_IP>:/root/Rresult/2/umap_plot.png /mnt/d/Rresult/2/


#################################################################################################################
#################################################################################################################
#################################################################################################################
# 六、 对每一个对象进行基因注释

# 连接到Ensembl的人类基因注释数据库，单独走这步
ensembl <- useEnsembl(biomart = "genes", dataset = "hsapiens_gene_ensembl")


# 根据基因名进行注释，以下直接复制到两行##处
# 提取所有基因名——添加：同时给 gene_list 添加一个顺序编号，之后可以按顺序编号合并注释数据

# 以下基因注释的代码太长了，R会话无法粘贴，选择用  source("/root/anno.R")      
#以下两个单行井号间不用复制
# 已经将代码复制到文件中，直接执行注释中的命令
################################################################################################################
# 提取RNA中所有基因的名称
gene_list <- rownames(seurat_obj[["RNA"]])   # 提取RNA中的所有基因名称
  
  # 添加顺序编号
gene_df <- data.frame(gene_name = gene_list, order = 1:length(gene_list))
  
  
  # 区分gene_list为基因ID和基因名称两份
  # 使用正则表达式区分基因名（gene_name）和Ensembl基因ID（ENSG）
# 提取seurat的基因名称
gene_list <- rownames(seurat_obj) 

# 添加顺序编号
gene_df <- data.frame(gene_name = gene_list, order = 1:length(gene_list))

# 区分gene_list为基因ID和基因名称两份
# 使用正则表达式区分基因名（gene_name）和Ensembl基因ID（ENSG）
gene_ids <- gene_df[grep("^ENSG", gene_df$gene_name), ]  # 基因ID
gene_names <- gene_df[grep("^ENSG", gene_df$gene_name, invert = TRUE), ]  # 基因名称

# 设置查询批次
batch_size <- 500  # 每批查询500个基因，避免查询限制

### 查询Ensembl基因ID
if (nrow(gene_ids) > 0) {
  ensg_results <- data.frame()  # 创建空数据框-用于存储ENSG基因ID的注释结果
  
  # 批量循环处理所有基因ID
  for (i in seq(1, nrow(gene_ids), by = batch_size)) {
    # 获取当前批次的基因ID
    batch_ids <- gene_ids$gene_name[i:min(i + batch_size - 1, nrow(gene_ids))]
    
    # 使用基因ID进行注释查询
    annotated_batch <- getBM(
      attributes = c("ensembl_gene_id", "external_gene_name", "description", "chromosome_name", 
                     "start_position", "end_position", "gene_biotype"),  # 加入gene_biotype
      filters = "ensembl_gene_id",    #筛选项选择ID
      values = batch_ids,
      mart = ensembl
    )
    
    # 将查询结果存储到结果数据框中——rbind 合并函数
    ensg_results <- rbind(ensg_results, annotated_batch)
  }
  
  # 将注释结果合并回 gene_ids，保持 order 列
  gene_ids <- merge(gene_ids, ensg_results, by.x = "gene_name", by.y = "ensembl_gene_id", all.x = TRUE)
  
  # 根据 order 列进行排序，确保顺序保持不变
  gene_ids <- gene_ids[order(gene_ids$order), ]
}

### 查询基因名称
if (nrow(gene_names) > 0) {
  gene_name_results <- data.frame()  # 用于存储基因名称的注释结果
  
  # 批量循环处理所有基因名称
  for (i in seq(1, nrow(gene_names), by = batch_size)) {
    # 获取当前批次的基因名称
    batch_names <- gene_names$gene_name[i:min(i + batch_size - 1, nrow(gene_names))]
    
    # 使用基因名称进行注释查询
    annotated_batch <- getBM(
      attributes = c("ensembl_gene_id", "external_gene_name", "description", "chromosome_name", 
                     "start_position", "end_position", "gene_biotype"),  # 加入gene_biotype
      filters = "external_gene_name",
      values = batch_names,
      mart = ensembl
    )
    
    # 将查询结果存储到结果数据框中
    gene_name_results <- rbind(gene_name_results, annotated_batch)
  }
  
  # 将注释结果合并回 gene_names，保持 order 列
  gene_names <- merge(gene_names, gene_name_results, by.x = "gene_name", by.y = "external_gene_name", all.x = TRUE)
  
  # 根据 order 列进行排序，确保顺序保持不变
  gene_names <- gene_names[order(gene_names$order), ]
}

# 确保 gene_names 和 gene_ids 有相同的列
missing_cols_in_gene_names <- setdiff(names(gene_ids), names(gene_names))
missing_cols_in_gene_ids <- setdiff(names(gene_names), names(gene_ids))

# 为 gene_names 添加缺失的列，并填充 NA
if (length(missing_cols_in_gene_names) > 0) {
  gene_names[missing_cols_in_gene_names] <- NA
}

# 为 gene_ids 添加缺失的列，并填充 NA
if (length(missing_cols_in_gene_ids) > 0) {
  gene_ids[missing_cols_in_gene_ids] <- NA
}

# 合并 gene_names 和 gene_ids 的注释结果
all_genes_annotated <- rbind(gene_names, gene_ids)

# 按 order 列排序，确保原始顺序
all_genes_annotated <- all_genes_annotated[order(all_genes_annotated$order), ]

# 将基因注释数据保存到 Seurat 对象的 misc slot 中
seurat_obj[["RNA"]]@misc$gene_annotation <- all_genes_annotated

#截止到这里，是封装的命令
##############################################################################################

  


##############################################################################################
##############################################################################################
# 查看基因注释数据的前几行————————由于是同一个实验的数据，所以基因行名一样，所以基因注释一样，不用担心
head(seurat_obj[["RNA"]]@misc$gene_annotation)



# 这里可以查看这个数据集有哪些非编码RNA

# 获取基因注释数据，前4行一起复制
gene_annotation <- seurat_obj[["RNA"]]@misc$gene_annotation

# 筛选 gene_biotype 中包含 "RNA" 的基因
rna_genes <- gene_annotation[grep("RNA", gene_annotation$gene_biotype, ignore.case = TRUE), ]

# 统计 gene_biotype 中每种 "RNA" 类型的数量
rna_biotype_counts <- table(rna_genes$gene_biotype)

# 查看 gene_biotype 和对应的数量
rna_biotype_counts

# 保存分析对象——此时保存的是整个项目的数据，2要改
save.image(file = "/root/Rresult/2/R_workspace1.RData")








#############################################################################################################################
# 保存表达矩阵
# 提取 integrated 数据槽中的表达矩阵，2行一起复制
expr_matrix <- as.matrix(seurat_obj@assays$integrated@data)

# 将表达矩阵导出为 TSV 格式，要改数据集名称
write.table(expr_matrix, file = "/root/Rresult/2/integrated_expression_matrix.tsv", sep = "\t", quote = FALSE, col.names = NA)








#################################################################################################################
#################################################################################################################
#################################################################################################################
# 七、 手动注释细胞——————标记基因分析+可视化标记基因——————下面开始单个对象了



# 7.1 标记基因分析——————这个也需要载入数据，改个数据集名字然后复制一段
# FindAllMarkers函数识别每个聚类的特征基因（即标记基因），这些基因在特定聚类中的表达量显著高于其他聚类。
# only.pos参数表示只考虑上调基因，min.pct设置基因在细胞中的最小表达比例，logfc.threshold设置最小对数折叠变化。
cluster_markers <- FindAllMarkers(seurat_obj, only.pos = FALSE , min.pct = 0.2, logfc.threshold = 0.45)

# 将cluster_markers结果写入CSV文件
write.csv(cluster_markers, file = "/root/union/photo/cluster_markers1.csv", row.names = FALSE)



#传回分析结果，用wsl，要改数据集名称
rsync -avz -e 'ssh -p 2070' root@<SERVER_IP>:/root/Rresult/2/umap_plot2.png /mnt/d/Rresult/2/




##################################################################################################################################
##################################################################################################################################
##################################################################################################################################
# 手动注释细胞的辅助工具


# 3.8 可视化标记基因——————————这个用来辅助确定细胞类型
# 使用FeaturePlot函数可视化特定基因在UMAP上的表达情况。

# 这有助于确定特定基因在不同细胞群体中的表达模式，从而推断细胞类型。
FeaturePlot(seurat_obj, features = c("CD4")  )
# 替换为实际基因名	CD3-, NCAM1, NKG7, GZMB,


# DC 细胞
FeaturePlot(seurat_obj, features = c("CD11c","CD123","HLA-DR","CD80","CD86")  )




# 用画图来快速筛选细胞类型，要打开xming，在R里面输入，而不是Linux。。如果XMING不能用，打开http://<SERVER_IP>:3070/   用root登录，加载很慢
@@@#在Rresult里新建数据集2
#加载所需的包，以下7行代码一起复制
library(Seurat)
library(ggplot2)
library(Matrix)
library(dplyr)

#自动注释细胞类型工具
library(SingleR)
library(celldex)

#注释基因类型，标注非编码RNA
library(biomaRt)

#改数据集名称
load("/root/Rresult/2/R_workspace1.RData")


# （1） helper T cells类别
FeaturePlot(seurat_obj, features = c("CD3","CD4","IFN-gamma","IL-4","CCR4","CCR6","CD146","CD45","CD62L","CXCR3","IL-17","IL17Ra","Leu-3a"))

# （2） 记忆系列
# 2.1 Central memory T cell
FeaturePlot(seurat_obj, features = c("CD4","CD8","CD27","CD45RA","CD62L")  )

# 2.2 Effector memory T cell
FeaturePlot(seurat_obj, features = c("CD4","CD8","CD27","CD45RA","CD62L")  )

# 2.3 CD4+ memory T cell
FeaturePlot(seurat_obj, features = c("CD27","CCR7","IL7R")  )

# 2.4 Effector CD8+ memory T (Tem) cell
FeaturePlot(seurat_obj, features = c("CX3CR1","FCGR3A","GZMK","PDCD1","DUSP4")  )

# （3）效应T细胞
# 效应T细胞和记忆T细胞在功能上具有延续性，效应T细胞可以在免疫反应结束后转变为记忆T细胞。
FeaturePlot(seurat_obj, features = c("CD4","CD8","CD27","CD45RA","CD62L")  )




# （4）一般T细胞
# 4.1 CD4-CD28- T cell  CD4-CD28+ T cell
FeaturePlot(seurat_obj, features = c("BCL2","CD18","CD25","CD30","CD45RA","CD57","CD95","Perforin")  )

# 4.2 CD4+ T cell
FeaturePlot(seurat_obj, features = c("CD4","CTLA4","FOXP3","GLUT1","IL2RA","LTB")  )

# 4.3 CD8+ T cells
FeaturePlot(seurat_obj, features = c("CD4","CD8","CD8A","CD8B","CD3D","GZMK","NKG7")  )

# （5）Naive CD4+ T cell
FeaturePlot(seurat_obj, features = c("ABLIM1","CCR7","ACTN1","C1orf162","C6orf48","CD55","EEF1B2","EIF3L","SELL","TCF7")  )

# （6）Naive CD8+ T cell


# （7）调节性T细胞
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


# （8）B cells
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










#先看看D-Rresult-数据集2里singleR的中的注释结果

#######################################################################################################
#  查看聚类特征集的手段，这些在Linux里输入，而不是R。。root@Kaiwen-Fang:~/Rresult/2#
# 这有助于确定特定基因在不同细胞群体中的表达模式，从而推断细胞类型。画图# 用画图来快速筛选细胞类型，要打开xming，在R里面输入，而不是Linux。。如果XMING不能用，打开http://<SERVER_IP>:3070/   用root登录，加载很慢
FeaturePlot(seurat_obj, features = c("CD4")  )

# 筛选聚落基因 grep ',\"1\",' cluster_markers.cs，改成聚落编号1、2、3，可以全部复制下来问GPT，分辨是什么细胞：用中文总结：根据以下基因信息，推断其可能是PBMC的哪种具体的细胞类型，注意区分高表达与低表达.这些在# # Linux里输入，而不是R
###   awk -F, '$1 < 0.05 && ($2 > 0.1 || $2 < -0.1 ) && $6 == "\"1\""' cluster_markers100core5new.csv

#   awk -F, '$1 < 0.05 && ($2 > 0) && $6 == "\"4\""' cluster_markers4new.csv
#   awk -F, '$1 < 0.05 && ($2 > 0) && $6 == "\"36\""' allage_markers_CD4+Tcell.csv | sort -t, -k2,2nr

#   awk -F, '$6 == "\"1\""' age4_5_markers_CD4+Tcell.csv | sort -t, -k2,2nr

# awk -F, '($6 == "\"1\"") && ($2 > 2) && ($1 < 0.05) && ($5 < 0.05) && (($3 - $4) > 0.1)' allage_markers_CD4+Tcell.csv | sort -t, -k2,2nr


#  awk -F, '$1 == "\"TALAM1\""' age5_1_markers_CD4+Tcell.csv 











#   awk -F, '$6 == "\"8\""' cluster_markers45.csv

# 增加筛选基因名称功能，改数据集名称和基因名称
#   awk -F, '$1 < 0.05 && ($2 > 0.5 || $2 < -0.5) && $6 == "\"10\"" && $7 == "\"CD\""' cluster_markers.csv

# 筛选含有名称的，含有G的（不优先用，cellmarker说低表达时可以用）
# awk -F, '$1 < 0.05 && ($2 > 0.1 || $2 < -0.1) && $6 == "\"23\"" && index($7, "CD16")' cluster_markers.csv


#放到数据集2的目录用。优先用这个指令，“CD”是要筛选的包含CD的基因名称。优先对比原文，原文没有再看cellmarker。这是第一个方法，如果验证不了，再用画图第二个方法。但有时先画图速度更快（画图只适合CD4 CD8）
#出现singleR预测是CD 系列，就直接查看有多少CD 基因，因为很有特征.数据集改成2
awk -F, '$1 < 0.05 && ($2 > 0.1) && $6 == "\"24\"" && index($7, "IL3RA")' cluster_markers100core5new.csv
awk -F, '$1 < 0.05 && ($2 > 0.1) && $6 == "\"24\"" && index($7, "FCER1A")' cluster_markers.csv
awk -F, '$1 < 0.05 && ($2 > 0.1) && $6 == "\"21\"" && index($7, "GZMB")' cluster_markers.csv
awk -F, '$1 < 0.05 && ($2 > 0.1) && $6 == "\"21\"" && index($7, "GZMB")' cluster_markers.csv

#CD14, CSTA, CXCL8, S100A8, S100A9, VCAN

#实在没办法了，找找细胞高表达哪些，然后输入到cellmarker里面，看看是什么细胞



###############################################################################################################
###############################################################################################################
###############################################################################################################
# 导出注释完的对象



#按照聚落命名
# 查看当前聚类情况，在R里面输入
table(Idents(seurat_obj))

#删除特定聚类的细胞——invert = TRUE 参数表示保留除了指定聚类之外的所有其他细胞。。暂时不需要
seurat_obj <- subset(seurat_obj, idents = c(18,23,29), invert = TRUE)

# 创建聚类到细胞类型的映射，从0到最后，每个聚类的细胞类型，命名按照记事本中的规范
cell_types <- c("NK cells","CD8+ T cells","CD4+ T cells","NK cells","Naive T cells","NK cells",
                "CD8+ T cells","Classical Monocytes","Intermediate Monocytes","Classical Monocytes","Dendritic cells","B cells",
                "B cells","CD4+ T cells","NK cells","Megakaryocyte","Monocytes","NK cells","CD8+ T cells","Erythroblast",
                "Classical Monocytes","NK cells","Dendritic cells","Classical Monocytes","Dendritic cells")



  #"Naive T cells","Naive T cells","Monocytes","CD4+ T cells","B cells","B cells",
  #              "CD8+ T cells","Naive CD4+ T cells","CD8+ T cells","T helper cells","NK cells","Monocytes",
   #             "CD8+ T cells","CD4+ T cells","Monocytes","Monocytes","NK cells","Monocytes","B cells","Classical Monocytes"
    #            "Dendritic cells","Intermediate Monocytes","Megakaryocyte","Erythroblast"
     #           )

#命名规范  "T helper cells",
#"B cells", "Naive CD4+ T cells", "Naive CD8+ T cells","NK cells","Memory T cells","CD8+ T cells",
#"T helper cell","Memory T cells","B cells","Naive CD4+ T cells","T helper2 (Th2) cell","CD8+ T cells",
#"CD8+ T cells","CD8+ T cells","NK cells","CD4+ memory T cells","Monocytes","Naive CD8+ T cells",
#"Dendritic cells","NK cells"
#"Regulatory T (Treg) cells",
#"Dendritic cells", "CD8+ T cells","NK cells","CD4+ T memory cells","Monocytes","CD4+ T cells",
#"NK cells","B cells","NK cells","CD4+ T memory cells"

#直接复制
#names(cell_types) <- levels(seurat_obj)

# 将聚类转换为细胞类型，两句不需要改直接复制
#seurat_obj <- RenameIdents(seurat_obj, cell_types)

# 查看当前聚类情况——是不是改成细胞类型了。成功后显示的是细胞类型＋数量
#  table(Idents(seurat_obj))







# 1_50

# 定义键值对向量，格式为“聚落编号=细胞类型”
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
# 一共8种  8个服务器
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

# 创建聚落编号和细胞类型的对应向量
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




# 查看当前聚类情况，在R里面输入
table(Idents(seurat_obj))

#删除特定聚类的细胞——invert = TRUE 参数表示保留除了指定聚类之外的所有其他细胞。。暂时不需要
seurat_obj <- subset(seurat_obj, idents = c(9,22,23,24,26,27,28,30,31,35,36,37,39,40,41), invert = TRUE)

# 备份一个
seurat_obj@meta.data$seurat_clusters_backup <- seurat_obj@meta.data$seurat_clusters
# 将 `seurat_clusters` 的因子转为字符（确保索引一致）
seurat_obj@meta.data$seurat_clusters_backup <- as.character(seurat_obj@meta.data$seurat_clusters_backup)


# 创建一个新的列 `celltype1`，用于存储细胞类型
seurat_obj@meta.data$celltype1 <- NA
seurat_obj@meta.data$celltype2 <- NA
seurat_obj@meta.data$celltype3 <- NA
seurat_obj@meta.data$celltype4 <- NA

# 遍历 `seurat_clusters` 列，为每个细胞分配细胞类型
seurat_obj@meta.data$celltype1 <- cluster_to_celltype1[as.character(seurat_obj@meta.data$seurat_clusters_backup)]
seurat_obj@meta.data$celltype2 <- cluster_to_celltype2[as.character(seurat_obj@meta.data$seurat_clusters_backup)]
seurat_obj@meta.data$celltype3 <- cluster_to_celltype3[as.character(seurat_obj@meta.data$seurat_clusters_backup)]
seurat_obj@meta.data$celltype4 <- cluster_to_celltype4[as.character(seurat_obj@meta.data$seurat_clusters_backup)]

str(seurat_obj@meta.data)

DimPlot(seurat_obj, reduction = "umap", group.by = "exp_names")
###############################################################################################################






#################################################################################################################
#################################################################################################################
#导出项目需要的信息，复制到一行#上面，不用改
# 首先将UMAP坐标信息添加到meta.data中
umap_coordinates <- as.data.frame(seurat_obj@reductions$umap@cell.embeddings)
# 将UMAP坐标添加到meta.data
seurat_obj@meta.data$UMAP_1 <- umap_coordinates[, 1]
seurat_obj@meta.data$UMAP_2 <- umap_coordinates[, 2]

# 提取active.ident并将其添加到meta.data中
seurat_obj@meta.data$Cell_Type <- as.character(seurat_obj@active.ident)

# 计算 log10GenesPerUMI 并添加到 meta.data 中
seurat_obj@meta.data$log10GenesPerUMI <- log10(seurat_obj@meta.data$nFeature_RNA / seurat_obj@meta.data$nCount_RNA)

# 提取表达矩阵（integrated）的列名（细胞 ID）
cell_ids <- colnames(seurat_obj@assays$integrated@data)
# 如果一致，则将细胞 ID 添加到 meta.data 中
seurat_obj@meta.data$Cell_ID <- cell_ids

# 提取修改后的 meta.data
meta_data_final <- seurat_obj@meta.data
# 选择需要的列
selected_columns <- meta_data_final[, c("orig.ident",            # 样本ID
                                        "nCount_RNA",           # RNA计数
                                        "nFeature_RNA",         # 基因特征数量
                                        "percent.mt",           # 线粒体基因百分比
                                        "integrated_snn_res.1", # 聚类结果
                                        "SingleR_labels",       # 细胞类型标签
                                        "UMAP_1",               # UMAP1 坐标
                                        "UMAP_2",               # UMAP2 坐标
                                        "Cell_Type",            # 细胞类型
                                        "log10GenesPerUMI",     # log10GenesPerUMI 计算值
                                        "Cell_ID")]             # 细胞 ID


# 检查选定的列是否成功提取
head(selected_columns)

# 将选定的列保存为 TSV 文件，要改2个数据集名称
write.table(selected_columns, file = "/root/Rresult/2/project2meta_data_with_umap_and_celltype.tsv", sep = "\t", quote = FALSE, row.names = FALSE, col.names = TRUE)



seurat_obj2 <- seurat_obj

# 查看当前聚类情况，在R里面输入
table(Idents(seurat_obj2))

#删除特定聚类的细胞——invert = TRUE 参数表示保留除了指定聚类之外的所有其他细胞，改掉c（）里面的细胞名称
seurat_obj2 <- subset(seurat_obj2, idents = c("Megakaryocyte", "Erythroblast"), invert = TRUE)


###############################################################################################################
# 
# 按照 orig.ident 分割 Seurat 对象
seurat_obj_list <- SplitObject(seurat_obj2, split.by = "orig.ident")

# 检查第一个样本的数据 seurat_obj_list[1].。。2_SRR13911909要改为SRR编号，前者的数据集编号，试个几个，能成功就代表全成功
seurat_obj_list[["SRR13911909"]]  

# 检查第二个样本的数据
seurat_obj_list[["SRR13911910"]]        


###############################################################################################################
# 保存分离完的结果
# 保存第一个样本，35_29改为SRR编号，数据集名称也要改
saveRDS(seurat_obj_list[["SRR13911909"]], file = "/root/Rresult/2/seurat_obj_SRR13911909.rds")

# 保存第二个样本
saveRDS(seurat_obj_list[["SRR13911910"]], file = "/root/Rresult/2/seurat_obj_SRR13911910.rds")

# 保存第三个样本，全要保存
saveRDS(seurat_obj_list[["34_29"]], file = "/root/Rresult/34/seurat_obj_34_29.rds")
#  细胞类型标注被存储在 Seurat 对象的 Idents 槽位中

#再保存一下原始的favourite object
save.image(file = "/root/Rresult/2/R_workspace2.RData")



###############################################################################################################
# 提取单样本修改后的 meta.data,需要重复
meta_data_final <- seurat_obj_list[["SRR13911909"]]@meta.data
# 选择需要的列
selected_columns <- meta_data_final[, c("orig.ident",            # 样本ID
                                        "nCount_RNA",           # RNA计数
                                        "nFeature_RNA",         # 基因特征数量
                                        "percent.mt",           # 线粒体基因百分比
                                        "integrated_snn_res.1", # 聚类结果
                                        "SingleR_labels",       # 细胞类型标签
                                        "UMAP_1",               # UMAP1 坐标
                                        "UMAP_2",               # UMAP2 坐标
                                        "Cell_Type",            # 细胞类型
                                        "log10GenesPerUMI",     # log10GenesPerUMI 计算值
                                        "Cell_ID")]             # 细胞 ID


# 检查选定的列是否成功提取，成功标志如下，在两个####之间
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



# 将选定的列保存为 TSV 文件要改名
write.table(selected_columns, file = "/root/Rresult/2/meta_data2.tsv", sep = "\t", quote = FALSE, row.names = FALSE, col.names = TRUE)




# 保存分析对象——此时保存的是整个项目的数据，第一个2要改，是数据集编号
save.image(file = "/root/Rresult/2/R_workspace3.RData")



































