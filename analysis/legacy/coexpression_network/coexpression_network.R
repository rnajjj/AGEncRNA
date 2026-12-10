# 共表达网络分析

# 加载包
library(Seurat)        # 单细胞数据处理
library(WGCNA)         # 共表达网络分析
library(clusterProfiler)  # 功能富集分析
library(org.Hs.eg.db)  # 人类基因注释数据库

# 启用并行计算加速（可选）
enableWGCNAThreads(nThreads = 30)
# disableWGCNAThreads()  # 恢复单线程模式

### -------------------- 1. 数据加载与预处理 -------------------- 
# 读取Seurat对象（假设已包含所有细胞数据）
bcell <- readRDS("/root/union2/tezheng/objzhushiwanbi_geneanno1_50new.rds")

# 提取B细胞子集（根据celltype2标签筛选）
bcell <- subset(bcell, subset = celltype2 == "B cell")

# 设置默认assay为RNA（确保后续操作基于RNA assay）
DefaultAssay(bcell) <- "RNA"

# 数据标准化（WGCNA需要log标准化或SCTransform后的数据）
bcell <- NormalizeData(bcell, normalization.method = "LogNormalize", scale.factor = 10000)

bcell <- FindVariableFeatures(
  bcell, 
  selection.method = "vst", 
  nfeatures = 3000  # 选择需要的高变基因数量，比如2000或3000
)

# 提取高变基因列表
hvg <- VariableFeatures(bcell)
length(hvg)  # 核实一下数量




# 2.1 再次提取标准化后的表达矩阵（行是基因，列是细胞）
expr_matrix <- GetAssayData(bcell, assay = "RNA", layer = "data")


### -------------------- 2. 基因过滤与数据格式转换 -------------------- 
# 过滤低表达基因（保留在至少10个细胞中表达的基因）
keep_genes <- Matrix::rowSums(expr_matrix > 0) >= 10
expr_filtered <- expr_matrix[keep_genes, ]

# 2.3 将“低表达基因过滤”与“高变基因”相结合
#     只保留既通过低表达过滤，又在HVG列表中的基因
common_genes <- intersect(rownames(expr_filtered), hvg)
expr_filtered <- expr_filtered[common_genes, ]
dim(expr_filtered)  # 看看最终剩余基因数量 2740


# 转置矩阵：WGCNA要求行为样本（细胞），列为基因
datExpr <- as.data.frame(t(as.matrix(expr_filtered)))


### -------------------- 3. 构建共表达网络 -------------------- 
# 选择软阈值（power值）
powers <- c(1:20)  # 测试1到20的幂值
sft <- pickSoftThreshold(datExpr, 
                         powerVector = powers, 
                         networkType = "signed",  # 有符号网络（区分正负相关）
                         verbose = 5)

# 自动选择推荐power值（若R²未达0.8，手动选择拐点位置）
beta <- sft$powerEstimate   # 这次是14  10
if (is.na(beta)) {
  beta <- 6  # 若自动选择失败，手动指定（根据sft$fitIndices图表判断）
}

# 构建邻接矩阵（加权相关性矩阵）
adjacency <- adjacency(datExpr, 
                       power = beta, 
                       type = "signed")  # 有符号网络




### -------------------- 4. 识别共表达模块 -------------------- 
# 计算拓扑重叠矩阵（TOM）
TOM <- TOMsimilarity(adjacency, TOMType = "signed")
dissTOM <- 1 - TOM  # 转换为不相似性矩阵

# 层次聚类基因
geneTree <- hclust(as.dist(dissTOM), method = "average")

# 动态剪切法划分模块
dynamicMods <- cutreeDynamic(
  dendro = geneTree, 
  distM = dissTOM,
  deepSplit = 2,           # 控制切割深度（0~4，越大模块越小）
  pamRespectsDendro = FALSE,
  minClusterSize = 30      # 模块最小基因数（可调整）
)

# 为模块分配颜色标签
moduleColors <- labels2colors(dynamicMods)

# 合并高度相似模块（相关系数>0.75）
ME_list <- moduleEigengenes(datExpr, colors = moduleColors)
MEs <- ME_list$eigengenes
MEDiss <- 1 - cor(MEs)
METree <- hclust(as.dist(MEDiss), method = "average")

merge_threshold <- 0.25  # 对应1 - 0.75 = 0.25
merged <- mergeCloseModules(datExpr, 
                            moduleColors, 
                            cutHeight = merge_threshold)
finalModuleColors <- merged$colors



# 一、基于同一模块来提取

# 1.查询非编码RNA的模块颜色
# 所有基因（列名）与finalModuleColors是一一对应的
allGenes <- colnames(datExpr)
# 假设您的非编码RNA基因名是 "lncRNA_X"
idx <- which(allGenes == "TALAM1")
myModuleColor <- finalModuleColors[idx]  # 得到该基因的模块颜色

# 2. 获取同一模块的所有基因
coExprGenes <- allGenes[finalModuleColors == myModuleColor]

# 3. 在模块内部再进行相关性筛选

# 假设您已经得到如下结果
# coExprGenes: 位于与"TALAM1"相同模块的所有基因向量
# datExpr: 行为样本（细胞/样本），列为基因的表达矩阵

# 3.1. 取出 "TALAM1" 的表达向量
targetGene <- "TALAM1"
target_expr <- datExpr[, targetGene]  # 大小: nSamples x 1

# 3.2. 取出该模块内所有基因的表达矩阵
module_expr <- datExpr[, coExprGenes] # 大小: nSamples x nGenesInModule

# 3.3. 计算"TALAM1"与模块内其他基因的皮尔森相关系数
#    cor() 传入 (向量, 矩阵) 时，返回一个相关系数向量
gene_cor <- cor(target_expr, module_expr, method = "pearson", use = "pairwise.complete.obs")

# 如果需要对应的p值，可使用 cor.test()或批量计算:
# 这里演示批量计算p值的方法:
gene_pval <- apply(module_expr, 2, function(exprVec) {
  test_res <- cor.test(target_expr, exprVec, method = "pearson")
  test_res$p.value
})

# 3.4. 结合阈值筛选——假设相关系数绝对值>0.5且p值<0.01
cor_threshold <- 0.2
pval_threshold <- 0.05

selected_idx <- which(abs(gene_cor) > cor_threshold & gene_pval < pval_threshold)
coExprGenes_filtered <- coExprGenes[selected_idx]

# 打印筛选结果
length(coExprGenes_filtered)
head(coExprGenes_filtered)






# 二、直接使用邻接矩阵或TOM矩阵筛选

# 1. 锁定该非编码RNA所在行/列
allGenes <- colnames(datExpr)
idx <- which(allGenes == "TALAM1")

# 2. 从已计算好的 TOM 矩阵中，提取 "TALAM1" 与每个基因的拓扑重叠系数
tomValues <- TOM[idx, ]  # 返回一个向量，对应 "TALAM1" 与所有基因的TOM值

# 3. 两种常见的筛选策略：设定阈值 or 取Top N

## 3A. 按阈值筛选
tom_threshold <- 0.1  # 示例阈值0.1，可根据数据实际分布调整
selectedIdx_thr <- which(tomValues > tom_threshold)
selectedGenes_thr <- allGenes[selectedIdx_thr]

# 查看结果
length(selectedGenes_thr)
head(selectedGenes_thr)

## 3B. 按Top N挑选 (以Top 50为例)
# 先对tomValues做降序排序，找出值最大的那些基因
tom_order <- order(tomValues, decreasing = TRUE)
topN <- 10  # 取前50个TOM值最大的基因
selectedIdx_topN <- tom_order[1:topN]
selectedGenes_topN <- allGenes[selectedIdx_topN]

# 查看结果
length(selectedGenes_topN)
head(selectedGenes_topN)





### -------------------- 5. 模块与表型关联分析 -------------------- 
# 目的：将模块特征基因与表型（如细胞亚群、疾病状态）关联，筛选有生物学意义的模块

# 假设表型数据为细胞所属亚群（从Seurat中提取）
pheno_data <- bcell@meta.data$agegroup  # 替换为你的表型列名

# 计算模块特征基因（Module Eigengene, ME）
MEs <- moduleEigengenes(datExpr, colors = finalModuleColors)$eigengenes

# 计算ME与表型的相关系数和p值
moduleTraitCor <- cor(MEs, 
                      as.numeric(factor(pheno_data)),  # 将表型转为数值
                      use = "pairwise.complete.obs")
moduleTraitPvalue <- corPvalueStudent(moduleTraitCor, 
                                      nSamples = nrow(datExpr))

# 可视化关联热图
textMatrix <- paste(signif(moduleTraitCor, 2), "\n(",
                    signif(moduleTraitPvalue, 1), ")", sep = "")
par(mar = c(6, 8.5, 3, 3))
labeledHeatmap(Matrix = moduleTraitCor,
               xLabels = "Phenotype",  # 替换为具体表型名称
               yLabels = names(MEs),
               ySymbols = names(MEs),
               colorLabels = FALSE,
               colors = blueWhiteRed(50),
               textMatrix = textMatrix,
               setStdMargins = FALSE,
               cex.text = 0.5,
               zlim = c(-1,1),
               main = "Module-trait relationships")


### -------------------- 6. 关键基因筛选与功能注释 -------------------- 
# 提取目标模块（例如与表型最相关的模块）
target_module <- names(which.max(abs(moduleTraitCor)))  # 选择相关系数绝对值最大的模块

# 获取模块内基因
module_genes <- colnames(datExpr)[finalModuleColors == gsub("ME", "", target_module)]

# 筛选枢纽基因（模块内连接度最高的基因）
geneModuleMembership <- as.data.frame(cor(datExpr, MEs, use = "p"))
MM_col <- paste0("ME", gsub("ME", "", target_module))
hub_genes <- names(sort(geneModuleMembership[, MM_col], decreasing = TRUE))[1:10]

# 功能富集分析（以GO为例）
coding_genes <- intersect(hub_genes, keys(org.Hs.eg.db, keytype = "SYMBOL"))  # 筛选编码基因
entrez_ids <- mapIds(org.Hs.eg.db, 
                     keys = coding_genes,
                     column = "ENTREZID", 
                     keytype = "SYMBOL")

ego <- enrichGO(gene = entrez_ids,
                OrgDb = org.Hs.eg.db,
                ont = "BP",  # 生物过程
                pAdjustMethod = "BH",
                pvalueCutoff = 0.05)

# 可视化富集结果
dotplot(ego, showCategory=15, title="GO Biological Process")

# 保存枢纽基因列表
write.csv(hub_genes, "hub_genes.csv", row.names = FALSE)



































































