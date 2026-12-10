
# 发现之前忘记agegroup添加了
# 将 age 列转换为数值类型（忽略无法转换的值，将其转为 NA）
# 备份一个
seurat_obj@meta.data$age_copy <- seurat_obj@meta.data$age

seurat_obj@meta.data$age_copy <- as.numeric(as.character(seurat_obj@meta.data$age_copy))

# 根据规则创建 agegroup
seurat_obj@meta.data$agegroup <- cut(
  seurat_obj@meta.data$age_copy,
  breaks = c(-Inf, 25, 45, 60, 75, Inf),  # 区间范围
  labels = c("1", "2", "3", "4", "5"),    # 对应 agegroup 值
  right = TRUE                            # 区间右闭合
)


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



# 加载必要的R包
library(limma)
library(edgeR)
library(clusterProfiler)
# T Wu, E Hu, S Xu, M Chen, P Guo, Z Dai, T Feng, L Zhou, W Tang, L Zhan, X Fu, S Liu, X Bo, and G Yu. clusterProfiler 4.0: A universal enrichment tool for interpreting omics data. The Innovation. 2021, 2(3):100141


library(org.Hs.eg.db)
library(multcomp)       # 多重比较支持
#library(AnnotationDbi)  # 基因注释支持

seurat_obj <- readRDS("/root/union2/tezheng/objzhushiwanbi_geneanno1_50new.rds")
#########################################################################################################################################################

# 数据提取
# 确保提取原始计数矩阵
counts_matrix <- GetAssayData(seurat_obj, layer = "counts")

# 获取样本信息
agegroup <- seurat_obj@meta.data$agegroup

# 确保 agegroup 是因子类型
agegroup <- as.factor(agegroup)

# 初始创建 DGEList 对象时
dge <- DGEList(counts = counts_matrix, group = agegroup)

# 按列过滤样本
filtered_columns <- colSums(dge$counts) >= 1000
dge <- dge[, filtered_columns]
agegroup_filtered <- agegroup[filtered_columns]

# 按行过滤基因
filtered_rows <- rowSums(dge$counts) >= 3
dge <- dge[filtered_rows, ]
# agegroup 不需要更新，因为它只依赖样本过滤

# 归一化
dge <- calcNormFactors(dge)

# 构建设计矩阵
design <- model.matrix(~ agegroup_filtered - 1)  # 去掉截距项

# 估计分散度
dge <- estimateDisp(dge, design)

# 拟合 GLM 模型
fit <- glmQLFit(dge, design, robust = TRUE)

# 定义对比
contrasts <- makeContrasts(
  Contr1 = agegroup2 - agegroup1,
  Contr2 = agegroup3 - agegroup1,
  Contr3 = agegroup4 - agegroup1,
  Contr4 = agegroup5 - agegroup1,
  levels = design
)

# 进行差异表达分析
fit2 <- glmQLFTest(fit, contrast = contrasts)

# 获取差异基因
topTags(fit2, n = Inf, adjust = "BH")

# 进行多重比较
# 使用 limma 的 topTable 进行多重比较
fit_limmavoom <- voom(dge, design, plot = FALSE)
fit_limmavoom <- lmFit(fit_limmavoom, design)
fit_limmavoom <- eBayes(fit_limmavoom)

# 定义对比
contrasts_lima <- makeContrasts(
  Contr1 = agegroup2 - agegroup1,
  Contr2 = agegroup3 - agegroup1,
  Contr3 = agegroup4 - agegroup1,
  Contr4 = agegroup5 - agegroup1,
  levels = design
)

fit2_lima <- contrasts.fit(fit_limmavoom, contrasts_lima)
fit2_lima <- eBayes(fit2_lima)

# 获取结果
topTable(fit2_lima, coef = 1:4, adjust = "BH", number = Inf)

# 基因富集分析
# 提取显著差异表达的基因
sig_genes <- rownames(topTags(fit2, n = Inf, adjust = "BH")$table[topTags(fit2, n = Inf, adjust = "BH")$table$FDR < 0.05,])

# 基因注释
gene_ids <- select(org.Hs.eg.db, keys = sig_genes, columns = "ENTREZID", keytype = "SYMBOL")
gene_ids <- unique(gene_ids$ENTREZID)  # 去重

# 指定背景基因集
universe <- unique(select(org.Hs.eg.db, keys = rownames(dge), columns = "ENTREZID", keytype = "SYMBOL")$ENTREZID)

# 进行 GO 富集分析
go_enrichment <- enrichGO(gene = gene_ids, 
                          universe = universe, 
                          ont = "BP", 
                          pvalueCutoff = 0.05, 
                          qvalueCutoff = 0.05, 
                          organism = "Homo sapiens")

# 查看结果
head(go_enrichment)


















