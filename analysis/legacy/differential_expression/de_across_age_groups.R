
# 针对不同细胞群体，进行跨年龄段的差异表达分析

# 1. 加载必要的包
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

# 2. 加载需要处理的数据集
# 从RDS文件读取Seurat对象（数据来源：用户本地路径）
seurat_obj <- readRDS("/root/union2/tezheng/objzhushiwanbi_geneanno1_50new.rds")

# 3. 按细胞类型提取子集（功能来源：Seurat包）
# 操作数据：seurat_obj的meta.data中的celltype2列
seurat_obj <- subset(seurat_obj, subset = celltype2 == "CD4+ T cell")

# 4. 提取表达矩阵（功能来源：Seurat包）
# 操作数据：seurat_obj的"RNA" Assay中的原始计数
counts_matrix <- GetAssayData(seurat_obj, layer = "counts")

# 获取样本年龄分组信息（数据来源：seurat_obj的meta.data）
agegroup <- seurat_obj@meta.data$agegroup
agegroup <- as.factor(agegroup)  # 转换为因子类型（base R功能）

# 创建DGEList对象（功能来源：edgeR包）
# 操作数据：counts_matrix和agegroup
dge <- DGEList(counts = counts_matrix, group = agegroup)

# 按列过滤样本（功能来源：edgeR包）
# 操作数据：dge对象的counts矩阵（过滤低表达样本）
filtered_columns <- colSums(dge$counts) >= 1000
dge <- dge[, filtered_columns]
agegroup_filtered <- agegroup[filtered_columns]

# 按行过滤基因（功能来源：edgeR包）
# 操作数据：dge对象的counts矩阵（过滤低表达基因）
filtered_rows <- rowSums(dge$counts) >= 3
dge <- dge[filtered_rows, ]

# 归一化（功能来源：edgeR包）
# 操作数据：dge对象（计算TMM归一化因子）
dge <- calcNormFactors(dge)

# 构建设计矩阵（功能来源：stats包，model.matrix）
# 操作数据：agegroup_filtered（构建线性模型设计矩阵）
design <- model.matrix(~ agegroup_filtered - 1)

# 估计离散度（功能来源：edgeR包）
# 操作数据：dge对象和design矩阵
dge <- estimateDisp(dge, design)

# 拟合GLM模型（功能来源：edgeR包）
# 操作数据：dge对象和design矩阵（准似然模型）
fit <- glmQLFit(dge, design, robust = TRUE)

# 9. 定义对比矩阵（保留原始分组前缀）
# -----------------------------------------------------------
contrasts <- makeContrasts(
  Age2_vs_Age1 = agegroup_filteredagegroup2 - agegroup_filteredagegroup1,
  Age3_vs_Age1 = agegroup_filteredagegroup3 - agegroup_filteredagegroup1,
  Age4_vs_Age1 = agegroup_filteredagegroup4 - agegroup_filteredagegroup1,
  Age5_vs_Age1 = agegroup_filteredagegroup5 - agegroup_filteredagegroup1,
  Age3_vs_Age2 = agegroup_filteredagegroup3 - agegroup_filteredagegroup2,
  Age4_vs_Age2 = agegroup_filteredagegroup4 - agegroup_filteredagegroup2,
  Age5_vs_Age2 = agegroup_filteredagegroup5 - agegroup_filteredagegroup2,
  Age4_vs_Age3 = agegroup_filteredagegroup4 - agegroup_filteredagegroup3,
  Age5_vs_Age3 = agegroup_filteredagegroup5 - agegroup_filteredagegroup3,
  Age5_vs_Age4 = agegroup_filteredagegroup5 - agegroup_filteredagegroup4,
  levels = design
)


# 11. 执行差异分析
# -----------------------------------------------------------
all_results <- list()
for (i in 1:ncol(contrasts)) {
  contrast_name <- colnames(contrasts)[i]
  fit_test <- glmQLFTest(fit, contrast = contrasts[, contrast_name])
  all_results[[contrast_name]] <- topTags(fit_test, n = Inf, adjust.method = "BH")$table
}

# 12. 筛选显著基因
# -----------------------------------------------------------
sig_genes_list <- lapply(all_results, function(df) {
  df <- df[df$FDR < 0.05 & abs(df$logFC) > 1, ]
  rownames(df)
})

# 13. 准备背景基因集
# -----------------------------------------------------------
universe_genes <- rownames(dge)
universe_entrez <- mapIds(
  org.Hs.eg.db,
  keys = universe_genes,
  column = "ENTREZID",
  keytype = "SYMBOL",
  multiVals = "first"
) %>% na.omit()

# 14. 遍历所有对比进行富集分析
# -----------------------------------------------------------
for (contrast_name in names(sig_genes_list)) {
  # 跳过空结果
  if (length(sig_genes_list[[contrast_name]]) == 0) next
  
  # 基因ID转换
  sig_entrez <- mapIds(
    org.Hs.eg.db,
    keys = sig_genes_list[[contrast_name]],
    column = "ENTREZID",
    keytype = "SYMBOL",
    multiVals = "first"
  ) %>% na.omit()
  
  # GO富集分析
  go_enrich <- enrichGO(
    gene = sig_entrez,
    universe = universe_entrez,
    OrgDb = org.Hs.eg.db,
    ont = "BP",
    pAdjustMethod = "BH",
    qvalueCutoff = 0.05
  )
  
  # 可视化GO结果
  if (nrow(go_enrich) > 0) {
    print(dotplot(go_enrich, 
                  showCategory = 10, 
                  title = paste("GO Enrichment -", contrast_name)))
  }
  
  # KEGG富集分析
  kegg_enrich <- enrichKEGG(
    gene = sig_entrez,
    universe = universe_entrez,
    organism = "hsa",
    pAdjustMethod = "BH",
    qvalueCutoff = 0.05
  )
  
  # 可视化KEGG结果
  if (nrow(kegg_enrich) > 0) {
    print(dotplot(kegg_enrich, 
                  showCategory = 10, 
                  title = paste("KEGG Enrichment -", contrast_name)))
  }
}

# 15. 可选：GSEA分析（需单独处理每个对比）
# -----------------------------------------------------------
for (contrast_name in names(all_results)) {
  # 准备排序基因列表
  gene_rank <- all_results[[contrast_name]] %>% 
    dplyr::select(logFC) %>%
    deframe() %>%
    sort(decreasing = TRUE)
  
  # 转换ENTREZID
  rank_entrez <- mapIds(
    org.Hs.eg.db,
    keys = names(gene_rank),
    column = "ENTREZID",
    keytype = "SYMBOL",
    multiVals = "first"
  ) %>% na.omit()
  
  names(gene_rank) <- rank_entrez
  
  # 执行GSEA
  gsea_result <- gseKEGG(
    geneList = gene_rank,
    organism = "hsa",
    nPerm = 1000,
    minGSSize = 10,
    maxGSSize = 500,
    pvalueCutoff = 0.05,
    verbose = FALSE
  )
  
  # 可视化前3个通路
  if (nrow(gsea_result) > 0) {
    print(gseaplot2(gsea_result, 
                    geneSetID = 1:3, 
                    title = paste("GSEA -", contrast_name)))
  }
}
































