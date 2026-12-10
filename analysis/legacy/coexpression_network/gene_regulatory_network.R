#################### 0. 加载包 ####################
library(Seurat)

library(SCENIC)
library(GENIE3)
library(AUCell)
library(RcisTarget)
library(data.table)
library(dplyr)

library(future)
library(AnnotationDbi)
library(org.Hs.eg.db)

plan("multicore", workers = 4)

#################### 1. 数据准备 ####################
# (1) 读取并筛选B细胞
seurat_obj <- readRDS("/root/union2/tezheng/objzhushiwanbi_geneanno1_50new.rds")
seurat_obj <- subset(seurat_obj, subset = celltype2 == "B cell")

# (2) 提取表达矩阵
exprMat <- GetAssayData(seurat_obj, layer="counts", assay="RNA")

# (3) 强制保留目标非编码RNA
target_ncRNA_ENSG <- c(
  "ENSG00000274262", "ENSG00000280441", "ENSG00000278996", "ENSG00000257322",
  "ENSG00000289100", "ENSG00000272256", "ENSG00000272211", "ENSG00000272888",
  "ENSG00000289474", "ENSG00000287351", "ENSG00000293109", "ENSG00000265987",
  "ENSG00000289740", "ENSG00000289380"
)

# 基因过滤并强制保留目标基因
genesKept <- geneFiltering(exprMat, minCountsPerGene=3, minSamples=50)
genesKept <- union(genesKept, intersect(target_ncRNA_ENSG, rownames(exprMat)))
exprMat_filtered <- exprMat[genesKept, ]

# (4) 转换行名为基因符号
gene_symbols <- mapIds(org.Hs.eg.db, keys=rownames(exprMat_filtered), 
                       column="SYMBOL", keytype="ENSEMBL", multiVals="first")
gene_symbols <- as.character(gene_symbols)
gene_symbols[is.na(gene_symbols)] <- rownames(exprMat_filtered)[is.na(gene_symbols)]
keep_rows <- !duplicated(gene_symbols)
exprMat_filtered <- exprMat_filtered[keep_rows, ]
rownames(exprMat_filtered) <- gene_symbols[keep_rows]

#################### 2. 初始化 SCENIC ####################
scenicOptions <- initializeScenic(
  org="hgnc",
  dbDir="cisTarget_databases",
  dbs = c("hg38__refseq-r80__500bp_up_and_100bp_down_tss.mc9nr.feather",
          "hg38__refseq-r80__10kb_up_and_down_tss.mc9nr.feather"),
  datasetTitle="SCENIC_B_cell_ncRNA",
  nCores=4
)

#################### 3. 自定义调控因子（包含非编码RNA）####################
# 获取目标ncRNA的符号（需在表达矩阵中存在）
target_ncRNA_symbols <- rownames(exprMat_filtered)[rownames(exprMat_filtered) %in% 
                                                     gene_symbols[match(target_ncRNA_ENSG, names(gene_symbols))]]

# 合并到调控因子列表
default_TFs <- getDbTfs(scenicOptions)
custom_regulators <- unique(c(default_TFs, target_ncRNA_symbols))

#################### 4. 共表达网络构建 ####################
# 4.1 GENIE3 (包含非编码RNA作为调控因子)
scenicOptions <- runSCENIC_1_coexNetwork2modules(
  exprMat_filtered,
  scenicOptions,
  genie3Args = list(regulators = custom_regulators)  # 关键修改
)

# 4.2 常规motif分析
scenicOptions <- runSCENIC_2_createRegulons(scenicOptions)

# 4.3 细胞评分
scenicOptions <- runSCENIC_3_scoreCells(exprMat_filtered, scenicOptions)

#################### 5. 提取非编码RNA共表达网络 ####################
# 获取GENIE3原始结果
genie3_ll <- getInt(scenicOptions, "genie3ll")

# 提取非编码RNA相关互作
ncRNA_edges <- genie3_ll[TF %in% target_ncRNA_symbols, ]
if(nrow(ncRNA_edges) > 0){
  ncRNA_edges <- data.frame(
    TF = ncRNA_edges$TF,
    target = ncRNA_edges$Target,
    weight = ncRNA_edges$weight
  )
}

# 获取SCENIC regulons
regulons <- loadInt(scenicOptions, "regulons")
scenic_edges <- do.call(rbind, lapply(names(regulons), function(tf){
  data.frame(TF=tf, target=regulons[[tf]], weight=1)
}))

# 合并网络
combined_edges <- rbind(
  scenic_edges[, c("TF", "target", "weight")],
  ncRNA_edges[, c("TF", "target", "weight")]
)

#################### 6. 网络分析与可视化 ####################
# 构建igraph对象
library(igraph)
g <- graph_from_data_frame(combined_edges, directed=TRUE)

# 简化网络（去除重复边）
g <- simplify(g, edge.attr.comb = "max")

# 计算中心性指标
degree_values <- degree(g, mode="out")
betweenness_values <- betweenness(g)
hub_genes <- names(sort(degree_values, decreasing=TRUE)[1:10])

# 可视化
plot(g, vertex.size=3, vertex.label=NA, edge.arrow.size=0.3,
     main="Combined Regulatory Network")

# 查看非编码RNA的连接
ncRNA_connections <- combined_edges[combined_edges$TF %in% target_ncRNA_symbols, ]









































