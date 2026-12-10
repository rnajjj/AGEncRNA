
# 检查元数据中是否包含 nFeature_RNA 和 nCount_RNA
str(seurat_obj@meta.data)

# 计算 log10GenesPerUMI
seurat_obj$log10GenesPerUMI <- log10(seurat_obj$nFeature_RNA / seurat_obj$nCount_RNA)

# 检查元数据是否成功添加
str(seurat_obj@meta.data)


# biomart注释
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



# 准备导入到网页的数据



