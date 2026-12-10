# 加载必要的 R 包
library(Seurat)
library(biomaRt)

# 1. 读取数据
seurat_obj <- readRDS("/root/union2/tezheng/objzhushiwanbi_geneanno1_50new.rds")

# 2. 过滤 B cell 数据
seurat_obj <- subset(seurat_obj, subset = celltype2 == "B cell")

# 3. 提取检测到的全部基因名
gene_names <- rownames(seurat_obj)

# 4. 使用 biomaRt 将基因名转换为 ENSG ID（保留 ENSG ID）
# 初始化生物信息学数据库
mart <- useMart("ensembl", dataset = "hsapiens_gene_ensembl")

# 获取基因名对应的 ENSG ID
conversion <- getBM(
  attributes = c("ensembl_gene_id", "hgnc_symbol"),  # 获取 ENSG ID 和基因名
  filters = "hgnc_symbol",                          # 基因名为查询条件
  values = gene_names,                              # 输入基因名
  mart = mart
)

# 创建一个基因名到 ENSG ID 的映射表
gene_map <- setNames(conversion$ensembl_gene_id, conversion$hgnc_symbol)

# 遍历 gene_names，将基因名转换为 ENSG ID，保留已有的 ENSG ID
converted_genes <- sapply(gene_names, function(gene) {
  if (startsWith(gene, "ENSG")) {
    return(gene)  # 如果是 ENSG ID，直接保留
  } else if (gene %in% names(gene_map)) {
    return(gene_map[gene])  # 如果是基因名，转换为 ENSG ID
  } else {
    return(NA)  # 如果找不到对应的 ENSG ID，标记为 NA
  }
})

# 去掉 NA 值
converted_genes <- na.omit(converted_genes)

# 5. 导出数据，每行一个 ENSG ID
writeLines(converted_genes, con = "/root/union2/cellmarker/B/B_cell_ENSG_ids.txt")













































