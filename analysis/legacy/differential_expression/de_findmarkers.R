
# 用findmarkers  和  findallmarkers 分析不同年龄段的特征表达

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

#library(svglite)

#library(clusterProfiler)
# T Wu, E Hu, S Xu, M Chen, P Guo, Z Dai, T Feng, L Zhou, W Tang, L Zhan, X Fu, S Liu, X Bo, and G Yu. clusterProfiler 4.0: A universal enrichment tool for interpreting omics data. The Innovation. 2021, 2(3):100141


#library(org.Hs.eg.db)
#library(multcomp)       # 多重比较支持
#library(AnnotationDbi)  # 基因注释支持
####################################################################################################################################
####################################################################################################################################
####################################################################################################################################
# findallmarkers 全局操作
# 1. 从RDS文件读取Seurat对象（数据来源：用户本地路径）
seurat_obj <- readRDS("/root/union2/tezheng/objzhushiwanbi_geneanno1_50new.rds")

# 2. 按细胞类型提取子集（功能来源：Seurat包）
# 操作数据：seurat_obj的meta.data中的celltype2列
seurat_obj <- subset(seurat_obj, subset = celltype2 == "Dendritic cell")

# 3. 使用 FindAllMarkers 按 agegroup 寻找差异表达基因
# 确保分组信息正确存储在 Seurat 对象的 meta.data 中（例如 "agegroup" 列）
Idents(seurat_obj) <- "agegroup"  # 设置分组标识符为 "agegroup"

# 使用 FindAllMarkers 分析
markers <- FindAllMarkers(
  object = seurat_obj,
  only.pos = FALSE,          # 是否仅返回上调基因，设为 FALSE 返回上下调基因
  logfc.threshold = 0.25,    # Log Fold Change 阈值，默认为 0.25
  min.pct = 0.1,             # 最小表达比例阈值，避免低表达基因影响结果
  test.use = "wilcox"        # 选择差异分析方法，默认为 Wilcoxon 排秩检验
)

# 4. 检查结果
head(markers)  # 查看前几行结果

# 将cluster_markers结果写入CSV文件
write.csv(markers, file = "/root/union2/cellmarker/DC/allage_markers_DC.csv", row.names = FALSE)


####################################################################################################################################
####################################################################################################################################
####################################################################################################################################
# findmarkers 两两比较
# 1. 从RDS文件读取Seurat对象（数据来源：用户本地路径）
seurat_obj <- readRDS("/root/union2/tezheng/objzhushiwanbi_geneanno1_50new.rds")

# 2. 按细胞类型提取子集（功能来源：Seurat包）
# 操作数据：seurat_obj的meta.data中的celltype2列
seurat_obj <- subset(seurat_obj, subset = celltype2 == "Dendritic cell")

# 3. 使用 FindAllMarkers 按 agegroup 寻找差异表达基因
# 确保分组信息正确存储在 Seurat 对象的 meta.data 中（例如 "agegroup" 列）
Idents(seurat_obj) <- "agegroup"  # 设置分组标识符为 "agegroup"

# 5. 循环进行两两比较 使用 FindMarkers 比较 agegroup
for (i in 1:4) {
  for (j in (i + 1):5) {
    group1 <- i
    group2 <- j

    # 调试信息：输出当前比较的两个组
    message("正在比较: group1 = ", group1, " vs group2 = ", group2)
    
    # 两两比较
    markers <- FindMarkers(
      object = seurat_obj,
      ident.1 = group1,
      ident.2 = group2,
      logfc.threshold = 0.25,
      min.pct = 0.1,
      test.use = "wilcox"
    )
    
    # 生成文件名并保存结果
    file_name <- paste0(
      "/root/union2/cellmarker/DC/age", 
      group1, "_", group2, "_markers_DC.csv"
    )
    write.csv(markers, file = file_name, row.names = TRUE)
  }
}



# 用代码快速查询是否为非编码RNA
###########################################################################################################################################################
# 将基因名和基因ID的混合列表转化为单一基因ID列表，然后再用ensembl批量查询，提升效率

# 配置环境
install.packages("BiocManager")
BiocManager::install("biomaRt")

# 加载 biomaRt
library(biomaRt)

# 连接到 Ensembl 数据库
ensembl <- useMart("ensembl", dataset = "hsapiens_gene_ensembl")

# 请你读取下列内容，提取其中的基因名和基因ID，用英文双引号包裹每个基因名或者基因ID，用英文逗号连接它们


# 输入基因名或 ENSG ID 列表
input_list <- c(
  "HBA2","HBA1","ENSG00000279483","ENSG00000272211","HBB","RPS10","LINC00910","HLA-B.1","TALAM1","JUND"
  )  # 替换为你的输入列表

# 分离 ENSG ID 和基因名
ensg_ids <- input_list[grepl("^ENSG", input_list)]  # 提取已是 ENSG ID 的部分
gene_names <- input_list[!grepl("^ENSG", input_list)]  # 提取基因名

# 调试信息
cat("输入列表:\n")
print(input_list)
cat("\n识别为基因ID的项:\n")
print(ensg_ids)
cat("\n识别为基因名的项:\n")
print(gene_names)

# 查询 ENSG ID 的 gene type
ensg_query_results <- if (length(ensg_ids) > 0) {
  getBM(
    attributes = c("ensembl_gene_id", "gene_biotype"),
    filters = "ensembl_gene_id",
    values = ensg_ids,
    mart = ensembl
  )
} else {
  data.frame(ensembl_gene_id = character(), gene_biotype = character())
}

# 调试信息
cat("\n基因ID查询结果:\n")
print(ensg_query_results)

# 查询基因名的 gene type
gene_query_results <- if (length(gene_names) > 0) {
  getBM(
    attributes = c("external_gene_name", "gene_biotype"),
    filters = "external_gene_name",
    values = gene_names,
    mart = ensembl
  )
} else {
  data.frame(external_gene_name = character(), gene_biotype = character())
}

# 调试信息
cat("\n基因名查询结果:\n")
print(gene_query_results)

# 将查询结果转换为字典形式
ensg_to_type <- setNames(ensg_query_results$gene_biotype, ensg_query_results$ensembl_gene_id)
gene_to_type <- setNames(gene_query_results$gene_biotype, gene_query_results$external_gene_name)

# 合并输入和查询结果
output_list <- sapply(input_list, function(x) {
  if (grepl("^ENSG", x)) {
    # 如果是 ENSG ID，查询 gene type
    gene_type <- ifelse(x %in% names(ensg_to_type), ensg_to_type[[x]], NA)
    cat(sprintf("基因ID: %s -> Gene Type: %s\n", x, gene_type))
    return(sprintf("%s\t%s", x, gene_type))
  } else {
    # 如果是基因名，查询 gene type
    gene_type <- ifelse(x %in% names(gene_to_type), gene_to_type[[x]], NA)
    cat(sprintf("基因名: %s -> Gene Type: %s\n", x, gene_type))
    return(sprintf("%s\t%s", x, gene_type))
  }
})

# 输出结果
cat("\n最终输出结果:\n")
cat(output_list, sep = "\n")





# 查询allage文件
awk -F, '
BEGIN {OFS=","}
NR==1 {print; next}
{
    gsub(/\"/,"",$1); p_val = $1 + 0
    gsub(/\"/,"",$2); logfc = $2 + 0
    gsub(/\"/,"",$3); pct1 = $3 + 0
    gsub(/\"/,"",$4); pct2 = $4 + 0
    gsub(/\"/,"",$5); p_adj = $5 + 0
    gsub(/\"/,"",$6); clu = $6 + 0

    # 使用逻辑或组合条件
    if (clu == 5 && p_val < 0.05 && p_adj < 0.05 && 
        ( (logfc > 2 && (pct1 - pct2) > 0.1) || 
          (logfc < -2 && (pct2 - pct1) > 0.1) )) {
        print $0
    }
}
' allage_markers_DC.csv | sort -t, -k2,2nr

# 查询2个age对比的文件
awk -F, '
BEGIN {OFS=","}
NR==1 {print; next}
{
    gsub(/\"/,"",$2); p_val = $2 + 0
    gsub(/\"/,"",$3); logfc = $3 + 0
    gsub(/\"/,"",$4); pct1 = $4 + 0
    gsub(/\"/,"",$5); pct2 = $5 + 0
    gsub(/\"/,"",$6); p_adj = $6 + 0

    # 使用逻辑或组合条件
    if (p_val < 0.05 && p_adj < 0.05 && 
        ( (logfc > 2 && (pct1 - pct2) > 0.1) || 
          (logfc < -2 && (pct2 - pct1) > 0.1) )) {
        print $0
    }
}
' age4_5_markers_B.csv | sort -t, -k3,3nr

# #请你读取下列内容，提取其中的基因名和基因ID，用英文双引号包裹每个基因名或者基因ID，用英文逗号连接它们

awk -F, 'index($1, "ENSG00000289380")' age3_4_markers_B.csv















