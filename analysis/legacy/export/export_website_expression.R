# 导出网站所需表达数据 marker
# 加载包
library(Seurat)
library(dplyr)

# 提取特定基因的表达数据
# 提取标准化后的表达矩阵（使用 data 层）
exp_matrix <- GetAssayData(seurat_obj, assay = "RNA", layer = "data")  # 默认是 RNA assay


# 定义目标基因列表（已去重）
target_genes <- c("CD4","CD3D","CD3E","CD3G","CD8A","CD8B",
                  "CD14","CD16","CD11b","HLA-DR","CD11c","CD123",
                  "CD15","CD3","CD33","CD66b","CD19","MS4A1",
                  "CD79A","CD27","CD38","IgD","NCAM1","GNLY",
                  "GZMB","SAMD3","DOCK2","KLRB1","CD56","NKG7",
                  "CD80","CD86","CD83","CLEC4C","IL3RA","NRP1")

# 检查基因是否存在并去重
valid_genes <- intersect(target_genes, rownames(exp_matrix))
if (length(valid_genes) < length(target_genes)) {
  warning("以下基因不存在于对象中: ", setdiff(target_genes, valid_genes))
}

# 获取细胞类型注释（假设 metadata 中列名为 'celltype'）
celltypes <- seurat_obj@meta.data$celltype2  # 替换为实际的列名

# 按细胞类型分组计算平均表达量
avg_exp <- AverageExpression(seurat_obj, 
                             assays = "RNA", 
                             features = valid_genes,
                             group.by = "celltype2",  # 替换为实际的列名
                             layer = "data")$RNA

# 转置为宽格式（行是细胞类型，列是基因）
avg_exp_wide <- as.data.frame(t(avg_exp))  


output_path <- "/root/union2/output_database/avg_expression_results_new.tsv"  # 替换为实际路径
write.table(avg_exp_wide, file = output_path, 
            sep = "\t", 
            col.names = c("Cell_Type", valid_genes),  
            row.names = TRUE,  # 保留细胞类型作为行名
            quote = FALSE)




# 继续提取表达率
# 确认细胞类型列名（例如实际列名为 "CellType"）
celltype_col <- "celltype2"  # 替换为你的元数据列名

# 获取细胞类型向量（确保列名正确）
celltypes <- seurat_obj@meta.data[[celltype_col]]

# 提取标准化表达矩阵（逻辑值：表达为 TRUE，未表达为 FALSE）
exp_binary <- GetAssayData(seurat_obj, assay = "RNA", layer = "data")[valid_genes, ] > 0


# 初始化结果数据框
prop_df <- data.frame(Cell_Type = unique(celltypes))

# 对每个基因计算比例
for (gene in valid_genes) {
  # 按细胞类型分组统计表达该基因的细胞数
  expr_counts <- tapply(exp_binary[gene, ], celltypes, sum)
  # 计算总细胞数
  total_cells <- tapply(celltypes, celltypes, length)
  # 计算比例并添加到数据框
  prop_df[[gene]] <- expr_counts[prop_df$Cell_Type] / total_cells[prop_df$Cell_Type]
}

# 处理 NA 值（若某细胞类型无细胞）
prop_df[is.na(prop_df)] <- 0

# 设置输出路径
output_prop_path <- "/root/union2/output_database/percent_expression_results.tsv"

# 写入文件（保留行名）
write.table(prop_df, file = output_prop_path, 
            sep = "\t", 
            row.names = FALSE,  # 第一列已包含细胞类型
            col.names = c("Cell_Type", valid_genes), 
            quote = FALSE)










###################################################################################################################################################
# 导出矩阵，外键形式___取样测试版本
# 提取全部表达矩阵

library(Seurat)
library(Matrix)
library(readr)

seurat_obj <- readRDS("/root/union2/tezheng/objzhushiwanbi_geneanno1_50new11.rds")
# 假设 seurat_obj 是已处理的 Seurat 对象
# 提取基因名、细胞ID和表达矩阵
gene_names <- rownames(sampled_seurat[["RNA"]])  # 直接从 Assay 对象获取行名（基因名）
cell_ids <- colnames(sampled_seurat[["RNA"]])    # 直接从 Assay 对象获取列名（细胞ID）
expression_matrix <- LayerData(sampled_seurat, assay = "RNA", layer = "data")  # 提取标准化数据层

# 导出基因列表（去重）
gene_df <- data.frame(name = unique(gene_names))
write_tsv(gene_df, "/root/union2/output_database/test/genes.tsv", col_names = FALSE)

# 导出细胞列表（去重）
cell_df <- data.frame(cell_id = unique(cell_ids))
write_tsv(cell_df, "/root/union2/output_database/test/cells.tsv", col_names = FALSE)

# 转换为长格式（仅非零值，稀疏矩阵处理）
expression_long <- summary(as(expression_matrix, "dgCMatrix"))  # 转换为稀疏矩阵三元组
expression_df <- data.frame(
  gene = gene_names[expression_long$i],
  cell = cell_ids[expression_long$j],
  value = expression_long$x
)

write_tsv(expression_df, "/root/union2/output_database/test/expression_long.tsv", col_names = FALSE)


导入基因数据

bash
mysql -u [username] -p scRNA_db -e "
  LOAD DATA LOCAL INFILE 'genes.tsv'
  INTO TABLE gene
  (name);
"
​导入细胞数据

bash
mysql -u [username] -p scRNA_db -e "
  LOAD DATA LOCAL INFILE 'cells.tsv'
  INTO TABLE cell
  (cell_id);
"
​导入表达量数据（通过临时表处理外键）​

bash
mysql -u [username] -p scRNA_db -e "
  -- 创建临时表
  CREATE TEMPORARY TABLE temp_expression (
    gene_name VARCHAR(100),
    cell_id VARCHAR(100),
    value FLOAT
  );

  -- 导入数据到临时表
  LOAD DATA LOCAL INFILE 'expression_long.tsv'
  INTO TABLE temp_expression
  (gene_name, cell_id, value);

  -- 插入正式表（关联外键）
  INSERT INTO expression (gene_id, cell_id, value)
  SELECT g.id, c.id, t.value
  FROM temp_expression t
  JOIN gene g ON t.gene_name = g.name
  JOIN cell c ON t.cell_id = c.cell_id;
"












# 单细胞数据导出

# 加载所需包
library(Seurat)
library(dplyr)

# 假设你的Seurat对象名为seurat_obj
# 创建包含所有元数据和UMAP坐标的数据框
export_df <- seurat_obj@meta.data %>%
  # 将细胞ID从行名转为列
  tibble::rownames_to_column("cell_id") %>%
  # 选择/重命名所需列（根据你的实际列名调整）
  dplyr::select(
    cell_id,
    celltype2,              # 确认元数据中的列名是否一致
    sample_source,          # 确认元数据中的列名是否一致
    sample_id,
    gender,
    age,
    nfeature_rna = nFeature_RNA,    # 重命名Seurat默认列名
    ncount_rna = nCount_RNA,
    percent_mt = percent.mt,
    log10_genes_per_umi,    # 如果不存在需要计算（见下方注释）
    seurat_cluster = seurat_clusters,
    age_group               # 确认元数据中的列名是否一致
  ) %>%
  # 合并UMAP坐标（需确保已计算UMAP）
  bind_cols(
    as.data.frame(Embeddings(seurat_obj[["umap"]])) %>%
      setNames(c("umap_1", "umap_2"))
  )

# 检查数据预览
head(export_df)

# 导出为CSV文件
write.csv(export_df, "single_cell_export.csv", 
          row.names = FALSE,    # 不保存行名
          quote = TRUE)         # 保留字符型字段的引号








# 导出单细胞数据
###############################################################################################################################################
# 开发者模式
# 随机抽取数据，使数据量只保留原本的1/25，仅供测试

# 获取所有细胞名称
all_cells <- colnames(seurat_obj)

# 计算抽样数量（四舍五入）
sample_size <- round(length(all_cells) * 1/25)

# 随机抽取细胞名称
set.seed(123) # 保证可重复性
sampled_cells <- sample(all_cells, size = sample_size)

# 创建子集对象（保留所有数据层）
sampled_seurat <- subset(seurat_obj, cells = sampled_cells)



# 导出数据的流程及其代码

library(Seurat)
library(dplyr)
library(magrittr)

# --------------------------
# 步骤1: 提取元数据 + UMAP坐标
# --------------------------
metadata <- seurat_filtered@meta.data %>%
  tibble::as_tibble() %>%  # 转换为 tibble
  dplyr::select(
    cell_type = celltype2,     # 假设 celltype2 是原始列名
    exp_names = exp_names,
    personid = personid,
    sample_id = sample_names,
    gender = gender,
    age = age,
    nfeature_rna = nFeature_RNA,
    ncount_rna = nCount_RNA,
    percent_mt = percent.mt,
    log10_genes_per_umi = log10GenesPerUMI,
    seurat_cluster = seurat_clusters,
    age_group = groupnew
  ) %>%
  mutate(cell_id = rownames(seurat_filtered@meta.data))  # 直接取原数据行名

# 合并UMAP坐标
umap_coords <- as.data.frame(seurat_filtered@reductions$umap@cell.embeddings) %>%
  mutate(cell_id = rownames(.))

full_data <- metadata %>%
  inner_join(umap_coords, by = "cell_id")

# --------------------------
# 步骤2: 转换exp_names为研究编号
# --------------------------
# 定义exp_names到GSE的映射字典
exp_mapping <- c(
  "2" = "PRJNA708200",
  "21" = "PRJNA1099287",
  "23" = "PRJNA1133168",
  "24" = "PRJNA1088429",
  "26" = "PRJNA978083",
  "27" = "PRJNA1053388",
  "28" = "PRJNA1020551",
  "34" = "PRJNA1023679",
  "35" = "PRJNA999595",
  "36" = "PRJNA940788",
  "42" = "PRJNA975614",
  "48" = "PRJNA903873",
  "53" = "PRJNA891322",
  "60" = "10x_Genomics",
  "62" = "PRJNA849954",
  "78" = "PRJNA1144917",
  "85" = "PRJEB51235",
  "99" = "PRJNA751391",
  "110" = "PRJNA940789"
)

# 在full_data中添加source列
full_data <- full_data %>%
  mutate(
    # 将exp_names转换为字符类型（确保匹配字典的键类型）
    exp_str = as.character(exp_names),
    # 根据映射字典生成source列：
    # - 若exp_str存在于字典的键中，则返回对应的研究编号
    # - 否则标记为"Unknown"
    source = case_when(
      exp_str %in% names(exp_mapping) ~ exp_mapping[exp_str],
      TRUE ~ "Unknown"  # 默认值
    ),
    # 删除临时列exp_str（若不需要保留）
    .keep = "unused"
  )

# --------------------------
# 输出验证（可选）
# --------------------------
# 查看前5行的exp_names和source对应关系
head(full_data %>% select(exp_names, source), 5)

# 统计source列分布
table(full_data$source)

# 移除列
full_data <- full_data %>%
  dplyr::select(-exp_str)

# 使用 rename 函数重命名列
full_data <- full_data %>%
  dplyr::rename(sample_source = source)


# --------------------------
# 步骤3: 数据清洗与类型转换
# --------------------------
final_data <- full_data %>%
  mutate(
    age = as.integer(age),          # 确保年龄是整数
    gender = as.character(gender),  # 性别转为字符类型
    across(c(nfeature_rna, ncount_rna, percent_mt, log10_genes_per_umi, umap_1, umap_2), as.numeric)
  ) %>%
  # 按MySQL表结构排序字段
  dplyr::select(
    cell_id, cell_type, sample_source, sample_id,personid, 
    gender, age, nfeature_rna, ncount_rna, 
    percent_mt, log10_genes_per_umi, 
    seurat_cluster, age_group, umap_1, umap_2
  )

# --------------------------
# 步骤4: 导出为CSV
# --------------------------
write.csv(final_data, "/root/union2/output_database/final_single_cell_export.csv", row.names = FALSE, na = "")










###################################################################################################################################################
# 导出矩阵，外键形式___正式版本
# 提取全部表达矩阵

library(Seurat)
library(Matrix)
library(readr)

seurat_obj <- readRDS("/root/union2/tezheng/objzhushiwanbi_geneanno1_50new11.rds")
# 假设 seurat_obj 是已处理的 Seurat 对象
# 提取基因名、细胞ID和表达矩阵
gene_names <- rownames(seurat_filtered[["RNA"]])  # 直接从 Assay 对象获取行名（基因名）
cell_ids <- colnames(seurat_filtered[["RNA"]])    # 直接从 Assay 对象获取列名（细胞ID）
expression_matrix <- LayerData(seurat_filtered, assay = "RNA", layer = "data")  # 提取标准化数据层

# 导出基因列表（去重）
gene_df <- data.frame(name = unique(gene_names))
write_tsv(gene_df, "/root/union2/output_database/final_genes.tsv", col_names = FALSE)

# 导出细胞列表（去重）
cell_df <- data.frame(cell_id = unique(cell_ids))
write_tsv(cell_df, "/root/union2/output_database/final_cells.tsv", col_names = FALSE)

# 转换为长格式（仅非零值，稀疏矩阵处理）
expression_long <- summary(as(expression_matrix, "dgCMatrix"))  # 转换为稀疏矩阵三元组
expression_df <- data.frame(
  gene = gene_names[expression_long$i],
  cell = cell_ids[expression_long$j],
  value = expression_long$x
)

write_tsv(expression_df, "/root/union2/output_database/final_expression_long.tsv", col_names = FALSE)











