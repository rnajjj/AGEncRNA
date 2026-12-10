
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
metadata <- sampled_seurat@meta.data %>%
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
  mutate(cell_id = rownames(sampled_seurat@meta.data))  # 直接取原数据行名

# 合并UMAP坐标
umap_coords <- as.data.frame(sampled_seurat@reductions$umap@cell.embeddings) %>%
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
write.csv(final_data, "/root/union2/output_database/test/single_cell_export.csv", row.names = FALSE, na = "")




















#############################################
# 导入到mysql

# 先将数据导入到mysql专属上传目录里面  D:\MySQL\Uploads\

# 登录MySQL
mysql -u your_username -p

# 执行导入（假设数据库名 ncRNA，表名 single_cell_data）
USE ncRNA;

LOAD DATA LOCAL INFILE 'D:/MySQL/Uploads/single_cell_export.csv'   # local不受文件位置限制，但传输要经过网络，更慢
INTO TABLE single_cell_data
FIELDS
  TERMINATED BY ','       
  ENCLOSED BY '"'         
  ESCAPED BY '\\'         
LINES TERMINATED BY '\n'  
IGNORE 1 LINES
(cell_id, cell_type, sample_source, sample_id, gender, age, 
  nfeature_rna, ncount_rna, percent_mt, log10_genes_per_umi, 
  seurat_cluster, age_group, umap_1, umap_2);

# 首选非local
LOAD DATA INFILE 'D:/MySQL/Uploads/single_cell_export.csv'
INTO TABLE single_cell_data
FIELDS
  TERMINATED BY ','       
  ENCLOSED BY '"'         
  ESCAPED BY '\\'         
LINES TERMINATED BY '\n'  
IGNORE 1 LINES
(cell_id, cell_type, sample_source, sample_id, gender, age, 
  nfeature_rna, ncount_rna, percent_mt, log10_genes_per_umi, 
  seurat_cluster, age_group, umap_1, umap_2);

# 步骤4：验证导入结果
# -------------------------------------------------------------------
SELECT COUNT(*) FROM single_cell_data;  -- 检查总行数
SELECT * FROM single_cell_data LIMIT 5; -- 随机抽查数据


