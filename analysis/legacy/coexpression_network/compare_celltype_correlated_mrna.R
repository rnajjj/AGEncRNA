# 步骤1：读取所有CSV文件并提取唯一基因名
# 定义文件路径
file_paths <- c(
  "D:/xianzhu/final_results_B.csv",
  "D:/xianzhu/final_results_CD4.csv",
  "D:/xianzhu/final_results_CD8.csv",
  "D:/xianzhu/final_results_DC.csv",
  "D:/xianzhu/final_results_mono.csv",
  "D:/xianzhu/final_results_NK.csv"
)

# 读取文件并提取唯一基因名
gene_sets <- lapply(file_paths, function(path) {
  df <- read.csv(path)
  unique(df$gene)  # 假设基因列名为'gene'
})

# 为每个基因集命名（基于文件名简写）
names(gene_sets) <- c("B", "CD4", "CD8", "DC", "Mono", "NK")

# 步骤2：计算两两基因集的重叠度（使用Jaccard相似系数）
# 生成所有两两组合
combinations <- combn(names(gene_sets), 2, simplify = FALSE)

# 创建空数据框存储结果
overlap_results <- data.frame(
  Set1 = character(),
  Set2 = character(),
  Overlap_Count = integer(),
  Jaccard_Index = numeric(),
  stringsAsFactors = FALSE
)

# 计算每个组合的重叠指标
for (comb in combinations) {
  set1 <- comb[1]
  set2 <- comb[2]
  genes1 <- gene_sets[[set1]]
  genes2 <- gene_sets[[set2]]
  
  # 计算交集和并集
  intersection <- intersect(genes1, genes2)
  union_set <- union(genes1, genes2)
  
  # 计算指标
  overlap_count <- length(intersection)
  jaccard_index <- overlap_count / length(union_set)
  
  # 存储结果
  overlap_results <- rbind(overlap_results, 
                           data.frame(Set1 = set1,
                                      Set2 = set2,
                                      Overlap_Count = overlap_count,
                                      Jaccard_Index = jaccard_index))
}

# 步骤3：生成矩阵形式的重叠结果（Jaccard指数）
# 创建空矩阵
n_sets <- length(gene_sets)
jaccard_matrix <- matrix(nrow = n_sets, ncol = n_sets)
rownames(jaccard_matrix) <- names(gene_sets)
colnames(jaccard_matrix) <- names(gene_sets)

# 填充矩阵
for (i in 1:n_sets) {
  for (j in 1:n_sets) {
    set_i <- gene_sets[[i]]
    set_j <- gene_sets[[j]]
    jaccard_matrix[i, j] <- length(intersect(set_i, set_j)) / length(union(set_i, set_j))
  }
}

# 输出结果
print("两两比较结果（长格式）：")
print(overlap_results)

print("\n矩阵形式的重叠度（Jaccard指数）：")
print(round(jaccard_matrix, 4))