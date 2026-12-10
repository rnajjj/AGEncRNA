#############################################################################################################################
#############################################################################################################################
#############################################################################################################################
#############################################################################################################################
#############################################################################################################################
# 筛选与年龄有关的非编码RNA，检验其统计显著性

# 加载需要的包
library(Seurat)
library(ggplot2)
library(Matrix)
library(dplyr)
library(biomaRt)




#############################################################################################################################
# 1.按11组分配年龄并赋予编号，检查各组细胞数量

# 创建副本列（保留原始数据）
seurat_obj$age2 <- as.numeric(seurat_obj$age)  # 先转为字符型避免因子类型问题

breaks <- c(0, 10, 20, 30, 40, 50, 60, 66, 70, 76, 80, Inf)
seurat_obj$groupnew <- cut(seurat_obj$age2,
                           breaks = breaks,
                           right = FALSE,
                           labels = FALSE)

# 创建分组因子（包含所有可能的分组水平）
seurat_obj$groupnew2 <- factor(seurat_obj$groupnew, 
                                 levels = 1:11,  # 确保包含所有分组
                                 labels = paste0("Group", 1:11))  # 可自定义标签
table(seurat_obj$groupnew2, useNA = "always")
#各组细胞数量
Group1  Group2  Group3  Group4  Group5  Group6  Group7  Group8  Group9 Group10 
43153   71429  103342   54062   92832   67709   40145   18821   21955   30402 
Group11    <NA> 
  15048       0 

saveRDS(seurat_obj,"/root/union2/tezheng/objzhushiwanbi_geneanno1_50new11.rds")



seurat_obj <- readRDS("/root/union2/tezheng/objzhushiwanbi_geneanno1_50new11.rds")
seurat_obj <- readRDS("/root/union2/tezheng/objzhushiwanbi_geneanno1_50new11_6celltype.rds")
#############################################################################################################################
# 2.针对每一个细胞类型，做基因的初步筛选
# 以CD4举例

# 2.1 提取CD4+ T细胞
cd4_cells <- subset(seurat_obj, subset = celltype2 == "CD4+ T cell")
cd4_cells <- subset(seurat_obj, subset = celltype2 == "NK cell")
cd4_cells <- subset(seurat_obj, subset = celltype2 == "CD8+ T cell")
cd4_cells <- subset(seurat_obj, subset = celltype2 == "Monocyte")
cd4_cells <- subset(seurat_obj, subset = celltype2 == "B cell")
cd4_cells <- subset(seurat_obj, subset = celltype2 == "Dendritic cell")

# 检查分组分布
table(cd4_cells$groupnew2)

# 2.2 计算平均表达量
# 仅针对CD4+ T细胞
cd4_avg <- AggregateExpression(cd4_cells,
                               group.by = "groupnew2",
                               assays = "RNA",
                               slot = "data")$RNA

# 2.3 趋势分析优化
library(reshape2)

# 将矩阵转换为长格式（行：基因-年龄组，列：Gene, AgeGroup, Expression）
cd4_avg_long <- melt(as.matrix(cd4_avg), 
                     varnames = c("Gene", "AgeGroup"),
                     value.name = "Expression")

# 添加数值型年龄变量（假设年龄组为有序因子，需转换为数值）
cd4_avg_long$Age <- as.numeric(factor(cd4_avg_long$AgeGroup, levels = unique(cd4_avg_long$AgeGroup)))


# 2.4 改为使用组内平均年龄
# 创建Group到年龄的映射关系
group_age_mapping <- c(
  Group1 = 4.4,
  Group2 = 12.875,
  Group3 = 25.5,
  Group4 = 37.5,
  Group5 = 45.25,
  Group6 = 53.2,
  Group7 = 62,
  Group8 = 67.2,
  Group9 = 72.17,
  Group10 = 76.67,
  Group11 = 83
)

# 将AgeGroup映射为数值型年龄
cd4_avg_long$Age <- group_age_mapping[cd4_avg_long$AgeGroup]

# 2.5   3种模型检验，分别选取前100的显著基因
# 加载必要包
library(purrr)
library(dplyr)
library(broom)
library(segmented)

###########################################################################################################
# 缺少拐点纵坐标的模型
# 定义模型拟合函数 fit_models
fit_models <- function(gene_data) {
  
  # 保存该基因的年龄范围及分位数
  age_min <- min(gene_data$Age)
  age_max <- max(gene_data$Age)
  age_q10 <- quantile(gene_data$Age, 0.1)
  age_q90 <- quantile(gene_data$Age, 0.9)
  
  # 模型1：线性模型
  lm_linear <- lm(Expression ~ Age, data = gene_data)
  
  # 模型2：二次项模型
  lm_quad <- lm(Expression ~ Age + I(Age^2), data = gene_data)
  
  # 模型3：分段线性模型（自动估计拐点）
  lm_seg <- tryCatch({
    seg_model <- segmented(
      lm(Expression ~ Age, data = gene_data),
      seg.Z = ~Age,
      psi = median(gene_data$Age)  # 初始拐点设为中位年龄
    )
    
    # ------------------------- 新增代码：提取分段斜率 -------------------------
    # 提取分段斜率（拐点前和拐点后）
    slopes <- slope(seg_model)
    # 第一段斜率（拐点前）
    slope_before <- slopes$Age[1, "Est."]
    # 第二段斜率（拐点后）
    slope_after <- slopes$Age[2, "Est."]
    # ------------------------------------------------------------------------
    
    seg_model
  }, error = function(e) NULL)  # 忽略拟合错误
  
  
  # 补充拐点信息提取
  if (!is.null(lm_seg) && inherits(lm_seg, "segmented")) {
    psi_est <- lm_seg$psi[1, "Est."]
    psi_se <- lm_seg$psi[1, "St.Err"]
    # ------------------------- 新增代码：保存斜率 -------------------------
    slope_before <- slope_before  # 从上方提取
    slope_after <- slope_after
  } else {
    psi_est <- NA_real_  # 明确指定NA类型为数值型
    psi_se <- NA_real_
    # ------------------------- 新增代码：斜率设为NA -------------------------
    slope_before <- NA_real_
    slope_after <- NA_real_
  }
  
  # 提取分段模型p值（兼容不同版本命名）
  p_seg <- NA
  if (!is.null(lm_seg)) {
    coef_table <- summary(lm_seg)$coefficients
    coef_names <- rownames(coef_table)
    
    # 匹配分段项名称（常见模式）
    seg_pattern <- "U1\\.Age|psi1\\.age|slope\\.change"
    seg_term <- grep(seg_pattern, coef_names, value = TRUE)
    
    if (length(seg_term) == 1) {
      p_seg <- coef_table[seg_term, 4]
    }
  }
  
  
  # 提取统计量
  results <- list(
    # 删除，否则会报错 Gene = gene_data$Gene[1],  # 直接取第一个值（分组后应唯一）
    # 线性模型结果
    p_linear = glance(lm_linear)$p.value[2],
    aic_linear = AIC(lm_linear),
    # 二次项模型结果
    p_quad = glance(lm_quad)$p.value[3],
    aic_quad = AIC(lm_quad),
    # 分段模型结果（如果拟合成功）
    # 应改为（提取斜率变化项的p值）
    p_seg = p_seg,
    aic_seg = if (!is.null(lm_seg)) AIC(lm_seg) else NA,
    
    # 新增年龄统计量
    age_min = age_min,
    age_max = age_max,
    age_q10 = age_q10,
    age_q90 = age_q90,
    # 拐点信息
    psi_est = psi_est,
    psi_se = psi_se,
    
    # 拟合优度检验
    adj_r2_linear = glance(lm_linear)$adj.r.squared,
    adj_r2_quad = if (!is.null(lm_quad)) glance(lm_quad)$adj.r.squared else NA,
    adj_r2_seg = if (!is.null(lm_seg)) summary(lm_seg)$adj.r.squared else NA,
    
    # ------------------------- 新增字段：分段斜率 -------------------------
    slope_before = slope_before,
    slope_after = slope_after
  )
  
  return(results)
}

########################################################################################################
# 计算拐点纵坐标的模型



# 全基因组批量分析（按基因分组处理）
results <- cd4_avg_long %>%
  group_by(Gene) %>%
  group_modify(~ as_tibble(fit_models(.x))) %>%
  ungroup()

print(results, n = 5, width = Inf)  # 显示前5行，取消列折叠

# 计算各模型p值的缺失比例
results %>% 
  summarise(
    fail_linear = mean(is.na(p_linear)), 
    fail_quad = mean(is.na(p_quad)), 
    fail_seg = mean(is.na(p_seg))
  )


# 或更严格的做法：仅对成功拟合的基因校正
valid_seg <- results %>% filter(!is.na(p_seg))  # 提取成功拟合的基因

print(valid_seg, n = 5, width = Inf)  # 显示前5行，取消列折叠



#############################################################################################
# p_seg FDR_seg
valid_seg$FDR_seg <- p.adjust(valid_seg$p_seg, method = "BH")  # 多重检验校正

# dplyr::select 强制指定使用dplyr的select函数，避免MASS冲突
results <- results %>% 
  left_join(valid_seg %>% dplyr::select(Gene, FDR_seg), by = "Gene")


# 统计显著基因的数量和比例
fdr_summary <- results %>%
  summarise(
    n_total = n(),                                  # 总基因数
    n_significant = sum(FDR_seg < 0.05, na.rm = TRUE),  # 显著基因数
    prop_significant = n_significant / sum(!is.na(FDR_seg))  # 占成功拟合基因的比例
  )

# 输出结果
print(fdr_summary)




# 2.6 开始筛选模型拟合数据——第一组主要是分段线性模型
# 2.6.1 基础筛选 - 确保分段模型成功且显著
#################################################################################################
# 筛选分段模型成功且FDR显著
valid_seg_ob <- valid_seg %>%
  filter(
    !is.na(aic_seg),          # 分段模型拟合成功
    FDR_seg < 0.05,           # 多重检验显著
    !is.na(p_seg),            # 拐点系数存在
    p_seg < 0.05              # 拐点变化显著（原始p值）
  )

nrow(valid_seg_ob)


###############################################################################################
# 2.6.3 分级筛选逻辑
final_genes <- valid_seg_ob %>%
  filter(
    # 附加可靠性条件
    psi_est > age_q10 & psi_est < age_q90,  # 使用预存的该基因分位数
    psi_se < (age_max - age_min) * 0.15,     # 使用预存的该基因年龄跨度
    
    adj_r2_seg > 0.85                 # 分段模型解释至少30%方差
  )
nrow(final_genes)
print(final_genes, n = 5, width = Inf)  # 显示前5行，取消列折叠

# 绘制调整R²的分布直方图
ggplot(valid_seg_ob, aes(x = adj_r2_seg)) +
  geom_histogram(binwidth = 0.05, fill = "skyblue", color = "black") +
  geom_vline(xintercept = 0.3, color = "red", linetype = "dashed") +
  labs(
    title = "Distribution of Adjusted R² for Segmented Models",
    x = "Adjusted R-squared",
    y = "Number of Genes"
  ) +
  theme_minimal()

# 查看合并后的数据
print(final_genes, n = 5, width = Inf)


#############################################################################################################################
# 为其注释基因类型
# 选择Ensembl数据集（人类基因）
ensembl <- useEnsembl(biomart = "genes", dataset = "hsapiens_gene_ensembl")

# 提取需要注释的基因列表
gene_list <- final_genes$Gene

# 分两次查询基因类型（兼容基因名和Ensembl ID）
# 第一次尝试用基因名查询
gene_type_name <- getBM(
  attributes = c("external_gene_name", "gene_biotype"),
  filters = "external_gene_name",
  values = gene_list,
  mart = ensembl
) 


# 找出未匹配的基因
unmatched_genes <- setdiff(gene_list, gene_type_name$Gene)

# 第二次尝试用Ensembl ID查询
gene_type_id <- getBM(
  attributes = c("ensembl_gene_id", "gene_biotype"),
  filters = "ensembl_gene_id",
  values = unmatched_genes,
  mart = ensembl
)


# 重命名 gene_type_id 的列
names(gene_type_id)[1] <- "Gene"
names(gene_type_id)[2] <- "gene_type"

# 重命名 gene_type_id 的列
names(gene_type_name)[1] <- "Gene"
names(gene_type_name)[2] <- "gene_type"

# 合并两个数据框（上下堆叠）
gene_type_map <- bind_rows(gene_type_name, gene_type_id)

# 查看合并后的结果
head(gene_type_map)

final_genes <- final_genes %>%
  left_join(gene_type_map, by = "Gene")

# 查看结果（显示前5行）
print(final_genes, n = 5, width = Inf)

# 保存结果
#write.csv(final_genes, file = "/root/union2/xianzhugene/DC/gene_DC", row.names = FALSE)


# 方法1：使用dplyr管道操作
unique_gene_types <- final_genes %>%
  distinct(gene_type) %>%  # 去重
  arrange(gene_type)       # 按字母排序（可选）
  
# 打印为整洁的表格（适合控制台查看）
print(unique_gene_types, n = Inf)  # 显示所有行

# Mt_tRNA	线粒体转运RNA，负责转运氨基酸
# lncRNA	长链非编码RNA，参与染色质修饰、转录调控等
# miRNA	微RNA，通过结合mRNA调控基因表达
# misc_RNA	其他未分类的非编码RNA（可能包括新型调控RNA）
# snRNA	小核RNA，参与pre-mRNA剪接
# snoRNA	小核仁RNA，指导rRNA化学修饰



# 筛选特定的非编码RNA
ncrna_types <- c(
  "Mt_tRNA",    # 线粒体转运RNA
  "lncRNA",     # 长链非编码RNA
  "miRNA",      # 微RNA
  "misc_RNA",   # 其他未分类非编码RNA
  "snRNA",      # 小核RNA
  "snoRNA",      # 小核仁RNA
  "rRNA"
)

# 筛选非编码RNA基因
ncrna_genes <- final_genes %>%
  filter(
    gene_type %in% ncrna_types,  # 匹配指定类型
    !is.na(gene_type)            # 排除NA值（可选）
  )

# 查看结果概览
print(ncrna_genes, n = 5, width = Inf)

# 保存结果
write.csv(ncrna_genes, file = "/root/union2/xianzhugenenew/DC/ncrna_gene_DC", row.names = FALSE)

#############################################################################################################################
# 斜率法筛选基因——————1.筛选拐点基因
turning_genes <- ncrna_genes %>%
  filter(
    psi_est >= 30 & psi_est <= 60,        # 拐点在40-60岁之间
    abs(slope_after - slope_before) > 0.3, # 前后斜率差异显著
  ) %>%
  arrange(desc(abs(slope_after - slope_before)))  # 按变化强度排序

# 输出结果
print(turning_genes, n = 5, width = Inf)

nrow(turning_genes)
# 保存结果
write.csv(turning_genes, file = "/root/union2/xianzhugenenew/DC/turning_DC", row.names = FALSE)

#############################################################################################################################
# 筛选标准————————————2.筛选正相关基因
persistent_genes <- ncrna_genes %>%
  filter(
    # 拐点前斜率 >0 且拐点后斜率 >0
    slope_before > 0 & slope_after > 0,
  )

nrow(persistent_genes)

# 保存结果
write.csv(persistent_genes, file = "/root/union2/xianzhugenenew/DC/persistent_genes_DC", row.names = FALSE)

#############################################################################################################################
# ————————————————————3.筛选老年急剧变化基因
# 筛选标准1：老年期急剧上升
up_in_old <- ncrna_genes %>%
  filter(
    psi_est > 60,                   # 拐点位于老年阶段
    slope_after > abs(slope_before), # 拐点后上升速率超过拐点前
    FDR_seg < 0.05,                 # 分段模型显著
    slope_after > 0                 # 拐点后正增长
  )

nrow(up_in_old)

# 筛选标准2：老年期急剧下降
down_in_old <- ncrna_genes %>%
  filter(
    psi_est > 60,                   
    slope_after < -abs(slope_before), 
    FDR_seg < 0.05,
    slope_after < 0                 
  )

nrow(down_in_old)
#为过滤完的基因绘图

# 查看结果概览
print(up_in_old, n = 10, width = Inf)


# 保存结果
write.csv(up_in_old, file = "/root/union2/xianzhugenenew/DC/up_in_old_DC", row.names = FALSE)






# 提取 特定基因 的表达数据
diaph1_data <- cd4_avg_long %>%
  filter(Gene == "ENSG00000258053") %>%
  # 确保年龄按数值排序
  arrange(Age)

# 基础折线图
p <- ggplot(diaph1_data, aes(x = Age, y = Expression)) +
  # 折线+点
  geom_line(color = "#2c7bb6", linewidth = 1.2) +  # 蓝色折线
  geom_point(color = "#d7191c", size = 3) +        # 红色点
  # 平滑趋势线（可选）
  geom_smooth(method = "loess", formula = y ~ x, 
              se = TRUE, color = "#1a9641", alpha = 0.2) +  # 绿色趋势带
  # 标题和坐标轴标签
  labs(
    title = "Gene Expression in CD4+ T Cells Across Age Groups",
    subtitle = "Group averages with LOESS smoothing",
    x = "Age (years)",
    y = "Normalized Expression Level"
  ) +
  # 主题调整
  theme_bw(base_size = 12) +
  theme(
    plot.title = element_text(face = "bold", hjust = 0.5),
    plot.subtitle = element_text(hjust = 0.5, color = "gray40"),
    axis.title = element_text(face = "bold"),
    panel.grid.minor = element_blank()
  )

print(p)

output_dir <- "/root/union2/output_database/4types_expression"  # 替换为实际路径

# 保存为PNG
ggsave(
  filename = file.path(output_dir, "example_persist.png"),
  plot = p,                  # 指定要保存的图形对象
  width = 11,                # 宽度（英寸）
  height = 7,                # 高度（英寸）
  dpi = 300,                 # 分辨率（300dpi为高清）
  bg = "white"               # 背景色（避免透明背景）
)




#############################################################################################################################
#############################################################################################################################
#############################################################################################################################
#############################################################################################################################
#############################################################################################################################
# 找出显著非编码RNA的共表达基因，选取前几十个做富集分析，用以推断显著非编码RNA的功能
# 共表达分析
# 加载所需R包
### 1. 导入数据并提取CD4+ T细胞  R4环境可用
library(Seurat)
library(dplyr)
library(WGCNA)  # 高效相关性计算

#seurat_obj <- readRDS("/root/union2/tezheng/objzhushiwanbi_geneanno1_50new11.rds")
#cd4_cells <- subset(seurat_obj, subset = celltype2 == "B cell")
# Monocyte   CD4+ T cell

#mv final_results_mono final_results_mono.csv

# 从文件中提取基因名_ Linux
tail -n +2 persistent_genes_DC | cut -d',' -f1 | paste -sd ',' | sed 's/,$//'
tail -n +2 turning_DC | cut -d',' -f1 | paste -sd ',' | sed 's/,$//'
tail -n +2 up_in_old_DC | cut -d',' -f1 | paste -sd ',' | sed 's/,$//'

# 用户定义的目标ncRNA列表
target_ncRNAs <- c("ENSG00000287348","PAXIP1-AS2","ENSG00000291144","ENSG00000287691","ENSG00000237604",
                   "ENSG00000287348","LARS2-AS1","EIF2B5-DT","ENSG00000289251","ENSG00000293372","LINC01257",
                   "ENSG00000287258","ENSG00000289594","ENSG00000287193","ENSG00000261026","ENSG00000259661",
                   "ENSG00000261471","ENSG00000277188","RN7SKP283","ENSG00000293592","ENSG00000291219","ENSG00000289029",
                   "ENSG00000236961","ENSG00000251127","COL4A2-AS1","ENSG00000228496")  

### 2. 过滤低表达基因（保留在≥10个细胞中表达的基因）
DefaultAssay(cd4_cells) <- "RNA"
counts <- GetAssayData(cd4_cells, assay = "RNA", layer = "counts")

genes_to_keep <- union(
  rownames(counts)[Matrix::rowSums(counts > 0) >= 10],  # 普通基因的条件
  target_ncRNAs                                         # 强制保留的ncRNA
)

cd4_cells <- subset(cd4_cells, features = genes_to_keep)

### 4. 筛选mRNA并保留目标ncRNA
# 提取蛋白编码基因
rna_genes <- rownames(cd4_cells)[
  cd4_cells[["RNA"]]@misc$gene_annotation$gene_biotype == "protein_coding"
]



# 合并保留基因————同时保留mRNA和目标RNA，这些表达数据存储在cd4_cells
genes_to_keep <- union(rna_genes, target_ncRNAs)
cd4_cells <- subset(cd4_cells, features = genes_to_keep)

### 5. 高效相关性计算————从cd4_cells提取表达矩阵
exp_matrix <- GetAssayData(cd4_cells, assay = "RNA", layer = "data")



# 初始化结果列表
all_results <- list()

i = 1

total = length(target_ncRNAs)

# 遍历目标ncRNA列表中的每个ncRNA
for (ncRNA in target_ncRNAs) {
  # 打印带时间戳的进度信息，格式示例：[14:32:45] 处理中 (3/20): MALAT1
  cat("\n[", format(Sys.time(), "%H:%M:%S"), "] 处理中 (", i, "/", total, "): ", ncRNA, "\n", sep="")
  
  # 检查当前ncRNA是否存在于表达矩阵的行名中
  if (!ncRNA %in% rownames(exp_matrix)) {
    # 若不存在则输出警告，跳过后续处理
    cat("!! 注意：跳过不存在于表达矩阵的ncRNA，当前进度 ", i, "/", total, "\n", sep="")
    warning("跳过不存在的ncRNA: ", ncRNA)  # 生成R环境警告
    i <<- i + 1  # 使用全局赋值强制更新外层计数器
    next         # 直接进入下一个循环迭代
  }
  
  # 计算当前ncRNA与所有基因的Spearman相关性
  cat("-- 正在计算Spearman相关性...")
  cor_res <- WGCNA::corAndPvalue(
    x = t(exp_matrix),           # 转置表达矩阵（行为样本，列为基因）
    y = exp_matrix[ncRNA, ],     # 提取当前ncRNA的表达向量
    method = "spearman"          # 使用非参数的Spearman相关系数
  )
  # 输出计算结果维度，例如：完成（矩阵维度：20000x1）
  cat("完成（矩阵维度：", nrow(cor_res$cor), "x", ncol(cor_res$cor), "）\n", sep="")
  
  # 将结果整合为数据框格式
  result_df <- data.frame(
    ncRNA = ncRNA,                   # 当前分析的ncRNA名称
    gene = rownames(exp_matrix),     # 所有基因名称（来自矩阵行名）
    rho = cor_res$cor,               # 相关系数值
    p.value = cor_res$p,             # 原始p值
    stringsAsFactors = FALSE         # 禁止自动转换为因子类型
  )
  cat("-- 生成原始结果（", nrow(result_df), "行数据）\n", sep="")  # 输出数据行数
  
  # 对p值进行Benjamini-Hochberg多重检验校正
  result_df$FDR <- p.adjust(result_df$p.value, method = "BH")
  cat("-- FDR校正完成\n")
  
  # 降序排列，区分正负号
  sorted_genes <- result_df[order(result_df$rho, decreasing = TRUE), ]
  
  # 筛选正相关基因（rho > 0）
  pos_cor_genes <- sorted_genes[sorted_genes$rho > 0, ]
  
  # 输出正相关基因中的极值信息
  cat("最大rho：", 
      round(pos_cor_genes$rho[2], 3),  # 取第一位（已排序后的最大值）
      "，最小rho：", 
      ifelse(nrow(pos_cor_genes) > 0, 
             round(pos_cor_genes$rho[nrow(pos_cor_genes)], 3), 
             "N/A"),  # 处理无正相关基因的情况
      "）\n", sep="")
  
  # 将结果存入列表，按ncRNA名称索引
  all_results[[ncRNA]] <- pos_cor_genes
  cat("-- 已保存结果（保留", nrow(pos_cor_genes), "个正相关基因）\n", sep="")
  ############################ 修改结束 ############################
  
  # 显示当前进度（i/total）
  cat("[进度] ", i, "/", total,"\n", sep="")
  
  i = i + 1  # 更新循环计数器（注意此处与!! 注意处的全局赋值差异）
}
# 最终完成输出，统计有效处理数量
cat("\n======== 处理完成，共处理", length(all_results), "个有效ncRNA ========\n")

# 合并所有结果
final_results <- do.call(rbind, all_results)
write.csv(final_results, file = "/root/union2/xianzhugeneall/DC/final_results_DC.csv", row.names = FALSE)
# 保存结果
write.csv(final_results, file = "/root/union2/xianzhugenenew/Monocyte/final_results_CD4.csv", row.names = FALSE)

# ！！！！！！！！！！！！！！！！！！！！！！之后应该改为保存CSV，方便之后操作
# 保存结果
write.csv(final_results, file = "/root/union2/xianzhugene/B/final_results_Bbuchong.csv", row.names = FALSE)

# 保存结果
write.csv(final_results, file = "/root/union2/xianzhugene/B/final_results_B.csv", row.names = FALSE)


cd4_cells <- subset(seurat_obj, subset = celltype2 == "NK cell")
cd4_cells <- subset(seurat_obj, subset = celltype2 == "CD8+ T cell")
cd4_cells <- subset(seurat_obj, subset = celltype2 == "Monocyte")
cd4_cells <- subset(seurat_obj, subset = celltype2 == "B cell")
cd4_cells <- subset(seurat_obj, subset = celltype2 == "Dendritic cell")







