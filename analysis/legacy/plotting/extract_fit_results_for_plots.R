#提取支持画图的拟合分析结果
# 加载需要的包
library(Seurat)
library(ggplot2)
library(Matrix)
library(dplyr)
library(biomaRt)
# 2.3 趋势分析优化
library(reshape2)


seurat_obj <- readRDS("/root/union2/tezheng/objzhushiwanbi_geneanno1_50new11.rds")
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

# 转换为密集矩阵（如果尚未转换）
cd4_avg_dense <- as.matrix(cd4_avg)

# 定义目标基因列表
target_genes <- c(
  "WAC-AS1","ADAMTSL4-AS2","AFG3L1P","CCDC13-AS2","ENSG00000291236","ENSG00000269958","ENSG00000253200","ENSG00000282772",
  "ENSG00000288856","ENSG00000273314","ENSG00000290515","ENSG00000286045","ENSG00000258623","ENSG00000259732","ENSG00000290846",
  "ENSG00000277581","ENSG00000289303","RNA5SP532","ENSG00000289835","FAM215A","ENSG00000293517","ENSG00000240040","ENSG00000226332",
  "ENSG00000228838","ENSG00000260304","ENSG00000286999","ENSG00000284994","LINC02109","RN7SKP130","LINC01143","ENSG00000236006",
  "ENSG00000293436","ENSG00000288773","LINC02637"
)

# 批量提取（按行名）
gene_expression_batch <- cd4_avg_dense[target_genes, ]

# 查看结果（矩阵格式）
gene_expression_batch

# 转换为数据框并添加基因名列
gene_expression_df <- as.data.frame(gene_expression_batch) %>%
  tibble::rownames_to_column("Gene")

write.csv(gene_expression_df, file = "/root/union2/output_database/cellexpre/dcexpre.csv", row.names = FALSE)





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


# 尝试拟合分段线性
# 加载必要包
library(purrr)
library(dplyr)
library(broom)
library(segmented)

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
    
    # ------------------------- 新增代码：计算拐点处表达量 -------------------------
    intercept <- coef(lm_seg)[1]                # 提取截距
    slope_before_seg <- coef(lm_seg)[2]          # 拐点前斜率
    expression_at_psi <- intercept + slope_before_seg * psi_est  # 计算拐点处表达量
    
    # ------------------------- 新增代码：保存斜率 -------------------------
    slope_before <- slope_before  # 从上方提取
    slope_after <- slope_after
  } else {
    psi_est <- NA_real_  # 明确指定NA类型为数值型
    psi_se <- NA_real_
    
    expression_at_psi <- NA_real_  # 新增：拐点表达量设为NA
    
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
  results <- tibble(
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
    slope_after = slope_after,
    
    expression_at_psi = expression_at_psi  # 新增：将拐点表达量加入结果
  )
  
  return(results)
}

# 定义目标基因列表
target_genes <- c(
  "ENSG00000258053.1","SYNE1.AS1.1","LSP1P5.1"
)

# 全基因组批量分析（改为仅分析目标基因）
results <- cd4_avg_long %>%
  filter(Gene %in% target_genes) %>%    # 筛选目标基因
  group_by(Gene) %>%
  group_modify(~ fit_models(.x)) %>%
  ungroup()


results$FDR_seg <- p.adjust(results$p_seg, method = "BH")  # 多重检验校正

# 查看结果
print(results, n = 5, width = Inf)

write.csv(results, file = "/root/union2/output_database/nihenew/dcnihe.csv", row.names = FALSE)




















