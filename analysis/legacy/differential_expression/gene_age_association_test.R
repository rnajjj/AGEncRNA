#对单个基因与年龄的关系进行统计分析

# 加载必要包 ----------------------------------------------------------------
library(Seurat)        # 单细胞数据处理
library(ggplot2)       # 可视化
library(nlme)          # 混合效应模型替代方案（核心替代包）
library(ggpubr)        # 图形排版增强
library(Matrix)        # 稀疏矩阵支持
library(GLMMadaptive)  # 零膨胀模型（不受替代影响）
library(glmmTMB)
library(dplyr)
# 1. 数据准备 --------------------------------------------------------------
# 读取Seurat对象（注意文件路径需根据实际情况修改）
seurat_obj <- readRDS("/root/union2/tezheng/objzhushiwanbi_geneanno1_50new.rds")

# 提取B细胞亚群
seurat_obj <- subset(seurat_obj, subset = celltype2 == "B cell")

# 2. 创建分析数据框 --------------------------------------------------------
df <- data.frame(
  TALAM1 = FetchData(seurat_obj, "TALAM1")[, 1],  # 提取TALAM1表达量
  Age = as.numeric(seurat_obj@meta.data$age),     # 转换为数值型年龄
  Donor = factor(seurat_obj@meta.data$personid)   # 供体ID转换为因子
) %>% na.omit()                                   # 删除缺失值

# 3. 混合效应模型 ----------------------------------------------------------
# 模型1：仅包含随机截距（供体效应）
lme_intercept <- lme(
  fixed = TALAM1 ~ Age,          # 固定效应公式
  random = ~1|Donor,             # 随机截距：不同供体的基线差异
  data = df,                     # 使用数据框
  method = "REML",               # 使用限制性最大似然估计
  control = lmeControl(opt = "optim") # 优化算法选择
)

# 模型2：包含随机截距和随机斜率（年龄效应随供体变化）
lme_slope <- lme(
  fixed = TALAM1 ~ Age,
  random = ~Age|Donor,           # 随机效应结构：允许年龄斜率变化
  data = df,
  method = "REML",
  control = lmeControl(opt = "optim", msMaxIter = 100) # 增加最大迭代次数
)

# 4. 模型比较 --------------------------------------------------------------
# 使用似然比检验比较模型复杂度
model_compare <- anova(lme_intercept, lme_slope)

# 打印比较结果
cat("模型比较结果：\n")
print(model_compare)

# 5. 零膨胀混合模型（需要保持原GLMMadaptive代码） -----------------------------
# 注意：nlme无法处理零膨胀模型，此部分代码保持原样
zip_model <- mixed_model(
  fixed = TALAM1 ~ Age,
  random = ~1|Donor,
  zi_fixed = ~Age,               # 零膨胀固定效应
  zi_random = ~1|Donor,          # 零膨胀随机效应
  data = df,
  family = zi.negative.binomial()
)


# 拟合零膨胀负二项混合效应模型
zinb_mixed <- glmmTMB(
  TALAM1 ~ Age + (1 | Donor),
  ziformula = ~ Age,
  family = nbinom2,  # 负二项分布，适用于过度离散的数据
  data = df
)


# 拟合二次多项式___TALAM1地最优
lme_poly <- lme(
  fixed = TALAM1 ~ Age + I(Age^2),
  random = ~1 | Donor,
  data = df,
  method = "REML",
  control = lmeControl(opt = "optim")
)

summary(lme_poly)

#目前最好，分年龄段的回归
# 50岁
df$age_old <- ifelse(df$Age >65, 1, 0)  # 定义阈值变量（>65岁为1，否则为0）

lme_segment <- lme(
  fixed = TALAM1 ~ age_old,     # 固定效应：老年组 vs 非老年组
  random = ~1 | Donor,          # 随机效应：不同Donor的截距差异
  data = df, 
  method = "REML"
)
summary(lme_segment)






#  3段式回归检验

df$age_segment <- cut(
  df$Age,
  breaks = c(0, 45, 75, 100),
  labels = c("Young", "Middle", "Old"),
  right = FALSE
)

df$age_segment <- relevel(df$age_segment, ref="Middle")

lme_3seg <- lme(
  fixed = TALAM1 ~ age_segment,
  random = ~1 | Donor,
  data = df,
  method = "REML"
)












# 拟合广义加性混合模型
gam_model <- gamm(
  TALAM1 ~ s(Age),
  random = list(Donor = ~1),
  data = df
)

summary(gam_model$gam)

# 可视化
plot(gam_model$gam, residuals = TRUE, se = TRUE)

# 6. 模型结果摘要 ----------------------------------------------------------

# 混合效应模型1（随机截距）
summary(lme_intercept)

# 混合效应模型2（随机截距和随机斜率）
summary(lme_slope)

# 零膨胀混合模型
summary(zip_model)







# 创建数据框，包括 AgeGroup
df2 <- data.frame(
  TALAM1 = FetchData(seurat_obj, "TALAM1")[, 1],
  Age = as.numeric(seurat_obj@meta.data$age),
  Donor = factor(seurat_obj@meta.data$personid),
  AgeGroup = factor(seurat_obj@meta.data$agegroup)
) %>% na.omit()  # 删除包含缺失值的行

# 计算每个年龄组的平均表达量、标准差、样本量和标准误
df2_grouped <- df2 %>%
  group_by(AgeGroup) %>%
  summarize(
    Mean_TALAM1 = mean(TALAM1),
    SD_TALAM1 = sd(TALAM1),
    N = n(),
    SE_TALAM1 = SD_TALAM1 / sqrt(N)
  )

# 绘制趋势图
ggplot(df2_grouped, aes(x = AgeGroup, y = Mean_TALAM1)) +
  geom_point(size = 3, color = "blue") +  # 绘制数据点
  geom_line(aes(group = 1), color = "blue") +  # 连接数据点的线
  geom_errorbar(aes(ymin = Mean_TALAM1 - SE_TALAM1, ymax = Mean_TALAM1 + SE_TALAM1), width = 0.2, color = "blue") +  # 添加误差条
  labs(
    title = "按年龄组计算的TALAM1平均表达量",
    x = "年龄组",
    y = "平均TALAM1表达量"
  ) +
  theme_minimal()  # 使用简洁的主题





# 中心化Age
df3 <- df %>%
  mutate(
    Age_centered = Age - mean(Age, na.rm = TRUE),
    Age2_centered = Age_centered^2,
    Age3_centered = Age_centered^3
  )

# 拟合三次多项式模型
lme_poly3 <- lme(
  fixed = TALAM1 ~ Age_centered + Age2_centered + Age3_centered,
  random = ~1 | Donor,
  data = df3,
  method = "REML",
  control = lmeControl(opt = "optim")
)

summary(lme_poly3)


