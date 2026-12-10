##################################################################################################################################################
##################################################################################################################################################
##################################################################################################################################################
# 测试版本
# 共表达分析

# 加载所需R包
library(Seurat)        # 单细胞数据处理
library(dplyr)         # 数据操作
library(psych)         # 相关性计算

### 1. 导入B细胞单细胞表达矩阵数据（假设为Seurat对象）
# 读取全部单细胞数据（示例：B_cell_seurat.rds）
seurat_obj <- readRDS("/root/union2/tezheng/objzhushiwanbi_geneanno1_50new11.rds")

# 筛选其中B细胞表达数据
CD4cell <- subset(seurat_obj, subset = celltype2 == "CD4+ T cell")

# 检查数据：确保表达矩阵存在且为非空
# 假设原始数据存储在RNA assay中，counts为未标准化矩阵
DefaultAssay(bcell) <- "RNA"



### 2. 过滤低表达基因（保留在至少10个细胞中表达的基因）
# 提取 counts 矩阵
counts <- GetAssayData(bcell, assay = "RNA", layer = "counts")

# 筛选在至少10个细胞中表达的基因
genes_to_keep <- rownames(counts)[Matrix::rowSums(counts > 0) >= 10]

# 过滤低表达基因
bcell <- subset(bcell, features = genes_to_keep)



### 3. 数据标准化（LogNormalize方法）
bcell <- NormalizeData(
  object = bcell,
  normalization.method = "LogNormalize",  # 单细胞常用标准化方法
  scale.factor = 10000                    # 缩放因子，默认值
)



### 4. 选取目标非编码RNA，计算其与所有mRNA的Spearman相关性
# 提取标准化后的表达矩阵（行=基因，列=细胞）
exp_matrix <- GetAssayData(bcell, assay = "RNA", layer = "data")  # 对数转换后的数据

# 定义目标非编码RNA列表
target_ncRNAs <- c("7SK.4","ENSG00000280441","ENSG00000278996","ENSG00000257322","ENSG00000289100","ENSG00000272256","ENSG00000272211","CHASERR","ENSG00000289474","ENSG00000287351","ANKRD36BP1","ENSG00000265987","TALAM1","ENSG00000289380"

                    )

# 创建空列表存储所有结果
all_results <- list()

# 循环处理每个lncRNA ------------------------------------------------------------
# 使用for循环遍历目标lncRNA列表中的每个元素
# 初始化计数器和总数统计
total_ncRNAs <- length(target_ncRNAs)  # 获取目标ncRNA总数
processed_count <- 0                   # 初始化已处理计数器

# 循环处理每个ncRNA ------------------------------------------------------------
for (ncRNA in target_ncRNAs) {
  # 更新计数器
  processed_count <- processed_count + 1
  
  # 调试信息：显示当前处理进度
  message("\n正在处理第 ", processed_count, "/", total_ncRNAs, " 个ncRNA: ", ncRNA,
          " (", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), ")")
  
  # 第一步：数据校验 -----------------------------------------------------------
  if (!ncRNA %in% rownames(exp_matrix)) {
    warning_msg <- paste("目标RNA", ncRNA, "不在表达矩阵中，已跳过")
    # 调试信息：带编号的警告提示
    message("!! 警告 [", processed_count, "/", total_ncRNAs, "]: ", warning_msg)
    warning(warning_msg)
    next
  }
  
  # 调试信息：开始计算提示
  message("√ 开始计算相关性...")
  
  # 第二步：计算相关性 ---------------------------------------------------------
  cor_results <- psych::corr.test(
    x = t(as.matrix(exp_matrix)),
    y = as.vector(exp_matrix[ncRNA, ]),
    method = "spearman",
    adjust = "none"
  )
  
  # 检查 cor_results 结果的长度
  message("调试信息：cor_results$r 行数: ", length(cor_results$r))
  message("调试信息：cor_results$p 行数: ", length(cor_results$p))
  message("调试信息：exp_matrix 列数: ", ncol(exp_matrix))
  
  if (length(cor_results$r) != nrow(exp_matrix) || length(cor_results$p) != nrow(exp_matrix)) {
    warning("cor_results 长度与 exp_matrix 列数不匹配，跳过当前 ncRNA: ", ncRNA)
    next
  }
  
  # 第三步：整理结果 -----------------------------------------------------------
  result_df <- data.frame(
    ncRNA = rep(ncRNA, nrow(exp_matrix)),  # 确保长度一致
    gene = rownames(exp_matrix),           # 使用基因名，确保行数一致
    rho = as.vector(cor_results$r),        # 确保转换为向量
    p.value = as.vector(cor_results$p)     # 确保转换为向量
  )
  
  # 检查 result_df 的行数
  message("调试信息：result_df 行数: ", nrow(result_df))
  
  # 第四步：多重检验校正 -------------------------------------------------------
  result_df$FDR <- p.adjust(result_df$p.value, method = "BH")
  
  # 检查显著基因数
  message("调试信息：显著基因数 (FDR < 0.1): ", 
          sum(result_df$FDR < 0.1, na.rm = TRUE))
  
  # 第五步：筛选显著结果 -------------------------------------------------------
  coexpressed_genes <- result_df %>%
    dplyr::filter(abs(rho) > 0.4 & FDR < 0.1) %>%
    dplyr::arrange(desc(abs(rho)))
  
  # 检查 coexpressed_genes 的行数
  message("调试信息：筛选后保留基因数: ", nrow(coexpressed_genes),
          " (|rho|>0.4 & FDR<0.1)")
  
  # 第六步：存储结果 -----------------------------------------------------------
  all_results[[ncRNA]] <- coexpressed_genes
  
  # 调试信息：当前处理完成
  message("√ 处理完成！耗时: ", 
          round(system.time({})[3], 2), " 秒")  # 此处可添加实际耗时统计
}
# 合并所有结果
final_results <- do.call(rbind, all_results)

# 输出最终结果
write.csv(final_results, "/root/union2/cellmarker/B/all_coexpressed_genes.csv", row.names = FALSE)






##################################################################################################################################################
##################################################################################################################################################
##################################################################################################################################################
# 正式运行版本
# 这个版本的共表达分析，是仅在表达出相关基因的细胞中进行分析，理应更为精确



# 共表达分析

# 加载所需R包
library(Seurat)        # 单细胞数据处理
library(dplyr)         # 数据操作
library(psych)         # 相关性计算

### 1. 导入B细胞单细胞表达矩阵数据（假设为Seurat对象）
# 读取全部单细胞数据（示例：B_cell_seurat.rds）
bcell <- readRDS("/root/union2/tezheng/objzhushiwanbi_geneanno1_50new.rds")

# 筛选其中B细胞表达数据
bcell <- subset(bcell, subset = celltype2 == "B cell")

# 检查数据：确保表达矩阵存在且为非空
# 假设原始数据存储在RNA assay中，counts为未标准化矩阵
DefaultAssay(bcell) <- "RNA"



### 2. 过滤低表达基因（保留在至少10个细胞中表达的基因）
# 提取 counts 矩阵
counts <- GetAssayData(bcell, assay = "RNA", layer = "counts")

# 筛选在至少10个细胞中表达的基因
genes_to_keep <- rownames(counts)[Matrix::rowSums(counts > 0) >= 10]

# 过滤低表达基因
bcell <- subset(bcell, features = genes_to_keep)



### 3. 数据标准化（LogNormalize方法）
bcell <- NormalizeData(
  object = bcell,
  normalization.method = "LogNormalize",  # 单细胞常用标准化方法
  scale.factor = 10000                    # 缩放因子，默认值
)



### 4. 选取目标非编码RNA，计算其与所有mRNA的Spearman相关性
# 提取标准化后的表达矩阵（行=基因，列=细胞）
exp_matrix <- GetAssayData(bcell, assay = "RNA", layer = "data")  # 对数转换后的数据

# 定义目标非编码RNA列表
target_ncRNAs <- c("7SK.4","ENSG00000280441","ENSG00000278996","ENSG00000257322","ENSG00000289100","ENSG00000272256","ENSG00000272211","CHASERR","ENSG00000289474","ENSG00000287351","ANKRD36BP1","ENSG00000265987","TALAM1","ENSG00000289380"
                   
)

# 创建空列表存储所有结果
all_results <- list()

# 循环处理每个lncRNA ------------------------------------------------------------
# 使用for循环遍历目标lncRNA列表中的每个元素
# 初始化计数器和总数统计
total_ncRNAs <- length(target_ncRNAs)  # 获取目标ncRNA总数
processed_count <- 0                   # 初始化已处理计数器

# 循环处理每个ncRNA ------------------------------------------------------------
for (ncRNA in target_ncRNAs) {
  # 更新计数器
  processed_count <- processed_count + 1
  
  # 每一个循环都要筛选出表达该ncRNA的细胞亚群
  expressed_cells <- which(exp_matrix[ncRNA, ] > 0)
  sub_matrix <- exp_matrix[, expressed_cells]
  
  # 调试信息：显示当前处理进度
  message("\n正在处理第 ", processed_count, "/", total_ncRNAs, " 个ncRNA: ", ncRNA,
          " (", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), ")")
  
  # 第一步：数据校验 -----------------------------------------------------------
  if (!ncRNA %in% rownames(sub_matrix)) {
    warning_msg <- paste("目标RNA", ncRNA, "不在表达矩阵中，已跳过")
    # 调试信息：带编号的警告提示
    message("!! 警告 [", processed_count, "/", total_ncRNAs, "]: ", warning_msg)
    warning(warning_msg)
    next
  }
  
  # 调试信息：开始计算提示
  message("√ 开始计算相关性...")
  
  # 第二步：计算相关性 ---------------------------------------------------------
  cor_results <- psych::corr.test(
    x = t(as.matrix(sub_matrix)),
    y = as.vector(sub_matrix[ncRNA, ]),
    method = "spearman",
    adjust = "none"
  )
  
  # 检查 cor_results 结果的长度
  message("调试信息：cor_results$r 行数: ", length(cor_results$r))
  message("调试信息：cor_results$p 行数: ", length(cor_results$p))
  message("调试信息：sub_matrix 列数: ", ncol(sub_matrix))
  
  if (length(cor_results$r) != nrow(sub_matrix) || length(cor_results$p) != nrow(sub_matrix)) {
    warning("cor_results 长度与 sub_matrix 列数不匹配，跳过当前 ncRNA: ", ncRNA)
    next
  }
  
  # 第三步：整理结果 -----------------------------------------------------------
  result_df <- data.frame(
    ncRNA = rep(ncRNA, nrow(sub_matrix)),  # 确保长度一致
    gene = rownames(sub_matrix),           # 使用基因名，确保行数一致
    rho = as.vector(cor_results$r),        # 确保转换为向量
    p.value = as.vector(cor_results$p)     # 确保转换为向量
  )
  
  # 检查 result_df 的行数
  message("调试信息：result_df 行数: ", nrow(result_df))
  
  # 第四步：多重检验校正 -------------------------------------------------------
  result_df$FDR <- p.adjust(result_df$p.value, method = "BH")
  
  # 检查显著基因数
  message("调试信息：显著基因数 (FDR < 0.1): ", 
          sum(result_df$FDR < 0.1, na.rm = TRUE))
  
  # 第五步：筛选显著结果 -------------------------------------------------------
  coexpressed_genes <- result_df %>%
    dplyr::filter(abs(rho) > 0.4 & FDR < 0.1) %>%
    dplyr::arrange(desc(abs(rho)))
  
  # 检查 coexpressed_genes 的行数
  message("调试信息：筛选后保留基因数: ", nrow(coexpressed_genes),
          " (|rho|>0.4 & FDR<0.1)")
  
  # 第六步：存储结果 -----------------------------------------------------------
  all_results[[ncRNA]] <- coexpressed_genes
  
  # 调试信息：当前处理完成
  message("√ 处理完成！耗时: ", 
          round(system.time({})[3], 2), " 秒")  # 此处可添加实际耗时统计
}
# 合并所有结果
final_results <- do.call(rbind, all_results)

# 输出最终结果
write.csv(final_results, "/root/union2/cellmarker/B/filtered_all_coexpressed_genes.csv", row.names = FALSE)



##################################################################################################################################################
##################################################################################################################################################
##################################################################################################################################################
# 需要对计算出的共表达模块进行2次筛选，选择 强相关、正相关的基因

# 1. 从本地D盘读取文件 filtered_all_coexpressed_genes.csv

# 2. 文件内部格式如下，有5列，这是头部内容
"ncRNA","gene","rho","p.value","FDR"
"7SK.4","7SK.4",1,0,0
"7SK.4","MT-ATP6",-0.60518009627345,0,0
"7SK.4","ARHGAP15",-0.590377870237491,0,0
"7SK.4","MT-ND4",-0.578183801381857,2.64671006002407e-316,1.68959353456787e-312
"7SK.4","PRKCB",-0.575932935862819,2.68684037511334e-313,1.37216937957038e-309
"7SK.4","AFF3",-0.575754273763214,4.6439112221388e-313,1.97637121762191e-309
"7SK.4","BANK1",-0.569329122945878,1.30757094791807e-304,4.7698320221554e-301
"7SK.4","OSBPL10",-0.568334518802446,2.55753070819749e-303,8.16331832922787e-300
"7SK.4","ARHGAP24",-0.567429469025194,3.79379778528396e-302,1.07638473830251e-298

# 3. 
































