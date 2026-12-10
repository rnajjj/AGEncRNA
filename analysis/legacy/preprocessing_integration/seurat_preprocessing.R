# ------------------------------------------------------------------------------
# -----                                                                    -----
# -----                        AD APOE Project                             -----
# -----                                                                    -----
# -----                           Gate Lab                                 -----
# -----                     Northwestern University                        -----
# -----                                                                    -----
# ------------------------------------------------------------------------------
#
# Date: 08-16-2022
# Written by: Natalie Piehl
# Summary: Preprocess RNA with Seurat
#
#-------------------------------------------------------------------------------
# Initialization

# 加载所需的R库
suppressMessages({
  library("plyr")  # 数据处理和合并
  library("tidyverse")  # 数据处理和可视化
  library("Seurat")  # 单细胞分析
  library("ggthemes")  # ggplot2主题
  library("ggrepel")  # 文本标签
  library("grid")  # 绘图布局
  library("DoubletFinder")  # 双细胞检测
  library("doMC")  # 多核并行计算
  library("xlsx")  # Excel文件读写
  library("RColorBrewer")  # 颜色管理
})

# 初始化输入参数
soupx_dir <- "/path/to/soupx/results/"  # SoupX结果文件路径
metadata_path <- "/path/to/metadata.xlsx"  # 元数据文件路径
output_dir <- "/path/to/output/folder/"  # 输出文件夹路径
prefiltering_qc_plot_dir <- paste0(output_dir, "prefiltering_qc_plots/")  # 过滤前QC图路径
postfiltering_qc_plot_dir <- paste0(output_dir, "postfiltering_qc_plots/")  # 过滤后QC图路径
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)  # 创建输出文件夹
dir.create(prefiltering_qc_plot_dir, showWarnings = FALSE, recursive = TRUE)  # 创建过滤前QC图文件夹
dir.create(postfiltering_qc_plot_dir, showWarnings = FALSE, recursive = TRUE)  # 创建过滤后QC图文件夹

# 设置并行计算的核心数量
registerDoMC(cores = 12)

#-------------------------------------------------------------------------------
# 生成Seurat对象

# 获取SoupX校正后的计数文件夹
soupx_sample_dirs <- list.dirs(path = soupx_dir, full.names = TRUE, recursive = FALSE)  # 样本文件夹路径
samples <- list.dirs(path = soupx_dir, full.names = FALSE, recursive = FALSE)  # 样本名称
samples

# 定义函数加载Seurat对象
load_seurat <- function(dir) {
  counts <- Read10X(dir)  # 读取10X计数矩阵
  project <- tail(unlist(strsplit(dir, "/")), 1)  # 提取项目名称
  return(CreateSeuratObject(counts = counts, project = project,
                            min.cells = 3, min.features = 200))  # 创建Seurat对象
}

# 对所有样本应用Seurat加载函数
seurat_object_list <- sapply(soupx_sample_dirs, load_seurat)

#-------------------------------------------------------------------------------
# 使用DoubletFinder检测双细胞

# 定义双细胞形成率
doublet_formation_rate <- 0.054  # 双细胞形成比例
print(paste0("Using doublet formation rate of ", doublet_formation_rate))

# 定义运行DoubletFinder的函数
run_doubletfinder <- function(s) {
  ## 正常数据处理流程
  s <- s %>% NormalizeData() %>% FindVariableFeatures() %>% ScaleData()  # 数据标准化和特征提取
  
  # 运行TSNE聚类
  s <- RunPCA(s, features = VariableFeatures(object = s))  # PCA降维
  s <- FindNeighbors(s, dims = 1:12)  # 查找邻居
  s <- FindClusters(s, resolution = 0.3)  # 聚类
  s <- RunTSNE(s, dims = 1:12)  # TSNE降维
  
  ## 参数扫面确定pK值（无真实标注）--------------------------------------
  sweep.res.list <- paramSweep_v3(s, PCs = 1:12, sct = FALSE)  # 参数扫描
  sweep.stats <- summarizeSweep(sweep.res.list, GT = FALSE)  # 汇总扫描结果
  bcmvn <- find.pK(sweep.stats)  # 确定最佳pK值
  max_index <- which.max(bcmvn$BCmetric)  # 找到最大BC值的索引
  optimal_pK <- as.numeric(as.character(bcmvn[max_index, "pK"]))  # 最优pK值
  
  ## 计算同源性双细胞比例 ----------------------------------------------
  annotations <- s@meta.data$seurat_clusters  # 获取聚类结果
  homotypic.prop <- modelHomotypic(annotations)  # 估算同源双细胞比例
  nExp_poi <- round(doublet_formation_rate*nrow(s@meta.data))  # 预计双细胞数
  nExp_poi.adj <- round(nExp_poi*(1-homotypic.prop))  # 调整后的双细胞数
  print(s)
  
  ## 使用不同分类严格性运行DoubletFinder ------------------------------
  s <- doubletFinder_v3(s, PCs = 1:12, pN = 0.25, pK = optimal_pK,
                        nExp = nExp_poi, reuse.pANN = FALSE, sct = FALSE)  # 运行双细胞检测
  
  ## 重命名分类列
  colnames(s@meta.data)[ grep("DF.classifications*", colnames(s@meta.data)) ] <- "DF.classifications"
  print(table(s[["DF.classifications"]]))  # 输出双细胞分类结果
  
  return(s)
}

# 对所有样本应用DoubletFinder函数
seurat_object_list <- mclapply(seurat_object_list, run_doubletfinder,
                               mc.cores = 12)

#-------------------------------------------------------------------------------
# 合并所有Seurat对象

# 合并对象
s <- merge(seurat_object_list[[1]],
           unlist(seurat_object_list,
                  use.names = FALSE)[2:length(seurat_object_list)],
           add.cell.ids = samples,
           project = "AD_APOE")  # 按样本合并为一个Seurat对象
s

# 保存合并后的Seurat对象
save(s, file = paste0(output_dir, "s_rawmerge"))

#-------------------------------------------------------------------------------
# 添加元数据

# 加载元数据
meta <- read.xlsx(metadata_path, sheetIndex = 3)  # 从Excel读取元数据

# 提取细胞条码和ID
ids <- s[["orig.ident"]]

# 格式化元数据ID
meta$id <- paste0("G", meta$Patient_ID)  # 按患者ID生成元数据ID
for (i in seq(nrow(meta))) {
  if (meta$Study_year[i] != 1) {
    meta$id[i] <- paste0(meta$id[i], "_y", meta$Study_year[i])  # 添加研究年份
  }
}
meta[which(meta$id %in% c("G1241_y3", "G906_y3")),
     "id"] <- c("G1241_Y3", "G906_Y3")  # 修正特定ID格式
meta <- relocate(meta, id)  # 调整列顺序

# 筛选感兴趣的元数据列
meta <- meta[,c("id", "Age", "Sex", "Diagnosis",
                "APOE_genotype", "Used_for_exp")]  # 提取感兴趣的列
names(meta) <- c("id", "Age", "Sex", "Diagnosis",
                 "APOE_genotype", "Experiment")  # 重命名列名

# 映射实验类型
meta$Experiment <- mapvalues(meta$Experiment,
                             from = c("", "N", "Y"),
                             to = c("RNA_ATAC_diffyear",
                                    "RNA",
                                    "RNA_ATAC"))  # 映射实验标注

# 添加排序天数
meta$Sort_day <- c(rep(1,3), rep(2,4), rep(3,3), rep(4,7),
                   rep(5,7), rep(6,7), rep(7, 8), rep(8, 6), 3, rep(9,6))  # 添加排序天数

# 删除所有pANN列
s@meta.data <- s@meta.data %>% select(-contains("pANN"))
s[["RNA_snn_res.0.3"]] <- NULL  # 删除特定列
s[["seurat_clusters"]] <- NULL  # 删除聚类结果

# 合并元数据到细胞条码
meta_bycell <- merge(ids, meta, all.x = TRUE,
                     by.x = "orig.ident", by.y = "id")  # 合并元数据
rownames(meta_bycell) <- rownames(ids)

# 添加元数据
s <- AddMetaData(object = s,
                 metadata = meta_bycell)  # 将元数据添加到Seurat对象

# 设置元数据因子等级
s@meta.data$Diagnosis <- factor(s@meta.data$Diagnosis,
                                levels = c("Healthy Control", "Alzheimers Disease"))  # 设置疾病因子
s@meta.data$Age <- factor(s@meta.data$Age,
                          levels = seq(100))  # 设置年龄因子
s@meta.data$Sort_day <- factor(s@meta.data$Sort_day,
                               levels = seq(10))  # 设置排序天数因子

#-------------------------------------------------------------------------------
# 生成QC图表

# 计算线粒体基因比例
s[["percent.mt"]] <- PercentageFeatureSet(s, pattern = "^MT-")  # 计算线粒体基因比例

# 定义生成QC图表的函数
run_qc <- function(qc_plot_dir) {
  # 每个样本的细胞计数
  Idents(s) <- 'orig.ident'
  cell_counts <- table(s[["orig.ident"]]) %>% as.data.frame
  myplot <- ggplot(cell_counts, aes(x = Var1, y = Freq, fill = Var1)) +
    geom_bar(stat="identity") +  # 绘制柱状图
    theme_Publication_blank() +
    theme(legend.position = "none",
          axis.text.x = element_text(size = 8, angle = 90, hjust = 1, vjust = 0.5)) +
    scale_y_continuous(expand = c(0,0)) +
    labs(x = "Sample ID",
         y = "Number of Doublets",
         title = "Number of Cells per Sample ID")  # 设置图表标题和轴标签
  set_panel_size(myplot, file=paste0(qc_plot_dir, "nCells_ID.pdf"),
                 width=unit(8, "in"), height=unit(4, "in"))  # 保存图表到PDF
  
  ...
  # (代码中的其他QC图部分省略)
}

# 运行QC分析
run_qc(prefiltering_qc_plot_dir)

#-------------------------------------------------------------------------------
# 过滤并重新运行QC分析

# 筛选单细胞
s <- subset(s, subset = DF.classifications == "Singlet")  # 过滤双细胞
print("Before removing high mitochondrial content cells...")
s
# 删除线粒体基因比例过高的细胞
s <- subset(s, subset = percent.mt < 10)  # 设置线粒体基因阈值
print("After removing high mitochondrial content cells...")
s

# 重新运行QC分析
run_qc(postfiltering_qc_plot_dir)

#-------------------------------------------------------------------------------
# 运行降维分析

# 生成带批次效应的PCA
s <- NormalizeData(s,
                   normalization.method = "LogNormalize",
                   scale.factor = 10000)  # 数据标准化
s <- FindVariableFeatures(s,
                          selection.method = "vst",
                          nfeatures = 2000)  # 找到可变基因
s <- ScaleData(s)  # 数据标准化
s <- RunPCA(object = s)  # PCA降维

# 聚类细胞
s <- FindNeighbors(s, dims = 1:12)  # 查找邻居
s <- FindClusters(s, resolution = 0.3)  # 聚类
s <- RunUMAP(s, dims = 1:12)  # UMAP降维

# ...
# (PCA和UMAP绘图部分省略)

# 导出Seurat对象
save(s, file = paste0(output_dir, "s_qced"))
