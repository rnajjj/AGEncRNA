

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

library(svglite)



####################################################################################################################################################
# 1 去除数量不足的raw样本
# 用于存储细胞数量少于1500的样本路径，要删除少于1500的raw样本
low_cell_samples <- c()

# 遍历每个数据目录
for (dir in data_dir) {
  # 加载数据
  data <- Read10X(data.dir = dir)
  
  # 计算细胞数量
  n_cells <- ncol(data)
  
  # 如果细胞数量少于1500，记录样本路径
  if (n_cells < 1500) {
    low_cell_samples <- c(low_cell_samples, dir)
    cat("样本路径:", dir, "细胞数量:", n_cells, "\n")
  }
}

# 输出所有细胞数量少于2000的样本路径
if (length(low_cell_samples) > 0) {
  cat("\n以下样本的细胞数量少于1500：\n")
  print(low_cell_samples)
} else {
  cat("\n所有样本的细胞数量均大于或等于1500。\n")
}


####################################################################################################################################################
# 2 准备创建对象并进行初步过滤raw样本的初始信息

# 21样本
data_dir1 <- c("/root/database2/result1/2/09/SRR13911909/outs/filtered_feature_bc_matrix",
               "/root/database2/result1/2/10/SRR13911910/outs/filtered_feature_bc_matrix",
               
               "/root/database2/result1/21/32/SRR28637332/outs/filtered_feature_bc_matrix",
               "/root/database2/result1/21/38/SRR28637338/outs/filtered_feature_bc_matrix",
               
               "/root/database2/result1/23/05/SRR29761105/outs/filtered_feature_bc_matrix",
               "/root/database2/result1/23/04/SRR29761104/outs/filtered_feature_bc_matrix",
               "/root/database2/result1/23/03/SRR29761103/outs/filtered_feature_bc_matrix",
               "/root/database2/result1/23/02/SRR29761102/outs/filtered_feature_bc_matrix",
               "/root/database2/result1/23/01/SRR29761101/outs/filtered_feature_bc_matrix", 
               "/root/database2/result1/23/00/SRR29761100/outs/filtered_feature_bc_matrix",
               "/root/database2/result1/23/99/SRR29761099/outs/filtered_feature_bc_matrix",
               "/root/database2/result1/23/82/SRR29761082/outs/filtered_feature_bc_matrix",
               "/root/database2/result1/23/81/SRR29761081/outs/filtered_feature_bc_matrix",
               
               "/root/database2/result1/24/35/SRR28353035/outs/filtered_feature_bc_matrix",
               "/root/database2/result1/24/39/SRR28353039/outs/filtered_feature_bc_matrix",
               
               "/root/database2/result1/26/34/SRR24783234/outs/filtered_feature_bc_matrix",
               "/root/database2/result1/26/33/SRR24783233/outs/filtered_feature_bc_matrix",
               "/root/database2/result1/26/32/SRR24783232/outs/filtered_feature_bc_matrix",
               "/root/database2/result1/26/31/SRR24783231/outs/filtered_feature_bc_matrix",
               "/root/database2/result1/26/28/SRR24783228/outs/filtered_feature_bc_matrix",
               "/root/database2/result1/26/17/SRR24783217/outs/filtered_feature_bc_matrix"
)
# 20 样本
data_dir2 <- c("/root/database2/result1/27/08/SRR27227508/outs/filtered_feature_bc_matrix",
               "/root/database2/result1/27/06/SRR27227506/outs/filtered_feature_bc_matrix",
               "/root/database2/result1/27/04/SRR27227504/outs/filtered_feature_bc_matrix",
               
               "/root/database2/result1/28/94/SRR26157794/outs/filtered_feature_bc_matrix",
               "/root/database2/result1/28/72/SRR26157772/outs/filtered_feature_bc_matrix",
               
               "/root/database2/result1/28/58/SRR14076858/outs/filtered_feature_bc_matrix",
               
               "/root/database2/result1/34/29/SRR26274129/outs/filtered_feature_bc_matrix",
               "/root/database2/result1/34/28/SRR26274128/outs/filtered_feature_bc_matrix",
               
               "/root/database2/result1/35/29/SRR25445829/outs/filtered_feature_bc_matrix",
               "/root/database2/result1/35/30/SRR25445830/outs/filtered_feature_bc_matrix",
               
               "/root/database2/result1/36/75/SRR23696975/outs/filtered_feature_bc_matrix",
               
               "/root/database2/result1/42/71/SRR24714871/outs/filtered_feature_bc_matrix",
               "/root/database2/result1/42/70/SRR24714870/outs/filtered_feature_bc_matrix",
               "/root/database2/result1/42/67/SRR24714867/outs/filtered_feature_bc_matrix",
               "/root/database2/result1/42/66/SRR24714866/outs/filtered_feature_bc_matrix",
               
               "/root/database2/result1/48/59/SRR22356859/outs/filtered_feature_bc_matrix",
               "/root/database2/result1/48/63/SRR22356863/outs/filtered_feature_bc_matrix",
               
               "/root/database2/result1/53/28/SRR21935028/outs/filtered_feature_bc_matrix",
               "/root/database2/result1/53/29/SRR21935029/outs/filtered_feature_bc_matrix",
               "/root/database2/result1/53/31/SRR21935031/outs/filtered_feature_bc_matrix"
)
# 19 样本
data_dir3 <- c("/root/database2/result1/60/L001/sc5p_v2_hs_PBMC_10k_5gex_S1_L001/outs/filtered_feature_bc_matrix",
               "/root/database2/result1/60/L002/sc5p_v2_hs_PBMC_10k_5gex_S1_L002/outs/filtered_feature_bc_matrix",
               
               "/root/database2/result1/62/71/SRR19687971/outs/filtered_feature_bc_matrix",
               "/root/database2/result1/62/70/SRR19687970/outs/filtered_feature_bc_matrix",
               "/root/database2/result1/62/69/SRR19687969/outs/filtered_feature_bc_matrix",
               "/root/database2/result1/62/68/SRR19687968/outs/filtered_feature_bc_matrix",
               
               "/root/database2/result1/62/67/SRR19687967/outs/filtered_feature_bc_matrix",
               "/root/database2/result1/62/66/SRR19687966/outs/filtered_feature_bc_matrix",
               "/root/database2/result1/62/65/SRR19687965/outs/filtered_feature_bc_matrix",
               "/root/database2/result1/62/64/SRR19687964/outs/filtered_feature_bc_matrix",
               
               "/root/database2/result1/62/63/SRR19687963/outs/filtered_feature_bc_matrix",
               "/root/database2/result1/62/62/SRR19687962/outs/filtered_feature_bc_matrix",
               "/root/database2/result1/62/61/SRR19687961/outs/filtered_feature_bc_matrix",
               "/root/database2/result1/62/60/SRR19687960/outs/filtered_feature_bc_matrix",
               
               "/root/database2/result1/62/59/SRR19687959/outs/filtered_feature_bc_matrix",
               "/root/database2/result1/62/58/SRR19687958/outs/filtered_feature_bc_matrix",
               "/root/database2/result1/62/57/SRR19687957/outs/filtered_feature_bc_matrix",
               "/root/database2/result1/62/56/SRR19687956/outs/filtered_feature_bc_matrix",
               
               "/root/database2/result1/78/26new/SRR30150126/outs/filtered_feature_bc_matrix"
)
# 9 样本
data_dir4 <- c(
  "/root/database2/result1/85/22new/ERR8978422/outs/filtered_feature_bc_matrix",
  
  "/root/database2/result1/99/16/SRR15319916/outs/filtered_feature_bc_matrix",
  "/root/database2/result1/99/15/SRR15319915/outs/filtered_feature_bc_matrix",
  "/root/database2/result1/99/14/SRR15319914/outs/filtered_feature_bc_matrix",
  "/root/database2/result1/99/13/SRR15319913/outs/filtered_feature_bc_matrix",
  
  "/root/database2/result1/99/36/SRR15319936/outs/filtered_feature_bc_matrix",
  "/root/database2/result1/99/35/SRR15319935/outs/filtered_feature_bc_matrix",
  "/root/database2/result1/99/34/SRR15319934/outs/filtered_feature_bc_matrix",
  "/root/database2/result1/99/33/SRR15319933/outs/filtered_feature_bc_matrix"
)
# 13 样本
data_dir5 <- c("/root/database2/result1/105/934/SRR29319934/outs/filtered_feature_bc_matrix",
               "/root/database2/result1/105/933/SRR29319933/outs/filtered_feature_bc_matrix",
               
               "/root/database2/result1/105/851/SRR29319851/outs/filtered_feature_bc_matrix",
               "/root/database2/result1/105/850/SRR29319850/outs/filtered_feature_bc_matrix",
               
               "/root/database2/result1/105/770/SRR29319770/outs/filtered_feature_bc_matrix",
               "/root/database2/result1/105/769/SRR29319769/outs/filtered_feature_bc_matrix",
               
               "/root/database2/result1/105/843/SRR29319843/outs/filtered_feature_bc_matrix",
               "/root/database2/result1/105/842/SRR29319842/outs/filtered_feature_bc_matrix",
               
               "/root/database2/result1/105/831/SRR29319831/outs/filtered_feature_bc_matrix",
               "/root/database2/result1/105/830/SRR29319830/outs/filtered_feature_bc_matrix",
               
               "/root/database2/result1/109/14/SRR21728214/outs/filtered_feature_bc_matrix",
               
               "/root/database2/result1/109/94/SRR21728294/outs/filtered_feature_bc_matrix",
               
               "/root/database2/result1/109/92/SRR21728292/outs/filtered_feature_bc_matrix"
               
)
# 22 样本
data_dir6 <- c("/root/database2/result1/110/53/SRR23698453/outs/filtered_feature_bc_matrix",
               "/root/database2/result1/110/52/SRR23698452/outs/filtered_feature_bc_matrix",
               
               "/root/database2/result1/110/63/SRR23698363/outs/filtered_feature_bc_matrix",
               "/root/database2/result1/110/62/SRR23698362/outs/filtered_feature_bc_matrix",
               "/root/database2/result1/110/61/SRR23698361/outs/filtered_feature_bc_matrix",
               "/root/database2/result1/110/60/SRR23698360/outs/filtered_feature_bc_matrix",
               "/root/database2/result1/110/59/SRR23698359/outs/filtered_feature_bc_matrix",
               
               "/root/database2/result1/110/58/SRR23698358/outs/filtered_feature_bc_matrix",
               "/root/database2/result1/110/51/SRR23698351/outs/filtered_feature_bc_matrix",
               "/root/database2/result1/110/50/SRR23698350/outs/filtered_feature_bc_matrix",
               "/root/database2/result1/110/49/SRR23698349/outs/filtered_feature_bc_matrix",
               "/root/database2/result1/110/48/SRR23698348/outs/filtered_feature_bc_matrix",
               
               "/root/database2/result1/110/47/SRR23698347/outs/filtered_feature_bc_matrix",
               "/root/database2/result1/110/46/SRR23698346/outs/filtered_feature_bc_matrix",
               "/root/database2/result1/110/81/SRR23698281/outs/filtered_feature_bc_matrix",
               "/root/database2/result1/110/80/SRR23698280/outs/filtered_feature_bc_matrix",
               "/root/database2/result1/110/79/SRR23698279/outs/filtered_feature_bc_matrix",
               
               "/root/database2/result1/110/269/SRR23698269/outs/filtered_feature_bc_matrix",
               "/root/database2/result1/110/267/SRR23698267/outs/filtered_feature_bc_matrix"
               
) 
# 17样本
data_dir7 <- c(
  "/root/database2/result1/110/263/SRR23698263/outs/filtered_feature_bc_matrix",
  "/root/database2/result1/110/262/SRR23698262/outs/filtered_feature_bc_matrix",
  
  "/root/database2/result1/110/260/SRR23698260/outs/filtered_feature_bc_matrix",
  "/root/database2/result1/110/5802/SRR23698258/outs/filtered_feature_bc_matrix",
  "/root/database2/result1/110/212/SRR23698212/outs/filtered_feature_bc_matrix",
  
  "/root/database2/result1/110/325/SRR23698325/outs/filtered_feature_bc_matrix",
  "/root/database2/result1/110/319/SRR23698319/outs/filtered_feature_bc_matrix",
  "/root/database2/result1/110/318/SRR23698318/outs/filtered_feature_bc_matrix"
)
# 总共121样本
data_dir <- c(data_dir1,data_dir2,data_dir3,data_dir4,data_dir5,data_dir6,data_dir7)


# 第1批整合
sample_names <- c("SRR13911909","SRR13911910","SRR28637332","SRR28637338","SRR29761105","SRR29761104","SRR29761103","SRR29761102","SRR29761101","SRR29761100",
                  "SRR29761099","SRR29761082","SRR29761081","SRR28353035","SRR28353039","SRR24783234","SRR24783233","SRR24783232","SRR24783231","SRR24783228",
                  "SRR24783217",
                  
                  "SRR27227508","SRR27227506","SRR27227504","SRR26157794","SRR26157772","SRR14076858","SRR26274129","SRR26274128","SRR25445829","SRR25445830",
                  "SRR23696975","SRR24714871","SRR24714870","SRR24714867","SRR24714866","SRR22356859","SRR22356863","SRR21935028","SRR21935029","SRR21935031",
                  
                  "sc5p_v2_hs_PBMC_10k_5gex_S1_L001","sc5p_v2_hs_PBMC_10k_5gex_S1_L002",
                  "SRR19687971","SRR19687970","SRR19687969","SRR19687968","SRR19687967","SRR19687966","SRR19687965","SRR19687964","SRR19687963","SRR19687962",
                  "SRR19687961","SRR19687960","SRR19687959","SRR19687958","SRR19687957","SRR19687956","SRR30150126",
                  
                  "ERR8978422", "SRR15319916","SRR15319915","SRR15319914","SRR15319913","SRR15319936","SRR15319935","SRR15319934","SRR15319933",
                  
                  "SRR29319934","SRR29319933","SRR29319851","SRR29319850","SRR29319770","SRR29319769","SRR29319843","SRR29319842","SRR29319831","SRR29319830",
                  "SRR21728214","SRR21728294","SRR21728292",
                  
                  "SRR23698453","SRR23698452",                                          "SRR23698363","SRR23698362","SRR23698361","SRR23698360","SRR23698359",
                  "SRR23698358","SRR23698351","SRR23698350","SRR23698349","SRR23698348","SRR23698347","SRR23698346","SRR23698281","SRR23698280","SRR23698279",
                  "SRR23698269","SRR23698267","SRR23698263","SRR23698262","SRR23698260","SRR23698258",                            "SRR23698212",
                  "SRR23698325","SRR23698319","SRR23698318"
)

personid <- c("2_09","2_10","21_32","21_38","23_05","23_04","23_03","23_02","23_01","23_00",
              "23_99","23_82","23_81","24_35","24_39","26_34","26_33","26_32","26_31","26_28",
              "26_17",
              
              "27_08","27_06","27_04","28_94","28_72","28_58","34_29","34_28","35_29","35_30",
              "36_75","42_71","42_70","42_67","42_66","48_59","48_63","53_28","53_29","53_31",
              
              "60","60","62_71","62_71","62_71","62_71","62_67","62_67","62_67","62_67",
              "62_63","62_63","62_63","62_63","62_59","62_59","62_59","62_59","78_26",
              
              "85","99_16","99_15","99_14","99_13","99_36","99_35","99_34","99_33",
              
              "105_934","105_934","105_851","105_851","105_770","105_770","105_843","105_843","105_831","105_831",
              "109_14", "109_94", "109_92",
              
              "110_454","110_454",                              "110_363","110_363","110_363","110_360","110_360",
              "110_360","110_351","110_351","110_351","110_348","110_348","110_348","110_281","110_281","110_281",
              "110_269","110_269","110_263","110_263","110_260","110_260",                    "110_212",
              "110_325","110_319","110_318"
)

exp_names <- c("2", "2", "21","21","23","23","23","23","23","23",
               "23","23","23","24","24","26","26","26","26","26",
               "26",                                                 
               
               "27","27","27","28","28","28","34","34","35","35",
               "36","42","42","42","42","48","48","53","53","53",
               
               "60","60","62","62","62","62","62","62","62","62",
               "62","62","62","62","62","62","62","62","78",
               
               "85","99","99","99","99","99","99","99","99",
               
               "105","105","105","105","105","105","105","105","105","105",
               "109","109","109",
               
               "110","110",                  "110","110","110","110","110",
               "110","110","110","110","110","110","110","110","110","110",
               "110","110","110","110","110","110",            "110",
               "110","110","110"
)

age <- c("67","73","73","77","67","67","60","66","60","60",
         "74","62","76","17","12","69","72","70","65","80",
         "71",
         
         "24","26","24","53","46","50","55","48","15","15",
         "5","11","11","11","11","36","25","9","9","9",
         
         "27","27","27","27","27","27","39","39","39","39",
         "44","44","44","44","51","51","51","51","8",                               
         
         "43","77","77","77","77","65","65","65","65",
         
         "40","40","42","42","39","39","37","37","40","40",
         "50","50","50",
         
         "66","66",               "82","82","82","63","63",
         "63","68","68","68","83","83","83","57","57","57",
         "69","69","87","87","83","83",          "82",
         "57","87","83"
)

gender <- c("F","F","M","F","M","M","F","F","M","F",
            "M","F","F","F","M","M","M","M","F","F",
            "F",
            
            "M","M","M","F","M","M","F","M","None","None",
            "F","F","M","F","F","None","None","None","None","None",
            
            "M","M","F","F","F","F","F","F","F","F",
            "F","F","F","F","M","M","M","M","None",
            
            "F","F","F","F","F","M","M","M","M",
            
            "M","M","M","M","F","F","M","M","M","M",
            "M","M","F",
            
            "M","M",            "M","M","M","F","F",
            "F","F","F","F","F","F","F","F","F","F",
            "M","M","M","M","F","F",        "M",
            "F","M","F"
)

agegroup <- c("4","4","4","5","4","4","3","4","3","3",
              "4","4","5","1","1","4","4","4","4","5",
              "4",
              
              "1","2","1","3","3","3","3","3","1","1",
              "1","1","1","1","1","2","1","1","1","1",
              
              "2","2","2","2","2","2","2","2","2","2",
              "2","2","2","2","3","3","3","3","1",
              
              "2","5","5","5","5","4","4","4","4",
              
              "2","2","2","2","2","2","2","2","2","2",
              "3","3","3",
              
              "4","4",            "5","5","5","4","4",
              "4","4","4","4","4","4","4","3","3","3",
              "4","4","5","5","5","5",        "5",
              "3","5","5"
)


###############################################################################################################
# 3. 导入数据并创建Seurat对象，同时保留样本标识符
# 创建一个空的列表用于存储各样本的Seurat对象
scRNAlist <- list()

# 循环创建对象
for (i in 1:length(data_dir)) {
  message("\nProcessing: \n", data_dir[i])            # 继续删除不能使用的数据
  
  # 标志变量，用于控制是否跳过当前样本
  skip_sample <- FALSE
  
  # 尝试捕获 Read10X 的错误
  counts <- tryCatch(
    {
      Read10X(data.dir = data_dir[i])  # 把所有内容用10X方式读取
    },
    error = function(e) {
      message("\n!!!\nError in Read10X for sample: ", data_dir[i], "\nError message: ", e$message, "\nSkipping this sample.\n")
      skip_sample <<- TRUE  # 设置标志变量为 TRUE
      return(NULL)
    }
  )
  
  # 如果 skip_sample 为 TRUE，跳过当前样本
  if (skip_sample) next
  
  # 检查 counts 矩阵的完整性
  if (is.null(rownames(counts)) || is.null(colnames(counts))) {
    message("\n!!!\nCounts matrix is missing rownames or colnames for sample: ", data_dir[i], "\nSkipping this sample.\n")
    next
  }
  
  message("Number of cells: ", ncol(counts), "\n")
  
  # 尝试创建 Seurat 对象
  scRNAlist[[i]] <- tryCatch(
    {
      CreateSeuratObject(counts = counts, min.cells = 3, min.features = 200)
    },
    error = function(e) {
      message("\n!!!\nError in CreateSeuratObject for sample: ", data_dir[i], "\nError message: ", e$message, "\nSkipping this sample.\n")
      skip_sample <<- TRUE  # 设置标志变量为 TRUE
      return(NULL)
    }
  )
  
  # 如果 skip_sample 为 TRUE，跳过当前样本
  if (skip_sample) next
  
  message("Number of cells after filtering: ", ncol(scRNAlist[[i]]), "\n")
  
  # 如果细胞数量为 0，跳过当前样本
  if (ncol(scRNAlist[[i]]) == 0) {
    message("\n!!!\nError: Number of cells is 0. Skipping sample: ", data_dir[i], "\n")
    next
  }
  
  # 如果细胞数量少于 500，输出警告信息
  if (ncol(scRNAlist[[i]]) < 500) {
    message("\n!!!\nNumber of cells is less than 500. The sample is ", data_dir[i], "\n")
  }
  
  # 添加样本标识符到 metadata
  scRNAlist[[i]]$sample_names <- sample_names[i]
  scRNAlist[[i]]$exp_names <- exp_names[i]  # 添加样本信息，用于后续批次效应校正
  scRNAlist[[i]]$age <- age[i]
  scRNAlist[[i]]$gender <- gender[i]
  scRNAlist[[i]]$personid <- personid[i]  # 第5批使用了这个，才想起来
  
  # 计算线粒体基因百分比
  scRNAlist[[i]][["percent.mt"]] <- PercentageFeatureSet(scRNAlist[[i]], pattern = "^MT-")
  
  # 过滤线粒体比例
  scRNAlist[[i]] <- subset(scRNAlist[[i]], subset = percent.mt < 15)  # 按20 15 10 3种比例过滤
  
  message("Number of filtered (percent.mt) cells: ", ncol(scRNAlist[[i]]), "\n")
  
  # 如果过滤后细胞数量为 0，跳过当前样本
  if (ncol(scRNAlist[[i]]) == 0) {
    message("\n!!!\nError: Number of filtered (percent.mt) cells is 0. Skipping sample: ", data_dir[i], "\n")
    next
  }
  
  # 如果过滤后细胞数量少于 500，输出警告信息
  if (ncol(scRNAlist[[i]]) < 500) {
    message("\n!!!\nNumber of filtered (percent.mt) cells is less than 500. The sample is ", data_dir[i], "\n")
  }
}


#####################################################################################################################################
# 4. 使用 DoubletFinder 过滤双细胞————这是如果细胞数量不够，自动降低要求的代码，下面是复制的
# 针对第3批次的合并，由于有很多小数据集，所以有些计算不能成功，所以需要列表中一个一个地跑，如果不成功就修改n_neighbors参数
# 启用进度条
handlers(global = TRUE)
# 创建列表存储过滤后数据
scRNAlist_filtered <- list()

with_progress({
  p <- progressor(steps = length(scRNAlist))
  
  for (i in 1:length(scRNAlist)) {
    
    doublet_rate <- 0.075  
    
    scRNAlist[[i]] <- NormalizeData(scRNAlist[[i]])
    
    scRNAlist[[i]] <- FindVariableFeatures(scRNAlist[[i]])
    
    scRNAlist[[i]] <- ScaleData(scRNAlist[[i]])
    
    num_cells <- ncol(scRNAlist[[i]])
    num_genes <- nrow(scRNAlist[[i]])
    desired_npcs <- 50
    max_npcs <- min(num_cells - 1, num_genes - 1)
    npcs_to_use <- min(desired_npcs, max_npcs)
    npcs_to_use <- max(npcs_to_use, 2)
    
    scRNAlist[[i]] <- RunPCA(scRNAlist[[i]], npcs = npcs_to_use)
    
    print(paste("Number of cells:", num_cells))
    print(paste("Number of genes:", num_genes))
    print(paste("Desired npcs:", desired_npcs))
    print(paste("Max possible npcs:", max_npcs))
    print(paste("npcs to use:", npcs_to_use))
    
    # 判断有效主成分数量：计算每个主成分的标准差，选择主成分的标准差大于1的个数
    pca_stdev <- scRNAlist[[i]]@reductions$pca@stdev
    num_effective_pcs <- sum(pca_stdev > 1)  # 标准差大于1的主成分数量
    
    # 如果有效主成分少于10个，则设置实际主成分数量
    num_pcs_to_use <- min(num_effective_pcs, 10)
    
    # 确保 UMAP 使用的主成分数量至少为 2————竟然还有主成分小于2的？？？
    num_pcs_to_use <- max(num_pcs_to_use, 2)
    
    # 根据有效主成分数量调整 FindNeighbors 和 UMAP 中使用的维度数
    scRNAlist[[i]] <- FindNeighbors(scRNAlist[[i]], dims = 1:num_pcs_to_use)
    scRNAlist[[i]] <- FindClusters(scRNAlist[[i]], resolution = 0.4)
    
    # 运行 UMAP 降维以便进行可视化，帮助观察聚类和双细胞检测结果
    scRNAlist[[i]] <- RunUMAP(scRNAlist[[i]], dims = 1:num_pcs_to_use)
    
    # 步骤 1: 选择最优 pK 值，通过扫描多个 pK 参数来计算不同条件下的双细胞检测指标
    sweep.res.list <- paramSweep(scRNAlist[[i]], PCs = 1:num_pcs_to_use, sct = FALSE)
    
    # 使用 summarizeSweep 汇总扫描结果，得到不同 pK 值下的双细胞检测统计指
    sweep.stats <- summarizeSweep(sweep.res.list, GT = FALSE)
    
    # 从扫描统计中选择 BCmetric 指标的最大值对应的 pK 值作为最佳 pK
    bcmvn <- find.pK(sweep.stats)    #显示NULL是正常的
    pk_optimal <- as.numeric(bcmvn[which.max(bcmvn$BCmetric), "pK"])  
    
    # 步骤 2: 估算双细胞数量，依据期望的双细胞比例计算样本中的预期双细胞数量  
    nExp_poi <- round(doublet_rate * ncol(scRNAlist[[i]]))
    
    # 步骤 3: 使用 DoubletFinder 识别双细胞，根据 pN 和最佳 pK 值检测双细胞
    scRNAlist[[i]] <- doubletFinder(    
      scRNAlist[[i]], PCs = 1:num_pcs_to_use, pN = 0.25, pK = pk_optimal, 
      nExp = nExp_poi, reuse.pANN = FALSE, sct = FALSE
    )
    
    classification_column <- colnames(scRNAlist[[i]]@meta.data)[grepl("DF.classifications_", colnames(scRNAlist[[i]]@meta.data))]
    
    print(paste("DoubletFinder classification column for sample", i, ":", classification_column))
    
    scRNAlist[[i]]@meta.data$class_col <- as.vector(FetchData(scRNAlist[[i]], vars = classification_column)[,1])
    
    scRNAlist_filtered[[i]] <- subset(scRNAlist[[i]], subset = class_col == "Singlet")
    
    p()
  }
})



#####################################################################################################################################
# 4.copy. 使用 DoubletFinder 过滤双细胞————不随机调动
# 针对第3批次的合并，由于有很多小数据集，所以有些计算不能成功，所以需要列表中一个一个地跑，如果不成功就修改n_neighbors参数
# 启用进度条
handlers(global = TRUE)
# 创建列表存储过滤后数据
scRNAlist_filtered <- list()

with_progress({
  p <- progressor(steps = length(scRNAlist))
  
  for (i in 1:length(scRNAlist)) {
    
    doublet_rate <- 0.075  
    
    scRNAlist[[i]] <- NormalizeData(scRNAlist[[i]])
    
    scRNAlist[[i]] <- FindVariableFeatures(scRNAlist[[i]])
    
    scRNAlist[[i]] <- ScaleData(scRNAlist[[i]])
    
    scRNAlist[[i]] <- RunPCA(scRNAlist[[i]])
    
    # 判断有效主成分数量：计算每个主成分的标准差，选择主成分的标准差大于1的个数
    pca_stdev <- scRNAlist[[i]]@reductions$pca@stdev
    num_effective_pcs <- sum(pca_stdev > 1)  # 标准差大于1的主成分数量
    
    # 如果有效主成分少于10个，则设置实际主成分数量
    num_pcs_to_use <- min(num_effective_pcs, 10)
    
    # 确保 UMAP 使用的主成分数量至少为 2————竟然还有主成分小于2的？？？
    num_pcs_to_use <- max(num_pcs_to_use, 2)
    
    # 根据有效主成分数量调整 FindNeighbors 和 UMAP 中使用的维度数
    scRNAlist[[i]] <- FindNeighbors(scRNAlist[[i]], dims = 1:num_pcs_to_use)
    scRNAlist[[i]] <- FindClusters(scRNAlist[[i]], resolution = 0.4)
    
    # 运行 UMAP 降维以便进行可视化，帮助观察聚类和双细胞检测结果
    scRNAlist[[i]] <- RunUMAP(scRNAlist[[i]], dims = 1:num_pcs_to_use)
    
    # 步骤 1: 选择最优 pK 值，通过扫描多个 pK 参数来计算不同条件下的双细胞检测指标
    sweep.res.list <- paramSweep(scRNAlist[[i]], PCs = 1:num_pcs_to_use, sct = FALSE)
    
    # 使用 summarizeSweep 汇总扫描结果，得到不同 pK 值下的双细胞检测统计指
    sweep.stats <- summarizeSweep(sweep.res.list, GT = FALSE)
    
    # 从扫描统计中选择 BCmetric 指标的最大值对应的 pK 值作为最佳 pK
    bcmvn <- find.pK(sweep.stats)    #显示NULL是正常的
    pk_optimal <- as.numeric(bcmvn[which.max(bcmvn$BCmetric), "pK"])  
    
    # 步骤 2: 估算双细胞数量，依据期望的双细胞比例计算样本中的预期双细胞数量  
    nExp_poi <- round(doublet_rate * ncol(scRNAlist[[i]]))
    
    # 步骤 3: 使用 DoubletFinder 识别双细胞，根据 pN 和最佳 pK 值检测双细胞
    scRNAlist[[i]] <- doubletFinder(    
      scRNAlist[[i]], PCs = 1:num_pcs_to_use, pN = 0.25, pK = pk_optimal, 
      nExp = nExp_poi, reuse.pANN = FALSE, sct = FALSE
    )
    
    classification_column <- colnames(scRNAlist[[i]]@meta.data)[grepl("DF.classifications_", colnames(scRNAlist[[i]]@meta.data))]
    
    print(paste("DoubletFinder classification column for sample", i, ":", classification_column))
    
    scRNAlist[[i]]@meta.data$class_col <- as.vector(FetchData(scRNAlist[[i]], vars = classification_column)[,1])
    
    scRNAlist_filtered[[i]] <- subset(scRNAlist[[i]], subset = class_col == "Singlet")
    
    p()
  }
})


#######################################################################################################################################################
# 5. 基于exp_names进行CCA整合
# 正确提取 @meta.data 中 exp_names 的唯一值
exp_groups <- unique(sapply(scRNAlist_filtered, function(x) unique(x@meta.data$exp_names)))


# 按实验组将数据分组到新的列表中——列表中每个对象包括了实验名相同的数据
# grouped_list 中的每个元素是一个子列表
grouped_list <- lapply(exp_groups, function(group) {
  # 筛选属于当前实验组的 Seurat 对象
  Filter(function(x) {
    unique_group <- unique(x@meta.data$exp_names)  # 获取当前对象的 exp_names 唯一值
    group %in% unique_group  # 判断当前实验组是否在对象的 exp_names 中
  }, scRNAlist_filtered)
})

# 初始化结果列表
cca_integrated_list <- list()
cca_integrated_list <- setNames(vector("list", length(exp_groups)), exp_groups)



# 对每一个相同实验名的数据
for (i in seq_along(grouped_list)) {
  
  cat(sprintf("正在处理分组 %s，包含 %d 个对象\n", exp_groups[i], length(grouped_list[[i]])))
  
  tryCatch({
    
    # 提取该分组中所有对象的基因名交集
    shared_genes <- Reduce(intersect, lapply(grouped_list[[i]], rownames))
    cat(sprintf("分组 %s 的共有基因数量: %d\n", exp_groups[i], length(shared_genes)))    
    
    # 步骤 1: 归一化和寻找高变基因  lapply是一个循环，对每个对象进行标准化和寻找高边基因操作
    grouped_list[[i]] <- lapply(grouped_list[[i]], function(obj) {
      obj <- obj[shared_genes, ]  # 保留交集基因
      obj <- NormalizeData(obj, normalization.method = "LogNormalize", scale.factor = 10000)
      obj <- FindVariableFeatures(obj, selection.method = "vst", nfeatures = 2000)
      return(obj)
    })
    cat(sprintf("分组 %s 已完成归一化和高变基因选择\n", exp_groups[i]))
    
    # 步骤 2: 选择整合特征
    #features <- SelectIntegrationFeatures(object.list = grouped_list[[i]], nfeatures = 2000)
    features <- rownames(grouped_list[[i]][[1]])  # 尝试使用全部基因整合，避免之后出现问题
    
    # 步骤 3: 找到锚点                                                                               # k.anchor = 30  是否有必要设置参数？
    anchors <- FindIntegrationAnchors(object.list = grouped_list[[i]], anchor.features = features, reduction = "cca")
    
    # 步骤 4: 整合数据
    cca_integrated <- IntegrateData(anchorset = anchors)  # k.weight = 200  是否有必要设置参数？
    
    # 保存整合结果——————这整合成了一个对象
    cca_integrated_list[[exp_groups[i]]] <- cca_integrated
    cat(sprintf("分组 %s 已完成整合\n", exp_groups[i]))
    
  }, error = function(e) {
    warning(sprintf("分组 %s 处理失败，错误信息：%s", exp_groups[i], e$message))
  })
}
# 打印整合完成信息
cat("所有分组的CCA整合已完成！\n")

Layers(cca_integrated_list[["2"]])

str(cca_integrated_list[["2"]])


# 记得换个对象名，或者备份一下
cca_integrated_list_copy <- cca_integrated_list

####################################################################################################################################################

# 找到所有整合对象的共有基因
shared_genes <- Reduce(intersect, lapply(cca_integrated_list, rownames))

# 筛选基因名一致的基因
cca_integrated_list <- lapply(cca_integrated_list, function(obj) {
  obj <- obj[shared_genes, ]  # 仅保留共有基因
  return(obj)
})



#######################################################################################################################################################
# 6. 基于CCA整合结果进行RPCA整合
# 对CCA整合的结果进行标准化和寻找高变基因————前面已经完成了标准化和高变基因
#cca_integrated_list <- lapply(cca_integrated_list, function(obj) {
#  obj <- NormalizeData(obj, normalization.method = "LogNormalize", scale.factor = 10000) # 归一化
#  obj <- FindVariableFeatures(obj, selection.method = "vst", nfeatures = 2000) # 寻找高变基因
#  return(obj)
#})

# 选择整合特征
features_rpca <- SelectIntegrationFeatures(object.list = cca_integrated_list, nfeatures = 2000)

# 对所有对象进行缩放和PCA降维
cca_integrated_list <- lapply(cca_integrated_list, function(obj) {
  obj <- ScaleData(obj) # 缩放数据
  obj <- RunPCA(obj, npcs = 50) # PCA降维，默认50个主成分
  return(obj)
})

# 后面可能需要调整参数，
# 找到RPCA的锚点
rpca_anchors <- FindIntegrationAnchors(
  object.list = cca_integrated_list,
  anchor.features = features_rpca,
  reduction = "rpca",
  k.anchor = 100,  # 较高的 k.anchor
  k.filter = 100,  # 适当增加 k.filter
  k.score = 30     # 保持默认
)

# 进行最终的RPCA整合
rpca_integrated <- IntegrateData(anchorset = rpca_anchors,k.weight = 60)

# 对整合后的数据进行标准化、PCA和UMAP降维
rpca_integrated <- ScaleData(rpca_integrated) %>%
  RunPCA(npcs = 50) %>% # 重新进行PCA分析，确保一致性
  RunUMAP(dims = 1:30)  # 使用主成分1到30进行UMAP降维




names(cca_integrated_list) # 查看整合后的分组名称
cca_integrated_list[[1]] # 查看某一分组的整合结果

rpca_integrated

DimPlot(rpca_integrated, reduction = "umap", group.by = "exp_names")








# 移除 NULL 值
# cca_integrated_list <- Filter(Negate(is.null), cca_integrated_list)
if (length(cca_integrated_list) < 2) {
  stop("有效的CCA整合结果不足，无法继续RPCA整合！")
}

# 对CCA整合结果进行归一化和高变基因选择
cca_integrated_list <- lapply(cca_integrated_list, function(obj) {
  tryCatch({
    obj <- NormalizeData(obj, normalization.method = "LogNormalize", scale.factor = 10000)
    obj <- FindVariableFeatures(obj, selection.method = "vst", nfeatures = 2000)
    return(obj)
  }, error = function(e) {
    warning(sprintf("对象处理失败，错误信息：%s", e$message))
    return(NULL)
  })
})

# 移除处理失败的对象
# cca_integrated_list <- Filter(Negate(is.null), cca_integrated_list)

# 检查对象数量
if (length(cca_integrated_list) < 2) {
  stop("有效对象不足以选择整合特征或执行RPCA整合！")
}

# 选择整合特征
features_rpca <- SelectIntegrationFeatures(object.list = cca_integrated_list, nfeatures = 2000)

# 对所有对象进行缩放和PCA降维
cca_integrated_list <- lapply(cca_integrated_list, function(obj) {
  obj <- ScaleData(obj)
  obj <- RunPCA(obj, npcs = 50)
  return(obj)
})

# 找到RPCA的锚点
rpca_anchors <- tryCatch({
  FindIntegrationAnchors(object.list = cca_integrated_list, anchor.features = features_rpca, reduction = "rpca")
}, error = function(e) {
  stop(sprintf("RPCA锚点查找失败，错误信息：%s", e$message))
})

# 进行最终的RPCA整合
rpca_integrated <- tryCatch({
  IntegrateData(anchorset = rpca_anchors)
}, error = function(e) {
  stop(sprintf("RPCA整合失败，错误信息：%s", e$message))
})

# 对整合后的数据进行标准化、PCA和UMAP降维
rpca_integrated <- ScaleData(rpca_integrated) %>%
  RunPCA(npcs = 50) %>%
  RunUMAP(dims = 1:30)

# 打印整合完成信息
cat(sprintf("RPCA整合完成：包含 %d 个细胞和 %d 个基因\n", ncol(rpca_integrated), nrow(rpca_integrated)))

# 可视化
DimPlot(rpca_integrated, reduction = "umap", group.by = "exp_names")













