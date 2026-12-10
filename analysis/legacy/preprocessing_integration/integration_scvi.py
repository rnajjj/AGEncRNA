import os
import scanpy as sc
import anndata as ad
import pandas as pd
import scrublet as scr  # 导入 scrublet 用于检测双细胞
import scvi
import torch
# conda install -c conda-forge python-igraph
import igraph
import leidenalg

# 创建一个函数来加载单个数据文件夹
# 函数作用：读取 10x Genomics 的单细胞数据文件夹，加载为 AnnData 对象，并添加附属信息
def load_data(data_dir, sample_name, person_id, exp_name, age, gender, agegroup):
    # 使用 scanpy 读取 10x 格式的数据，指定基因名称使用 'gene_symbols'
    adata = sc.read_10x_mtx(data_dir, var_names='gene_symbols', cache=True)
    
    # 给 AnnData 对象添加样本信息
    adata.obs["sample"] = sample_name  # 样本名称
    adata.obs["person_id"] = person_id  # 个体 ID
    adata.obs["exp_name"] = exp_name  # 实验名称
    adata.obs["age"] = age  # 年龄
    adata.obs["gender"] = gender  # 性别
    adata.obs["agegroup"] = agegroup  # 年龄组
    
    # 返回包含附属信息的 AnnData 对象
    return adata

# 定义处理单个样本的函数
def process_sample(data_dir, sample_name, person_id, exp_name, age, gender, agegroup):
    print(f"Processing sample: {sample_name}")
    adata = load_data(data_dir, sample_name, person_id, exp_name, age, gender, agegroup)
    sc.pp.filter_cells(adata, min_genes=200)  # 至少检测到 200 个基因的细胞
    sc.pp.filter_genes(adata, min_cells=3)   # 至少在 3 个细胞中检测到的基因
    adata.var['mt'] = adata.var_names.str.startswith('MT-')  # 判断哪些基因是线粒体基因
    sc.pp.calculate_qc_metrics(adata, qc_vars=['mt'], percent_top=None, log1p=False, inplace=True)  # 计算 QC 指标
    adata = adata[adata.obs.pct_counts_mt < 20, :]  # 筛选线粒体比例 < 20% 的细胞
    counts_matrix = adata.X
    scrub = scr.Scrublet(counts_matrix, expected_doublet_rate=0.06)  # 设置双细胞率为 6%
    doublet_scores, predicted_doublets = scrub.scrub_doublets()
    adata.obs['doublet_scores'] = doublet_scores  # 每个细胞的双细胞评分
    adata.obs['predicted_doublets'] = predicted_doublets  # 双细胞预测结果（True/False）
    adata = adata[~adata.obs['predicted_doublets'], :]  # 仅保留非双细胞
    return adata


# 定义数据集路径、样本名称以及对应的附属信息
# 定义各组样本的路径列表
# 21样本
data_dir1 = [
    "/root/database2/result1/2/09/SRR13911909/outs/filtered_feature_bc_matrix",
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
    "/root/database2/result1/26/17/SRR24783217/outs/filtered_feature_bc_matrix",
]

# 20样本
data_dir2 = [
    "/root/database2/result1/27/08/SRR27227508/outs/filtered_feature_bc_matrix",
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
    "/root/database2/result1/53/31/SRR21935031/outs/filtered_feature_bc_matrix",
]

# 19样本
data_dir3 = [
    "/root/database2/result1/60/L001/sc5p_v2_hs_PBMC_10k_5gex_S1_L001/outs/filtered_feature_bc_matrix",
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
    "/root/database2/result1/78/26new/SRR30150126/outs/filtered_feature_bc_matrix",
]

# 9样本
data_dir4 = [
    "/root/database2/result1/85/22new/ERR8978422/outs/filtered_feature_bc_matrix",
    "/root/database2/result1/99/16/SRR15319916/outs/filtered_feature_bc_matrix",
    "/root/database2/result1/99/15/SRR15319915/outs/filtered_feature_bc_matrix",
    "/root/database2/result1/99/14/SRR15319914/outs/filtered_feature_bc_matrix",
    "/root/database2/result1/99/13/SRR15319913/outs/filtered_feature_bc_matrix",
    "/root/database2/result1/99/36/SRR15319936/outs/filtered_feature_bc_matrix",
    "/root/database2/result1/99/35/SRR15319935/outs/filtered_feature_bc_matrix",
    "/root/database2/result1/99/34/SRR15319934/outs/filtered_feature_bc_matrix",
    "/root/database2/result1/99/33/SRR15319933/outs/filtered_feature_bc_matrix",
]

# 13样本
data_dir5 = [
    "/root/database2/result1/105/934/SRR29319934/outs/filtered_feature_bc_matrix",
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
    "/root/database2/result1/109/92/SRR21728292/outs/filtered_feature_bc_matrix",
]

# 22样本
data_dir6 = [
    "/root/database2/result1/110/53/SRR23698453/outs/filtered_feature_bc_matrix",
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
                    "/root/database2/result1/110/267/SRR23698267/outs/filtered_feature_bc_matrix",
]

# 17样本
data_dir7 = [
  "/root/database2/result1/110/263/SRR23698263/outs/filtered_feature_bc_matrix",
  "/root/database2/result1/110/262/SRR23698262/outs/filtered_feature_bc_matrix",
  
  "/root/database2/result1/110/260/SRR23698260/outs/filtered_feature_bc_matrix",
  "/root/database2/result1/110/5802/SRR23698258/outs/filtered_feature_bc_matrix",
  "/root/database2/result1/110/212/SRR23698212/outs/filtered_feature_bc_matrix",
  
  "/root/database2/result1/110/325/SRR23698325/outs/filtered_feature_bc_matrix",
  "/root/database2/result1/110/319/SRR23698319/outs/filtered_feature_bc_matrix",
  "/root/database2/result1/110/318/SRR23698318/outs/filtered_feature_bc_matrix"
]

# 合并所有样本的路径为一个总列表
data_dirs = data_dir1 + data_dir2 + data_dir3 + data_dir4 + data_dir5 + data_dir6 + data_dir7

# 样本名称列表
sample_names = [
"SRR13911909","SRR13911910","SRR28637332","SRR28637338","SRR29761105","SRR29761104","SRR29761103","SRR29761102","SRR29761101","SRR29761100",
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
                  
                  "SRR23698453","SRR23698452","SRR23698369","SRR23698368","SRR23698367","SRR23698363","SRR23698362","SRR23698361","SRR23698360","SRR23698359",
                  "SRR23698358","SRR23698351","SRR23698350","SRR23698349","SRR23698348","SRR23698347","SRR23698346","SRR23698281","SRR23698280","SRR23698279",
                  "SRR23698269","SRR23698267","SRR23698263","SRR23698262","SRR23698260","SRR23698258","SRR23698427","SRR23698426","SRR23698212",
                                                                                        "SRR23698325","SRR23698319","SRR23698318"
]

# 每个样本对应的个体 ID
person_ids = [
              "2_09","2_10","21_32","21_38","23_05","23_04","23_03","23_02","23_01","23_00",
              "23_99","23_82","23_81","24_35","24_39","26_34","26_33","26_32","26_31","26_28",
              "26_17",
              
              "27_08","27_06","27_04","28_94","28_72","28_58","34_29","34_28","35_29","35_30",
              "36_75","42_71","42_70","42_67","42_66","48_59","48_63","53_28","53_29","53_31",
              
              "60","60","62_71","62_71","62_71","62_71","62_67","62_67","62_67","62_67",
              "62_63","62_63","62_63","62_63","62_59","62_59","62_59","62_59","78_26",
              
              "85","99_16","99_15","99_14","99_13","99_36","99_35","99_34","99_33",
              
              "105_934","105_934","105_851","105_851","105_770","105_770","105_843","105_843","105_831","105_831",
              "109_14", "109_94", "109_92",
              
              "110_454","110_454","110_369","110_369","110_369","110_363","110_363","110_363","110_360","110_360",
              "110_360","110_351","110_351","110_351","110_348","110_348","110_348","110_281","110_281","110_281",
              "110_269","110_269","110_263","110_263","110_260","110_260","110_427","110_427","110_212",
                                                                "110_325","110_319","110_318"
]

# 实验名称
exp_names = [
               "2", "2", "21","21","23","23","23","23","23","23",
               "23","23","23","24","24","26","26","26","26","26",
               "26",                                                 
               
               "27","27","27","28","28","28","34","34","35","35",
               "36","42","42","42","42","48","48","53","53","53",
               
               "60","60","62","62","62","62","62","62","62","62",
               "62","62","62","62","62","62","62","62","78",
               
               "85","99","99","99","99","99","99","99","99",
               
               "105","105","105","105","105","105","105","105","105","105",
               "109","109","109",
               
               "110","110","110","110","110","110","110","110","110","110",
               "110","110","110","110","110","110","110","110","110","110",
               "110","110","110","110","110","110","110","110","110",
                                             "110","110","110"
]

# 每个样本对应的年龄
ages = [
         "67","73","73","77","67","67","60","66","60","60",
         "74","62","76","17","12","69","72","70","65","80",
         "71",
         
         "24","26","24","53","46","50","55","48","15","15",
         "5","11","11","11","11","36","25","9","9","9",
         
         "27","27","27","27","27","27","39","39","39","39",
         "44","44","44","44","51","51","51","51","8",                               
         
         "43","77","77","77","77","65","65","65","65",
         
         "40","40","42","42","39","39","37","37","40","40",
         "50","50","50",
         
         "66","66","79","79","79","82","82","82","63","63",
         "63","68","68","68","83","83","83","57","57","57",
         "69","69","87","87","83","83","87","87","82",
                                  "57","87","83"
]

# 每个样本对应的性别
genders = [
            "F","F","M","F","M","M","F","F","M","F",
            "M","F","F","F","M","M","M","M","F","F",
            "F",
            
            "M","M","M","F","M","M","F","M","None","None",
            "F","F","M","F","F","None","None","None","None","None",
            
            "M","M","F","F","F","F","F","F","F","F",
            "F","F","F","F","M","M","M","M","None",
            
            "F","F","F","F","F","M","M","M","M",

            "M","M","M","M","F","F","M","M","M","M",
            "M","M","F",
            
            "M","M","M","M","M","M","M","M","F","F",
            "F","F","F","F","F","F","F","F","F","F",
            "M","M","M","M","F","F","M","M","M",
                                "F","M","F"
]

# 每个样本对应的年龄组
agegroups = [
              "4","4","4","5","4","4","3","4","3","3",
              "4","4","5","1","1","4","4","4","4","5",
              "4",
              
              "1","2","1","3","3","3","3","3","1","1",
              "1","1","1","1","1","2","1","1","1","1",
              
              "2","2","2","2","2","2","2","2","2","2",
              "2","2","2","2","3","3","3","3","1",
              
              "2","5","5","5","5","4","4","4","4",
              
              "2","2","2","2","2","2","2","2","2","2",
              "3","3","3",
              
              "4","4","5","5","5","5","5","5","4","4",
              "4","4","4","4","4","4","4","3","3","3",
              "4","4","5","5","5","5","5","5","5",
                                  "3","5","5"
]


# 主程序：处理所有样本
filtered_adata_list = []

for i in range(len(data_dirs)):
    # 调用函数处理每个样本
    adata = process_sample(
        data_dirs[i], sample_names[i], person_ids[i], exp_names[i], ages[i], genders[i], agegroups[i]
    )
    # 将处理后的样本添加到列表中
    filtered_adata_list.append(adata)

combined_adata = sc.concat(filtered_adata_list, axis=0, join="outer", label="batch", keys=sample_names)

# 让名字唯一
combined_adata.obs_names_make_unique()

########################################################################################################
########################################################################################################################
# 使用 scVI 去除批次效应
# 配置 scVI 模型
# 设置 AnnData 对象，指定批次信息和附属协变量————————最好使用原始数据，而不是归一化的数据进行去除批次效应


# 使用参数的模型训练，有了参数后续更方便调整
########################################################################################################################
# 设置 scVI 所需的 AnnData 对象和参数
scvi.model.SCVI.setup_anndata(
    combined_adata,  # 输入对象，确保已经预处理（如选择高变基因、归一化等）
    batch_key="batch",  # 消除的目标批次，用于处理批次效应
    categorical_covariate_keys=["gender", "agegroup"],  # 指定分类协变量，有助于解释数据的异质性
    continuous_covariate_keys=["age"]  # 指定连续协变量，用于模型的协变量调整
)





# 实例化 scVI 模型，优化初始化参数
model = scvi.model.SCVI(
    combined_adata,  # 输入数据
    n_latent=20,  # 设置潜在空间的维度，适当增大（如 20）可以更好捕捉复杂的生物学特性
    n_hidden=256,  # 隐藏层神经元数量，默认值为 128，增大到 256 提升模型表达能力
    n_layers=2,  # 神经网络的层数，默认为 1，增加到 2 提升拟合能力
    dropout_rate=0.2  # Dropout 比例，用于防止过拟合，默认值为 0.1，可适当增加
)

# 设置 PyTorch 使用的线程数，根据 CPU 核心数调整
torch.set_num_threads(36)  # 设置为 28 个线程，优化 CPU 并行性能

# combined_adata1.h5ad
# 训练模型，优化训练参数
model.train(
    max_epochs=1200,
    early_stopping=True,
    early_stopping_patience=20,
    plan_kwargs={
        "lr": 5e-3,
        "weight_decay": 1e-6,
        "lr_scheduler": "ReduceLROnPlateau",
        "lr_scheduler_kwargs": {
            "patience": 20,
            "factor": 0.5,
            "mode": "min",  # 默认是 'min'，表示监测验证集损失
            "min_lr": 1e-6  # 设置最小学习率
        }
    },
    gradient_clip_val=5.0,
    check_val_every_n_epoch=5,
)


combined_adata.write("/root/union2/scVI/combined_adata1.h5ad")




# 实例化 scVI 模型，优化初始化参数
model = scvi.model.SCVI(
    combined_adata,  # 输入数据
    n_latent=40,  # 设置潜在空间的维度，适当增大（如 20）可以更好捕捉复杂的生物学特性
    n_hidden=512,  # 隐藏层神经元数量，默认值为 128，增大到 256 提升模型表达能力
    n_layers=3,  # 神经网络的层数，默认为 1，增加到 2 提升拟合能力
    dropout_rate=0.2  # Dropout 比例，用于防止过拟合，默认值为 0.1，可适当增加
)

# 设置 PyTorch 使用的线程数，根据 CPU 核心数调整
torch.set_num_threads(28)  # 设置为 28 个线程，优化 CPU 并行性能


# 训练模型，优化训练参数
model.train(
    max_epochs=1200,
    early_stopping=True,
    early_stopping_patience=20,
    gradient_clip_val=5.0,
    check_val_every_n_epoch=5,
    plan_kwargs={
        "lr": 5e-2,  # 学习率
        "weight_decay": 1e-6,  # 权重衰减
        "reduce_lr_on_plateau": True,  # 启用学习率调度器
        "lr_factor": 0.5,  # 学习率衰减因子
        "lr_patience": 20,  # 学习率调度的耐心值
        "lr_threshold": 0.0,  # 学习率调度的阈值
        "lr_scheduler_metric": "elbo_validation",  # 调度的监控指标
        "lr_min": 1e-6  # 最小学习率
    }
)






# 提取潜在空间（latent space）供后续分析
latent_representation = model.get_latent_representation()



# 提取去除批次效应后的潜在空间表示
# 结果保存在 AnnData 对象的 obsm 属性中，键为 "X_scVI"
combined_adata.obsm["X_scVI"] = model.get_latent_representation()

# 深复制以确保不会共享内存
combined_adata2 = combined_adata.copy()

# 让名字唯一
combined_adata2.obs_names_make_unique()

# 合并后统一归一化和对数变换
sc.pp.normalize_total(combined_adata, target_sum=1e4)  # 归一化到每个细胞的总计数为 1e4
sc.pp.log1p(combined_adata)  # 对数变换

# 选择高变异基因
sc.pp.highly_variable_genes(combined_adata, n_top_genes=2000)
combined_adata = combined_adata[:, combined_adata.var.highly_variable]

# 在进行聚类或高变基因选择之前，建议检查去除批次效应的效果
sc.pp.neighbors(combined_adata, use_rep="X_scVI")
sc.tl.umap(combined_adata)

import matplotlib.pyplot as plt
from matplotlib import colormaps


sc.pl.umap(combined_adata, color=["batch"])
sc.pl.umap(combined_adata, color=["batch", "gender", "agegroup"])


import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
from matplotlib import colormaps


# 转换 batch 列为 category 类型
combined_adata.obs["batch"] = combined_adata.obs["batch"].astype("category")

# 获取唯一批次
unique_batches = combined_adata.obs["batch"].cat.categories

# 使用新的 colormap 接口，生成适合 109 个批次的颜色
colors = colormaps["hsv"](range(len(unique_batches)))

# 将颜色分配给批次
combined_adata.uns["batch_colors"] = ListedColormap(colors).colors

# 创建自定义图形和轴对象
fig, ax = plt.subplots(figsize=(20, 15))  # 设置图像大小为 20x15 英寸

# 使用 ax 绘制 UMAP
sc.pl.umap(
    combined_adata,
    color=["batch"],
    size=30,
    legend_loc="right margin",
    legend_fontsize=10,
    frameon=False,
    show=False,
    ax=ax  # 将 ax 对象传入
)

# 使用 fig 对象保存图像
fig.savefig("/root/union2/photo/umap_batch_effect_custom_fig.png", dpi=300)  # 设置分辨率为 300 dpi


# 上次保存在这里
combined_adata.write("/root/union2/scVI/combined_adata1.h5ad")


################################################################################################################################
# 可视化和聚类分析
print(combined_adata.obsm["X_scVI"].shape)

# 构建邻近图
# 使用 scVI 的潜在空间表示计算邻近图
sc.pp.neighbors(combined_adata, use_rep="X_scVI", n_neighbors=50, n_pcs=20)

# 上次保存在这里
combined_adata.write("/root/union2/scVI/combined_adata1new.h5ad")
# 读取保存的 .h5ad 文件
file_path = "/root/union2/scVI/combined_adata1new.h5ad"
combined_adata = ad.read_h5ad(file_path)
combined_adata.obs_names_make_unique()

# 使用 Leiden 聚类
sc.tl.leiden(combined_adata, resolution=1.0)

# 新版本要改成这个
sc.tl.leiden(combined_adata, resolution=1.0, flavor="igraph", directed=False, n_iterations=2)














##################################################################################################################################
# 差异基因分析和细胞类型注释

# 差异基因分析
# 对每个聚类计算差异表达基因
sc.tl.rank_genes_groups(adata, 'leiden', method='t-test')
sc.pl.rank_genes_groups(adata, save="marker_genes.png")

# 添加细胞类型注释
# 根据差异基因分析的结果，对每个聚类进行细胞类型注释
adata.obs['cell_type'] = adata.obs['leiden'].map({
    '0': 'T cells',  # 聚类 0 注释为 T 细胞
    '1': 'B cells',  # 聚类 1 注释为 B 细胞
    # 根据 marker genes 结果注释其他细胞类型
})
# 绘制细胞类型的 UMAP 可视化
sc.pl.umap(adata, color=["cell_type"], save="umap_cell_types.png")




























