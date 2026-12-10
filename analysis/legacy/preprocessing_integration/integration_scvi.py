import os
import scanpy as sc
import anndata as ad
import pandas as pd
import scrublet as scr  # Import scrublet for doublet detection
import scvi
import torch
# conda install -c conda-forge python-igraph
import igraph
import leidenalg

# Create a function to load a single data folder
# Purpose: read a 10x Genomics single-cell data folder, load it as an AnnData object, and add auxiliary information
def load_data(data_dir, sample_name, person_id, exp_name, age, gender, agegroup):
    # Read 10x-format data with scanpy, using 'gene_symbols' as the gene names
    adata = sc.read_10x_mtx(data_dir, var_names='gene_symbols', cache=True)
    
    # Add sample information to the AnnData object
    adata.obs["sample"] = sample_name  # Sample name
    adata.obs["person_id"] = person_id  # Individual ID
    adata.obs["exp_name"] = exp_name  # Experiment name
    adata.obs["age"] = age  # Age
    adata.obs["gender"] = gender  # Sex
    adata.obs["agegroup"] = agegroup  # Age group
    
    # Return the AnnData object with auxiliary information
    return adata

# Define the function that processes a single sample
def process_sample(data_dir, sample_name, person_id, exp_name, age, gender, agegroup):
    print(f"Processing sample: {sample_name}")
    adata = load_data(data_dir, sample_name, person_id, exp_name, age, gender, agegroup)
    sc.pp.filter_cells(adata, min_genes=200)  # Cells with at least 200 detected genes
    sc.pp.filter_genes(adata, min_cells=3)   # Genes detected in at least 3 cells
    adata.var['mt'] = adata.var_names.str.startswith('MT-')  # Flag which genes are mitochondrial
    sc.pp.calculate_qc_metrics(adata, qc_vars=['mt'], percent_top=None, log1p=False, inplace=True)  # Compute QC metrics
    adata = adata[adata.obs.pct_counts_mt < 20, :]  # Keep cells with mitochondrial percentage < 20%
    counts_matrix = adata.X
    scrub = scr.Scrublet(counts_matrix, expected_doublet_rate=0.06)  # Set the doublet rate to 6%
    doublet_scores, predicted_doublets = scrub.scrub_doublets()
    adata.obs['doublet_scores'] = doublet_scores  # Doublet score of each cell
    adata.obs['predicted_doublets'] = predicted_doublets  # Doublet prediction (True/False)
    adata = adata[~adata.obs['predicted_doublets'], :]  # Keep only non-doublets
    return adata


# Define dataset paths, sample names and the corresponding auxiliary information
# Define the path list of each group of samples
# 21 samples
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

# 20 samples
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

# 19 samples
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

# 9 samples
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

# 13 samples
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

# 22 samples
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

# 17 samples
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

# Merge the paths of all samples into one master list
data_dirs = data_dir1 + data_dir2 + data_dir3 + data_dir4 + data_dir5 + data_dir6 + data_dir7

# List of sample names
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

# Individual ID of each sample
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

# Experiment name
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

# Age of each sample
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

# Sex of each sample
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

# Age group of each sample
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


# Main program: process all samples
filtered_adata_list = []

for i in range(len(data_dirs)):
    # Call the function to process each sample
    adata = process_sample(
        data_dirs[i], sample_names[i], person_ids[i], exp_names[i], ages[i], genders[i], agegroups[i]
    )
    # Add the processed sample to the list
    filtered_adata_list.append(adata)

combined_adata = sc.concat(filtered_adata_list, axis=0, join="outer", label="batch", keys=sample_names)

# Make the names unique
combined_adata.obs_names_make_unique()

########################################################################################################
########################################################################################################################
# Remove batch effects with scVI
# Configure the scVI model
# Set up the AnnData object, specifying batch information and auxiliary covariates -- it is best to use raw data rather than normalized data for batch removal


# Train the model with parameters, which makes later adjustment easier
########################################################################################################################
# Set up the AnnData object and parameters required by scVI
scvi.model.SCVI.setup_anndata(
    combined_adata,  # Input object; make sure it is preprocessed (e.g. highly variable gene selection, normalization)
    batch_key="batch",  # Target batch to remove, used to handle batch effects
    categorical_covariate_keys=["gender", "agegroup"],  # Specify categorical covariates, which help explain data heterogeneity
    continuous_covariate_keys=["age"]  # Specify continuous covariates, used for covariate adjustment in the model
)





# Instantiate the scVI model with tuned initialization parameters
model = scvi.model.SCVI(
    combined_adata,  # Input data
    n_latent=20,  # Set the latent space dimension; a larger value (e.g. 20) can better capture complex biological features
    n_hidden=256,  # Number of hidden-layer neurons; default is 128, increased to 256 to improve model expressiveness
    n_layers=2,  # Number of neural network layers; default is 1, increased to 2 to improve fitting capacity
    dropout_rate=0.2  # Dropout rate, used to prevent overfitting; default is 0.1, can be increased appropriately
)

# Set the number of threads PyTorch uses, adjusted to the number of CPU cores
torch.set_num_threads(36)  # Set to 28 threads to optimize CPU parallel performance

# combined_adata1.h5ad
# Train the model with tuned training parameters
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
            "mode": "min",  # Default is 'min', meaning monitor the validation loss
            "min_lr": 1e-6  # Set the minimum learning rate
        }
    },
    gradient_clip_val=5.0,
    check_val_every_n_epoch=5,
)


combined_adata.write("/root/union2/scVI/combined_adata1.h5ad")




# Instantiate the scVI model with tuned initialization parameters
model = scvi.model.SCVI(
    combined_adata,  # Input data
    n_latent=40,  # Set the latent space dimension; a larger value (e.g. 20) can better capture complex biological features
    n_hidden=512,  # Number of hidden-layer neurons; default is 128, increased to 256 to improve model expressiveness
    n_layers=3,  # Number of neural network layers; default is 1, increased to 2 to improve fitting capacity
    dropout_rate=0.2  # Dropout rate, used to prevent overfitting; default is 0.1, can be increased appropriately
)

# Set the number of threads PyTorch uses, adjusted to the number of CPU cores
torch.set_num_threads(28)  # Set to 28 threads to optimize CPU parallel performance


# Train the model with tuned training parameters
model.train(
    max_epochs=1200,
    early_stopping=True,
    early_stopping_patience=20,
    gradient_clip_val=5.0,
    check_val_every_n_epoch=5,
    plan_kwargs={
        "lr": 5e-2,  # Learning rate
        "weight_decay": 1e-6,  # Weight decay
        "reduce_lr_on_plateau": True,  # Enable the learning rate scheduler
        "lr_factor": 0.5,  # Learning rate decay factor
        "lr_patience": 20,  # Patience of the learning rate scheduler
        "lr_threshold": 0.0,  # Threshold of the learning rate scheduler
        "lr_scheduler_metric": "elbo_validation",  # Metric monitored by the scheduler
        "lr_min": 1e-6  # Minimum learning rate
    }
)






# Extract the latent space for downstream analysis
latent_representation = model.get_latent_representation()



# Extract the latent representation after batch-effect removal
# The result is stored in the obsm attribute of the AnnData object, with key "X_scVI"
combined_adata.obsm["X_scVI"] = model.get_latent_representation()

# Deep copy to ensure memory is not shared
combined_adata2 = combined_adata.copy()

# Make the names unique
combined_adata2.obs_names_make_unique()

# Normalize and log-transform uniformly after merging
sc.pp.normalize_total(combined_adata, target_sum=1e4)  # Normalize so each cell has a total count of 1e4
sc.pp.log1p(combined_adata)  # Log transformation

# Select highly variable genes
sc.pp.highly_variable_genes(combined_adata, n_top_genes=2000)
combined_adata = combined_adata[:, combined_adata.var.highly_variable]

# Before clustering or highly variable gene selection, it is recommended to check the effect of batch-effect removal
sc.pp.neighbors(combined_adata, use_rep="X_scVI")
sc.tl.umap(combined_adata)

import matplotlib.pyplot as plt
from matplotlib import colormaps


sc.pl.umap(combined_adata, color=["batch"])
sc.pl.umap(combined_adata, color=["batch", "gender", "agegroup"])


import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
from matplotlib import colormaps


# Convert the batch column to category type
combined_adata.obs["batch"] = combined_adata.obs["batch"].astype("category")

# Get the unique batches
unique_batches = combined_adata.obs["batch"].cat.categories

# Use the new colormap interface to generate colors suitable for 109 batches
colors = colormaps["hsv"](range(len(unique_batches)))

# Assign colors to batches
combined_adata.uns["batch_colors"] = ListedColormap(colors).colors

# Create a custom figure and axes objects
fig, ax = plt.subplots(figsize=(20, 15))  # Set the figure size to 20x15 inches

# Draw the UMAP using ax
sc.pl.umap(
    combined_adata,
    color=["batch"],
    size=30,
    legend_loc="right margin",
    legend_fontsize=10,
    frameon=False,
    show=False,
    ax=ax  # Pass in the ax object
)

# Save the figure using the fig object
fig.savefig("/root/union2/photo/umap_batch_effect_custom_fig.png", dpi=300)  # Set the resolution to 300 dpi


# Last saved here
combined_adata.write("/root/union2/scVI/combined_adata1.h5ad")


################################################################################################################################
# Visualization and clustering analysis
print(combined_adata.obsm["X_scVI"].shape)

# Build the neighbor graph
# Compute the neighbor graph using the scVI latent representation
sc.pp.neighbors(combined_adata, use_rep="X_scVI", n_neighbors=50, n_pcs=20)

# Last saved here
combined_adata.write("/root/union2/scVI/combined_adata1new.h5ad")
# Read the saved .h5ad file
file_path = "/root/union2/scVI/combined_adata1new.h5ad"
combined_adata = ad.read_h5ad(file_path)
combined_adata.obs_names_make_unique()

# Use Leiden clustering
sc.tl.leiden(combined_adata, resolution=1.0)

# Change to this in the new version
sc.tl.leiden(combined_adata, resolution=1.0, flavor="igraph", directed=False, n_iterations=2)














##################################################################################################################################
# Differential gene analysis and cell type annotation

# Differential gene analysis
# Compute differentially expressed genes for each cluster
sc.tl.rank_genes_groups(adata, 'leiden', method='t-test')
sc.pl.rank_genes_groups(adata, save="marker_genes.png")

# Add cell type annotations
# Annotate the cell type of each cluster based on the differential gene analysis results
adata.obs['cell_type'] = adata.obs['leiden'].map({
    '0': 'T cells',  # Cluster 0 annotated as T cells
    '1': 'B cells',  # Cluster 1 annotated as B cells
    # Annotate other cell types based on marker gene results
})
# Plot the UMAP of cell types
sc.pl.umap(adata, color=["cell_type"], save="umap_cell_types.png")




























