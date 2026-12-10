

# Load required packages
library(Seurat)
library(ggplot2)
library(Matrix)
library(dplyr)
library(ggplot2)

#Automatic cell type annotation tool
library(SingleR)
library(celldex)

#Annotate gene types, labeling non-coding RNAs
library(biomaRt)
#Remove doublets
library(DoubletFinder)

# Progress bar
library(progressr)
# Data integration
library(harmony)

library(svglite)



####################################################################################################################################################
# 1 Remove raw samples with too few cells
# Used to store paths of samples with fewer than 1500 cells; raw samples with fewer than 1500 cells are to be deleted
low_cell_samples <- c()

# Loop over each data directory
for (dir in data_dir) {
  # Load data
  data <- Read10X(data.dir = dir)
  
  # Count cells
  n_cells <- ncol(data)
  
  # If the cell count is below 1500, record the sample path
  if (n_cells < 1500) {
    low_cell_samples <- c(low_cell_samples, dir)
    cat("Sample path:", dir, "Cell count:", n_cells, "\n")
  }
}

# Output the paths of all samples with fewer than 2000 cells
if (length(low_cell_samples) > 0) {
  cat("\nThe following samples have fewer than 1500 cells:\n")
  print(low_cell_samples)
} else {
  cat("\nAll samples have 1500 or more cells.\n")
}


####################################################################################################################################################
# 2 Prepare to create objects and do preliminary filtering of the initial information of raw samples

# 21 samples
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
# 20 samples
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
# 19 samples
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
# 9 samples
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
# 13 samples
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
# 22 samples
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
# 17 samples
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
# 121 samples in total
data_dir <- c(data_dir1,data_dir2,data_dir3,data_dir4,data_dir5,data_dir6,data_dir7)


# Batch 1 integration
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
# 3. Import data and create Seurat objects while keeping sample identifiers
# Create an empty list to store the Seurat object of each sample
scRNAlist <- list()

# Create objects in a loop
for (i in 1:length(data_dir)) {
  message("\nProcessing: \n", data_dir[i])            # Continue removing unusable data
  
  # Flag variable controlling whether to skip the current sample
  skip_sample <- FALSE
  
  # Try to catch Read10X errors
  counts <- tryCatch(
    {
      Read10X(data.dir = data_dir[i])  # Read everything in 10X format
    },
    error = function(e) {
      message("\n!!!\nError in Read10X for sample: ", data_dir[i], "\nError message: ", e$message, "\nSkipping this sample.\n")
      skip_sample <<- TRUE  # Set the flag variable to TRUE
      return(NULL)
    }
  )
  
  # If skip_sample is TRUE, skip the current sample
  if (skip_sample) next
  
  # Check the integrity of the counts matrix
  if (is.null(rownames(counts)) || is.null(colnames(counts))) {
    message("\n!!!\nCounts matrix is missing rownames or colnames for sample: ", data_dir[i], "\nSkipping this sample.\n")
    next
  }
  
  message("Number of cells: ", ncol(counts), "\n")
  
  # Try to create the Seurat object
  scRNAlist[[i]] <- tryCatch(
    {
      CreateSeuratObject(counts = counts, min.cells = 3, min.features = 200)
    },
    error = function(e) {
      message("\n!!!\nError in CreateSeuratObject for sample: ", data_dir[i], "\nError message: ", e$message, "\nSkipping this sample.\n")
      skip_sample <<- TRUE  # Set the flag variable to TRUE
      return(NULL)
    }
  )
  
  # If skip_sample is TRUE, skip the current sample
  if (skip_sample) next
  
  message("Number of cells after filtering: ", ncol(scRNAlist[[i]]), "\n")
  
  # If the cell count is 0, skip the current sample
  if (ncol(scRNAlist[[i]]) == 0) {
    message("\n!!!\nError: Number of cells is 0. Skipping sample: ", data_dir[i], "\n")
    next
  }
  
  # If the cell count is below 500, print a warning
  if (ncol(scRNAlist[[i]]) < 500) {
    message("\n!!!\nNumber of cells is less than 500. The sample is ", data_dir[i], "\n")
  }
  
  # Add the sample identifier to metadata
  scRNAlist[[i]]$sample_names <- sample_names[i]
  scRNAlist[[i]]$exp_names <- exp_names[i]  # Add sample information for subsequent batch-effect correction
  scRNAlist[[i]]$age <- age[i]
  scRNAlist[[i]]$gender <- gender[i]
  scRNAlist[[i]]$personid <- personid[i]  # Batch 5 used this; I only remembered it then
  
  # Compute mitochondrial gene percentage
  scRNAlist[[i]][["percent.mt"]] <- PercentageFeatureSet(scRNAlist[[i]], pattern = "^MT-")
  
  # Filter by mitochondrial percentage
  scRNAlist[[i]] <- subset(scRNAlist[[i]], subset = percent.mt < 15)  # Filtered at 3 thresholds: 20, 15, 10
  
  message("Number of filtered (percent.mt) cells: ", ncol(scRNAlist[[i]]), "\n")
  
  # If the cell count is 0 after filtering, skip the current sample
  if (ncol(scRNAlist[[i]]) == 0) {
    message("\n!!!\nError: Number of filtered (percent.mt) cells is 0. Skipping sample: ", data_dir[i], "\n")
    next
  }
  
  # If the cell count is below 500 after filtering, print a warning
  if (ncol(scRNAlist[[i]]) < 500) {
    message("\n!!!\nNumber of filtered (percent.mt) cells is less than 500. The sample is ", data_dir[i], "\n")
  }
}


#####################################################################################################################################
# 4. Filter doublets using DoubletFinder -- this is the code that automatically relaxes requirements if there are not enough cells; the version below is a copy
# For merging batch 3, many datasets are small, so some computations fail; run them one by one in the list, and change the n_neighbors parameter if one fails
# Enable the progress bar
handlers(global = TRUE)
# Create a list to store the filtered data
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
    
    # Determine the number of effective PCs: compute the standard deviation of each PC and count those with standard deviation > 1
    pca_stdev <- scRNAlist[[i]]@reductions$pca@stdev
    num_effective_pcs <- sum(pca_stdev > 1)  # Number of PCs with standard deviation > 1
    
    # If fewer than 10 effective PCs, set the actual number of PCs accordingly
    num_pcs_to_use <- min(num_effective_pcs, 10)
    
    # Make sure UMAP uses at least 2 PCs -- is it even possible to have fewer than 2 PCs???
    num_pcs_to_use <- max(num_pcs_to_use, 2)
    
    # Adjust the dimensions used in FindNeighbors and UMAP according to the number of effective PCs
    scRNAlist[[i]] <- FindNeighbors(scRNAlist[[i]], dims = 1:num_pcs_to_use)
    scRNAlist[[i]] <- FindClusters(scRNAlist[[i]], resolution = 0.4)
    
    # Run UMAP dimensionality reduction for visualization, to help inspect clustering and doublet detection results
    scRNAlist[[i]] <- RunUMAP(scRNAlist[[i]], dims = 1:num_pcs_to_use)
    
    # Step 1: Select the optimal pK value by scanning multiple pK parameters to compute doublet detection metrics under different conditions
    sweep.res.list <- paramSweep(scRNAlist[[i]], PCs = 1:num_pcs_to_use, sct = FALSE)
    
    # Use summarizeSweep to summarize the sweep results and obtain doublet detection statistics for different pK values
    sweep.stats <- summarizeSweep(sweep.res.list, GT = FALSE)
    
    # Select the pK value with the maximum BCmetric from the sweep statistics as the optimal pK
    bcmvn <- find.pK(sweep.stats)    #A NULL display is normal
    pk_optimal <- as.numeric(bcmvn[which.max(bcmvn$BCmetric), "pK"])  
    
    # Step 2: Estimate the number of doublets, computing the expected number of doublets in the sample from the expected doublet rate  
    nExp_poi <- round(doublet_rate * ncol(scRNAlist[[i]]))
    
    # Step 3: Identify doublets with DoubletFinder, based on pN and the optimal pK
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
# 4.copy. Filter doublets using DoubletFinder -- no random adjustment
# For merging batch 3, many datasets are small, so some computations fail; run them one by one in the list, and change the n_neighbors parameter if one fails
# Enable the progress bar
handlers(global = TRUE)
# Create a list to store the filtered data
scRNAlist_filtered <- list()

with_progress({
  p <- progressor(steps = length(scRNAlist))
  
  for (i in 1:length(scRNAlist)) {
    
    doublet_rate <- 0.075  
    
    scRNAlist[[i]] <- NormalizeData(scRNAlist[[i]])
    
    scRNAlist[[i]] <- FindVariableFeatures(scRNAlist[[i]])
    
    scRNAlist[[i]] <- ScaleData(scRNAlist[[i]])
    
    scRNAlist[[i]] <- RunPCA(scRNAlist[[i]])
    
    # Determine the number of effective PCs: compute the standard deviation of each PC and count those with standard deviation > 1
    pca_stdev <- scRNAlist[[i]]@reductions$pca@stdev
    num_effective_pcs <- sum(pca_stdev > 1)  # Number of PCs with standard deviation > 1
    
    # If fewer than 10 effective PCs, set the actual number of PCs accordingly
    num_pcs_to_use <- min(num_effective_pcs, 10)
    
    # Make sure UMAP uses at least 2 PCs -- is it even possible to have fewer than 2 PCs???
    num_pcs_to_use <- max(num_pcs_to_use, 2)
    
    # Adjust the dimensions used in FindNeighbors and UMAP according to the number of effective PCs
    scRNAlist[[i]] <- FindNeighbors(scRNAlist[[i]], dims = 1:num_pcs_to_use)
    scRNAlist[[i]] <- FindClusters(scRNAlist[[i]], resolution = 0.4)
    
    # Run UMAP dimensionality reduction for visualization, to help inspect clustering and doublet detection results
    scRNAlist[[i]] <- RunUMAP(scRNAlist[[i]], dims = 1:num_pcs_to_use)
    
    # Step 1: Select the optimal pK value by scanning multiple pK parameters to compute doublet detection metrics under different conditions
    sweep.res.list <- paramSweep(scRNAlist[[i]], PCs = 1:num_pcs_to_use, sct = FALSE)
    
    # Use summarizeSweep to summarize the sweep results and obtain doublet detection statistics for different pK values
    sweep.stats <- summarizeSweep(sweep.res.list, GT = FALSE)
    
    # Select the pK value with the maximum BCmetric from the sweep statistics as the optimal pK
    bcmvn <- find.pK(sweep.stats)    #A NULL display is normal
    pk_optimal <- as.numeric(bcmvn[which.max(bcmvn$BCmetric), "pK"])  
    
    # Step 2: Estimate the number of doublets, computing the expected number of doublets in the sample from the expected doublet rate  
    nExp_poi <- round(doublet_rate * ncol(scRNAlist[[i]]))
    
    # Step 3: Identify doublets with DoubletFinder, based on pN and the optimal pK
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
# 5. CCA integration based on exp_names
# Correctly extract the unique values of exp_names in @meta.data
exp_groups <- unique(sapply(scRNAlist_filtered, function(x) unique(x@meta.data$exp_names)))


# Group data into a new list by experiment group -- each object in the list holds data with the same experiment name
# Each element of grouped_list is a sublist
grouped_list <- lapply(exp_groups, function(group) {
  # Select the Seurat objects belonging to the current experiment group
  Filter(function(x) {
    unique_group <- unique(x@meta.data$exp_names)  # Get the unique exp_names values of the current object
    group %in% unique_group  # Check whether the current experiment group is in the object's exp_names
  }, scRNAlist_filtered)
})

# Initialize the results list
cca_integrated_list <- list()
cca_integrated_list <- setNames(vector("list", length(exp_groups)), exp_groups)



# For each set of data with the same experiment name
for (i in seq_along(grouped_list)) {
  
  cat(sprintf("Processing group %s, containing %d objects\n", exp_groups[i], length(grouped_list[[i]])))
  
  tryCatch({
    
    # Extract the intersection of gene names across all objects in this group
    shared_genes <- Reduce(intersect, lapply(grouped_list[[i]], rownames))
    cat(sprintf("Number of shared genes in group %s: %d\n", exp_groups[i], length(shared_genes)))    
    
    # Step 1: Normalization and variable gene finding; lapply is a loop that normalizes and finds highly variable genes for each object
    grouped_list[[i]] <- lapply(grouped_list[[i]], function(obj) {
      obj <- obj[shared_genes, ]  # Keep the intersection genes
      obj <- NormalizeData(obj, normalization.method = "LogNormalize", scale.factor = 10000)
      obj <- FindVariableFeatures(obj, selection.method = "vst", nfeatures = 2000)
      return(obj)
    })
    cat(sprintf("Group %s: normalization and highly variable gene selection completed\n", exp_groups[i]))
    
    # Step 2: Select integration features
    #features <- SelectIntegrationFeatures(object.list = grouped_list[[i]], nfeatures = 2000)
    features <- rownames(grouped_list[[i]][[1]])  # Try integrating with all genes to avoid problems later
    
    # Step 3: Find anchors                                                                               # k.anchor = 30  is it necessary to set this parameter?
    anchors <- FindIntegrationAnchors(object.list = grouped_list[[i]], anchor.features = features, reduction = "cca")
    
    # Step 4: Integrate the data
    cca_integrated <- IntegrateData(anchorset = anchors)  # k.weight = 200  is it necessary to set this parameter?
    
    # Save the integration result -- this is integrated into a single object
    cca_integrated_list[[exp_groups[i]]] <- cca_integrated
    cat(sprintf("Group %s: integration completed\n", exp_groups[i]))
    
  }, error = function(e) {
    warning(sprintf("Group %s failed; error message: %s", exp_groups[i], e$message))
  })
}
# Print the integration completion message
cat("CCA integration of all groups completed!\n")

Layers(cca_integrated_list[["2"]])

str(cca_integrated_list[["2"]])


# Remember to change the object name, or make a backup
cca_integrated_list_copy <- cca_integrated_list

####################################################################################################################################################

# Find the genes shared by all integrated objects
shared_genes <- Reduce(intersect, lapply(cca_integrated_list, rownames))

# Keep genes with consistent names
cca_integrated_list <- lapply(cca_integrated_list, function(obj) {
  obj <- obj[shared_genes, ]  # Keep only shared genes
  return(obj)
})



#######################################################################################################################################################
# 6. RPCA integration based on the CCA integration results
# Normalize and find variable genes on the CCA-integrated results -- normalization and variable genes were already done earlier
#cca_integrated_list <- lapply(cca_integrated_list, function(obj) {
#  obj <- NormalizeData(obj, normalization.method = "LogNormalize", scale.factor = 10000) # Normalization
#  obj <- FindVariableFeatures(obj, selection.method = "vst", nfeatures = 2000) # Find variable genes
#  return(obj)
#})

# Select integration features
features_rpca <- SelectIntegrationFeatures(object.list = cca_integrated_list, nfeatures = 2000)

# Scale and run PCA on all objects
cca_integrated_list <- lapply(cca_integrated_list, function(obj) {
  obj <- ScaleData(obj) # Scale the data
  obj <- RunPCA(obj, npcs = 50) # PCA dimensionality reduction, 50 PCs by default
  return(obj)
})

# Parameters may need adjusting later,
# Find RPCA anchors
rpca_anchors <- FindIntegrationAnchors(
  object.list = cca_integrated_list,
  anchor.features = features_rpca,
  reduction = "rpca",
  k.anchor = 100,  # Higher k.anchor
  k.filter = 100,  # Appropriately increase k.filter
  k.score = 30     # Keep default
)

# Perform the final RPCA integration
rpca_integrated <- IntegrateData(anchorset = rpca_anchors,k.weight = 60)

# Normalize, run PCA and UMAP on the integrated data
rpca_integrated <- ScaleData(rpca_integrated) %>%
  RunPCA(npcs = 50) %>% # Rerun PCA to ensure consistency
  RunUMAP(dims = 1:30)  # Run UMAP using PCs 1 to 30




names(cca_integrated_list) # View the group names after integration
cca_integrated_list[[1]] # View the integration result of one group

rpca_integrated

DimPlot(rpca_integrated, reduction = "umap", group.by = "exp_names")








# Remove NULL values
# cca_integrated_list <- Filter(Negate(is.null), cca_integrated_list)
if (length(cca_integrated_list) < 2) {
  stop("Not enough valid CCA integration results to continue with RPCA integration!")
}

# Normalize and select highly variable genes on the CCA integration results
cca_integrated_list <- lapply(cca_integrated_list, function(obj) {
  tryCatch({
    obj <- NormalizeData(obj, normalization.method = "LogNormalize", scale.factor = 10000)
    obj <- FindVariableFeatures(obj, selection.method = "vst", nfeatures = 2000)
    return(obj)
  }, error = function(e) {
    warning(sprintf("Object processing failed; error message: %s", e$message))
    return(NULL)
  })
})

# Remove objects that failed processing
# cca_integrated_list <- Filter(Negate(is.null), cca_integrated_list)

# Check the number of objects
if (length(cca_integrated_list) < 2) {
  stop("Not enough valid objects to select integration features or perform RPCA integration!")
}

# Select integration features
features_rpca <- SelectIntegrationFeatures(object.list = cca_integrated_list, nfeatures = 2000)

# Scale and run PCA on all objects
cca_integrated_list <- lapply(cca_integrated_list, function(obj) {
  obj <- ScaleData(obj)
  obj <- RunPCA(obj, npcs = 50)
  return(obj)
})

# Find RPCA anchors
rpca_anchors <- tryCatch({
  FindIntegrationAnchors(object.list = cca_integrated_list, anchor.features = features_rpca, reduction = "rpca")
}, error = function(e) {
  stop(sprintf("RPCA anchor finding failed; error message: %s", e$message))
})

# Perform the final RPCA integration
rpca_integrated <- tryCatch({
  IntegrateData(anchorset = rpca_anchors)
}, error = function(e) {
  stop(sprintf("RPCA integration failed; error message: %s", e$message))
})

# Normalize, run PCA and UMAP on the integrated data
rpca_integrated <- ScaleData(rpca_integrated) %>%
  RunPCA(npcs = 50) %>%
  RunUMAP(dims = 1:30)

# Print the integration completion message
cat(sprintf("RPCA integration completed: %d cells and %d genes\n", ncol(rpca_integrated), nrow(rpca_integrated)))

# Visualize
DimPlot(rpca_integrated, reduction = "umap", group.by = "exp_names")













