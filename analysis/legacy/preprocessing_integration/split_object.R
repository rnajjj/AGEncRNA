# Split data

# 1. Split the Seurat object by the sample_names attribute
seurat_list <- SplitObject(seurat_obj, split.by = "sample_names")

# 2. Inspect the list of split Seurat objects
names(seurat_list)


# Save each Seurat object one by one
for (sample_name in names(seurat_list)) {
  # Define a dynamic save path; the file name includes the sample name
  save_path <- file.path("/root/persondatabase/SRR3/", paste0(sample_name, ".rds"))
  
  # Save the Seurat object
  saveRDS(seurat_list[[sample_name]], file = save_path)
  
  # Print save information
  cat("Saved:", sample_name, "to", save_path, "\n")
}


#Rename and move

# Modified code for batch 1
mv /root/persondatabase/SRR1/SRR13911909.rds /root/persondatabase/No1_Group4_exp2_09_67F.rds
mv /root/persondatabase/SRR1/SRR13911910.rds /root/persondatabase/No2_Group4_exp2_10_73F.rds
mv /root/persondatabase/SRR1/SRR28637332.rds /root/persondatabase/No3_Group4_exp21_32_73M.rds
mv /root/persondatabase/SRR1/SRR28637338.rds /root/persondatabase/No4_Group5_exp21_38_77F.rds
mv /root/persondatabase/SRR1/SRR29761106.rds /root/persondatabase/No5_Group4_exp23_06_70F.rds
mv /root/persondatabase/SRR1/SRR29761105.rds /root/persondatabase/No6_Group4_exp23_05_67M.rds
mv /root/persondatabase/SRR1/SRR29761104.rds /root/persondatabase/No7_Group4_exp23_04_67M.rds
mv /root/persondatabase/SRR1/SRR29761103.rds /root/persondatabase/No8_Group3_exp23_03_60F.rds
mv /root/persondatabase/SRR1/SRR29761102.rds /root/persondatabase/No9_Group4_exp23_02_66F.rds
mv /root/persondatabase/SRR1/SRR29761101.rds /root/persondatabase/No10_Group3_exp23_01_60M.rds
mv /root/persondatabase/SRR1/SRR29761100.rds /root/persondatabase/No11_Group3_exp23_00_60F.rds
mv /root/persondatabase/SRR1/SRR29761099.rds /root/persondatabase/No12_Group4_exp23_99_74M.rds
mv /root/persondatabase/SRR1/SRR29761082.rds /root/persondatabase/No13_Group4_exp23_82_62F.rds
mv /root/persondatabase/SRR1/SRR29761081.rds /root/persondatabase/No14_Group5_exp23_81_76F.rds
mv /root/persondatabase/SRR1/SRR28353035.rds /root/persondatabase/No15_Group1_exp24_35_17F.rds
mv /root/persondatabase/SRR1/SRR28353039.rds /root/persondatabase/No16_Group1_exp24_39_12M.rds
mv /root/persondatabase/SRR1/SRR24783234.rds /root/persondatabase/No17_Group4_exp26_34_69M.rds
mv /root/persondatabase/SRR1/SRR24783233.rds /root/persondatabase/No18_Group4_exp26_33_72M.rds
mv /root/persondatabase/SRR1/SRR24783232.rds /root/persondatabase/No19_Group4_exp26_32_70M.rds
mv /root/persondatabase/SRR1/SRR24783231.rds /root/persondatabase/No20_Group4_exp26_31_65F.rds
mv /root/persondatabase/SRR1/SRR24783228.rds /root/persondatabase/No21_Group5_exp26_28_80F.rds
mv /root/persondatabase/SRR1/SRR24783217.rds /root/persondatabase/No22_Group4_exp26_17_71F.rds

# Modified code for batch 2
mv /root/persondatabase/SRR2/SRR27227508.rds /root/persondatabase/No23_Group1_exp27_08_24M.rds
mv /root/persondatabase/SRR2/SRR27227506.rds /root/persondatabase/No24_Group2_exp27_06_26M.rds
mv /root/persondatabase/SRR2/SRR27227504.rds /root/persondatabase/No25_Group1_exp27_04_24M.rds
mv /root/persondatabase/SRR2/SRR26157794.rds /root/persondatabase/No26_Group3_exp28_94_53F.rds
mv /root/persondatabase/SRR2/SRR26157772.rds /root/persondatabase/No27_Group3_exp28_72_46M.rds
mv /root/persondatabase/SRR2/SRR26157766.rds /root/persondatabase/No28_Group3_exp28_66_49F.rds
mv /root/persondatabase/SRR2/SRR14076858.rds /root/persondatabase/No29_Group3_exp28_58_50M.rds
mv /root/persondatabase/SRR2/SRR26274129.rds /root/persondatabase/No30_Group3_exp34_29_55F.rds
mv /root/persondatabase/SRR2/SRR26274128.rds /root/persondatabase/No31_Group3_exp34_28_48M.rds
mv /root/persondatabase/SRR2/SRR25445829.rds /root/persondatabase/No32_Group1_exp35_29_15N.rds
mv /root/persondatabase/SRR2/SRR25445830.rds /root/persondatabase/No33_Group1_exp35_30_15N.rds
mv /root/persondatabase/SRR2/SRR23696981.rds /root/persondatabase/No34_Group1_exp36_81_10M.rds
mv /root/persondatabase/SRR2/SRR23696980.rds /root/persondatabase/No35_Group1_exp36_80_16M.rds
mv /root/persondatabase/SRR2/SRR23696975.rds /root/persondatabase/No36_Group1_exp36_75_5F.rds
mv /root/persondatabase/SRR2/SRR24714871.rds /root/persondatabase/No37_Group1_exp42_71_11F.rds
mv /root/persondatabase/SRR2/SRR24714870.rds /root/persondatabase/No38_Group1_exp42_70_11M.rds
mv /root/persondatabase/SRR2/SRR24714867.rds /root/persondatabase/No39_Group1_exp42_67_11F.rds
mv /root/persondatabase/SRR2/SRR24714866.rds /root/persondatabase/No40_Group1_exp42_66_11F.rds
mv /root/persondatabase/SRR2/SRR22356863.rds /root/persondatabase/No41_Group1_exp48_63_25N.rds
mv /root/persondatabase/SRR2/SRR22356859.rds /root/persondatabase/No42_Group2_exp48_59_36N.rds
mv /root/persondatabase/SRR2/SRR21935028.rds /root/persondatabase/No43_Group1_exp53_28_9N.rds
mv /root/persondatabase/SRR2/SRR21935029.rds /root/persondatabase/No44_Group1_exp53_29_9N.rds
mv /root/persondatabase/SRR2/SRR21935031.rds /root/persondatabase/No45_Group1_exp53_31_9N.rds

# Modified code for batch 3
mv /root/persondatabase/SRR2/SRR.rds /root/persondatabase/No23_Group1_exp27_08_24M.rds



# Extract the specified sample by sample_name
subset_obj <- subset(seurat_obj, subset = sample_names %in% c("SRR29342298","SRR29342299","SRR29342300"))

# Save as an R object
saveRDS(subset_obj, file = "/root/persondatabase/No62_Group2_exp104_00_28F.rds")




n_cells <- ncol(seurat_obj)  # Number of columns equals the number of cells
print(n_cells)

# Filter out cells with nFeature_RNA <= 200
seurat_obj <- subset(seurat_obj, subset = nFeature_RNA > 200)

n_cells <- ncol(seurat_obj)  # Number of columns equals the number of cells
print(n_cells)



# Save the Seurat object as an RDS file
saveRDS(seurat_obj, file = "/root/persondatabase/No47_Group2_exp62_71_27F.rds")


#  46-57  need filtering

seurat_obj <- readRDS("/root/persondatabase/No46_Group2_exp60_0102_27M.rds")


# Save the Seurat object as an RDS file
saveRDS(seurat_obj, file = "/root/union/seurat_objfor4new.rds")










