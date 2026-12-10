# 阶段8数据交接：导出一份精简、干净的分析用对象到 data/raw/pbmc_67donor/
# - 保留raw counts(供TMM重新归一化) + 归一化后data层(供单细胞层面共表达分析)
# - 去掉scale.data(仅聚类用，下游用不到，体积大)
# - 去掉239列meta.data里的DoubletFinder调试列(pANN_*/DF.classifications_*)和中间注释列
# - 剔除Unclassified_technical(23,900个技术性/doublet细胞，已在阶段7确认不适合下游分析)

# 数据根目录（原始工作区，含 rds 与 results/）由环境变量 AGENCRNA_ROOT 指定，见 configs/paths.example.env
PROJECT_ROOT <- Sys.getenv("AGENCRNA_ROOT")
if (!nzchar(PROJECT_ROOT)) stop("请先设置环境变量 AGENCRNA_ROOT")

library(Seurat)

obj <- readRDS(file.path(PROJECT_ROOT, "rerun/08_reassembly/results/final_annotated_obj.rds"))
cat("原始细胞数:", ncol(obj), " 基因数:", nrow(obj), "\n")

# 剔除技术性细胞
obj <- subset(obj, subset = Cell_Type_L1 != "Unclassified_technical")
cat("剔除Unclassified_technical后细胞数:", ncol(obj), "\n")

# 精简meta.data：只保留下游分析必须的列
keep_cols <- c("personid", "age", "gender", "batch",
               "orig.ident", "sample_names", "exp_names",
               "nCount_RNA", "nFeature_RNA", "percent.mt",
               "Cell_Type_L1", "Sub_cell_type")
md <- obj@meta.data[, keep_cols]
md$age <- as.numeric(md$age)
obj@meta.data <- md

# 去掉scale.data层(聚类用中间产物，下游pseudobulk/共表达分析用不到)
obj[["RNA"]]$scale.data <- NULL

cat("\n=== 精简后meta.data列 ===\n")
print(colnames(obj@meta.data))

cat("\n=== 保留的layers ===\n")
print(Layers(obj[["RNA"]]))

out_dir <- file.path(PROJECT_ROOT, "data/raw/pbmc_67donor")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

saveRDS(obj, file.path(out_dir, "pbmc_annotated_rawcounts.rds"))
write.csv(obj@meta.data, file.path(out_dir, "pbmc_metadata.csv"), row.names = TRUE)

cat("\n已保存到:", out_dir, "\n")
cat("最终细胞数:", ncol(obj), " 基因数:", nrow(obj), "\n")
