# 目的：从已有的粗分类注释对象(baseline theta=0)导出raw counts矩阵(限制在
# CellTypist L1/L2/L3模型需要的2630个基因并集内，减小体积)+ meta.data，
# 供Python/celltypist读取做兼容性测试，跟现有marker+SingleR判断的Cell_Type_L1对比。

# 数据根目录（原始工作区，含 rds 与 results/）由环境变量 AGENCRNA_ROOT 指定，见 configs/paths.example.env
PROJECT_ROOT <- Sys.getenv("AGENCRNA_ROOT")
if (!nzchar(PROJECT_ROOT)) stop("请先设置环境变量 AGENCRNA_ROOT")

library(Seurat)
library(Matrix)

t0 <- Sys.time()
in_path <- file.path(PROJECT_ROOT, "rerun/02_clisi_theta_select/results/baseline_theta0_coarse_annotated.rds")
gene_list_path <- file.path(PROJECT_ROOT, "rerun/celltypist_test/models/union_genes.txt")
out_dir <- file.path(PROJECT_ROOT, "rerun/celltypist_test/data")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

cat("读取已注释对象:", format(Sys.time()), "\n")
seurat_obj <- readRDS(in_path)
cat("读取完成，用时:", format(Sys.time() - t0), "，细胞数:", ncol(seurat_obj), "\n")

model_genes <- readLines(gene_list_path)
genes_present <- intersect(model_genes, rownames(seurat_obj))
genes_missing <- setdiff(model_genes, rownames(seurat_obj))
cat("模型需要的基因:", length(model_genes), "，本项目数据里存在:", length(genes_present),
    "，缺失:", length(genes_missing), "\n")
if (length(genes_missing) > 0) {
  cat("缺失基因示例:", paste(head(genes_missing, 20), collapse=", "), "\n")
}

counts <- GetAssayData(seurat_obj, layer = "counts")[genes_present, ]
cat("导出counts矩阵维度:", paste(dim(counts), collapse=" x "), "\n")

writeMM(counts, file.path(out_dir, "counts.mtx"))
writeLines(rownames(counts), file.path(out_dir, "genes.txt"))
writeLines(colnames(counts), file.path(out_dir, "barcodes.txt"))

meta_cols <- intersect(c("Cell_Type_L1", "personid", "batch", "sample_names", "age", "agegroup"), colnames(seurat_obj@meta.data))
cat("实际导出的meta列:", paste(meta_cols, collapse=", "), "\n")
meta_export <- seurat_obj@meta.data[, meta_cols, drop = FALSE]
meta_export$barcode <- rownames(meta_export)
write.csv(meta_export, file.path(out_dir, "metadata.csv"), row.names = FALSE)

cat("\n已导出至:", out_dir, "\n")
cat("全部完成，总用时:", format(Sys.time() - t0), "\n")
