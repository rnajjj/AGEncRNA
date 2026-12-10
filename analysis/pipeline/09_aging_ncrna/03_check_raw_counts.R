# 数据根目录（原始工作区，含 rds 与 results/）由环境变量 AGENCRNA_ROOT 指定，见 configs/paths.example.env
PROJECT_ROOT <- Sys.getenv("AGENCRNA_ROOT")
if (!nzchar(PROJECT_ROOT)) stop("请先设置环境变量 AGENCRNA_ROOT")

library(Seurat)
obj <- readRDS(file.path(PROJECT_ROOT, "rerun/08_reassembly/results/final_annotated_obj.rds"))

cat("=== Assays ===\n")
print(Assays(obj))

cat("\n=== RNA assay layers ===\n")
print(Layers(obj[["RNA"]]))

cts <- GetAssayData(obj, assay = "RNA", layer = "counts")
cat("\ncounts层维度:", paste(dim(cts), collapse=" x "), "\n")
sample_vals <- cts[1:5, 1:5]
cat("counts左上角5x5值示例:\n")
print(as.matrix(sample_vals))
cat("\n是否全为整数(抽样10000个非零值检验):\n")
nz <- cts@x[1:min(10000, length(cts@x))]
cat("全部为整数:", all(nz == round(nz)), " 范围:", min(nz), "-", max(nz), "\n")

dat <- tryCatch(GetAssayData(obj, assay = "RNA", layer = "data"), error = function(e) NULL)
if (!is.null(dat)) {
  cat("\ndata层(归一化后)左上角5x5:\n")
  print(as.matrix(dat[1:5, 1:5]))
}

cat("\n基因数:", nrow(obj), " 细胞数:", ncol(obj), "\n")
