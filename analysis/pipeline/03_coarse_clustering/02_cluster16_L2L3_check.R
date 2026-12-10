# 目的：裁决簇16(1173细胞，原marker判断Basophil/Mast，CellTypist L1众数判Progenitor cell)的归属，
# 查看CellTypist L2/L3对这个簇具体给出的标签，判断AIFI模型有没有更细粒度的Basophil/Mast相关标签。

# 数据根目录（原始工作区，含 rds 与 results/）由环境变量 AGENCRNA_ROOT 指定，见 configs/paths.example.env
PROJECT_ROOT <- Sys.getenv("AGENCRNA_ROOT")
if (!nzchar(PROJECT_ROOT)) stop("请先设置环境变量 AGENCRNA_ROOT")

library(Seurat)
library(dplyr)

t0 <- Sys.time()

obj <- readRDS(file.path(PROJECT_ROOT, "rerun/02_clisi_theta_select/results/baseline_theta0_coarse_annotated.rds"))
cluster_meta <- data.frame(
  barcode = rownames(obj@meta.data),
  cluster = obj@meta.data[["RNA_snn_res.0.05"]]
)
rm(obj); gc()

ct_pred <- read.csv(file.path(PROJECT_ROOT, "rerun/celltypist_test/results/celltypist_predictions_per_cell.csv"),
                     row.names = 1)
ct_pred$barcode <- rownames(ct_pred)

merged <- merge(cluster_meta, ct_pred, by = "barcode")
sub16 <- merged[merged$cluster == "16", ]
cat("簇16细胞数:", nrow(sub16), "\n\n")

cat("=== L1标签分布 ===\n")
print(round(prop.table(table(sub16$celltypist_L1)) * 100, 1))

cat("\n=== L2标签分布 ===\n")
print(round(prop.table(table(sub16$celltypist_L2)) * 100, 1))

cat("\n=== L3标签分布 ===\n")
print(round(prop.table(table(sub16$celltypist_L3)) * 100, 1))

cat("\n=== 置信度中位数 ===\n")
cat("L1_conf:", median(sub16$celltypist_L1_conf), "\n")
cat("L2_conf:", median(sub16$celltypist_L2_conf), "\n")
cat("L3_conf:", median(sub16$celltypist_L3_conf), "\n")

# 检查AIFI模型是否含有Basophil/Mast相关标签
cat("\n=== AIFI模型标签体系中是否存在Basophil/Mast相关标签 ===\n")
model_dir <- file.path(PROJECT_ROOT, "pbmc_refer")
cat("(通过全体细胞的L2/L3标签取值范围检查，若模型体系里根本没有这类标签，本簇不可能被判成这类)\n")
all_l2 <- unique(merged$celltypist_L2)
all_l3 <- unique(merged$celltypist_L3)
cat("L2标签里含Baso/Mast相关关键词的:", paste(grep("Baso|Mast", all_l2, value=TRUE, ignore.case=TRUE), collapse=", "), "\n")
cat("L3标签里含Baso/Mast相关关键词的:", paste(grep("Baso|Mast", all_l3, value=TRUE, ignore.case=TRUE), collapse=", "), "\n")
cat("L2标签里含Progenitor相关关键词的:", paste(grep("Progenitor|HSC|CD34", all_l2, value=TRUE, ignore.case=TRUE), collapse=", "), "\n")
cat("L3标签里含Progenitor相关关键词的:", paste(grep("Progenitor|HSC|CD34", all_l3, value=TRUE, ignore.case=TRUE), collapse=", "), "\n")

write.csv(sub16, file.path(PROJECT_ROOT, "rerun/03_coarse_clustering/results/cluster16_celltypist_detail.csv"), row.names = FALSE)

cat("\n全部完成，用时:", format(Sys.time() - t0), "\n")
