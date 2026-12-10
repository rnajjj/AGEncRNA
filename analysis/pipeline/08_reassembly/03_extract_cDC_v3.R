# 阶段7 v3：从Monocyte桶拆出cDC1/cDC2/ASDC，新增"cDC"大类(2026-08-20，专家意见+marker独立验证确认)。
# 依据：rerun/07_fine_annotation/scripts/04_cDC_investigation.R(定位候选细胞) +
#       05_cDC_marker_verification.R(XCR1/CLEC9A/BATF3/CD1C/CLEC10A marker独立验证，非循环论证)

# 数据根目录（原始工作区，含 rds 与 results/）由环境变量 AGENCRNA_ROOT 指定，见 configs/paths.example.env
PROJECT_ROOT <- Sys.getenv("AGENCRNA_ROOT")
if (!nzchar(PROJECT_ROOT)) stop("请先设置环境变量 AGENCRNA_ROOT")

library(Seurat)
library(dplyr)

t0 <- Sys.time()

ct_pred <- read.csv(file.path(PROJECT_ROOT, "rerun/celltypist_test/results/celltypist_predictions_per_cell.csv"), row.names = 1)
ct_pred$barcode <- rownames(ct_pred)

cat("读取阶段7 v2最终注释对象...\n")
obj <- readRDS(file.path(PROJECT_ROOT, "rerun/08_reassembly/results/final_annotated_obj.rds"))
cat("读取完成，用时:", format(Sys.time() - t0), "，细胞数:", ncol(obj), "\n")

meta <- data.frame(barcode = rownames(obj@meta.data), Cell_Type_L1 = obj$Cell_Type_L1)
meta <- merge(meta, ct_pred[, c("barcode", "celltypist_L2")], by = "barcode", all.x = TRUE)
rownames(meta) <- meta$barcode
meta <- meta[rownames(obj@meta.data), ]

is_cDC <- meta$Cell_Type_L1 == "Monocyte" & meta$celltypist_L2 %in% c("cDC1", "cDC2", "ASDC")
cat("\n从Monocyte桶拆出的cDC候选细胞数:", sum(is_cDC), "\n")
print(table(meta$celltypist_L2[is_cDC]))

obj$Cell_Type_L1_before_cDC_split <- obj$Cell_Type_L1
obj$Cell_Type_L1[is_cDC] <- "cDC"
obj$Sub_cell_type[is_cDC] <- meta$celltypist_L2[is_cDC]

cat("\n=== 最终Cell_Type_L1分布(v3，含cDC拆分) ===\n")
print(table(obj$Cell_Type_L1))

out_path <- file.path(PROJECT_ROOT, "rerun/08_reassembly/results/final_annotated_obj.rds")
saveRDS(obj, out_path)
cat("\n已覆盖保存(v3):", out_path, "\n")

write.csv(as.data.frame(table(obj$Cell_Type_L1, obj$Sub_cell_type, useNA = "ifany")),
          file.path(PROJECT_ROOT, "rerun/08_reassembly/results/final_Cell_Type_L1_Sub_cell_type_counts.csv"), row.names = FALSE)

cat("\n全部完成，总用时:", format(Sys.time() - t0), "\n")
