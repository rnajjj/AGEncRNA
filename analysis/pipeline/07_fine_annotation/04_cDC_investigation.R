# 阶段6扩展：cDC检查(2026-08-20，专家意见指出最终8个L1大类缺少常规树突状细胞cDC1/cDC2)。
# 复用已有的CellTypist逐细胞L1/L2/L3预测(rerun/celltypist_test/)，跟当前最终Cell_Type_L1(v2,
# rerun/08_reassembly/results/final_annotated_obj.rds)交叉比对，回答：
# 1. pDC桶(2,804细胞)是否混了cDC1(CLEC9A是cDC1 marker，不是pDC marker，之前判定用错了marker)
# 2. Monocyte桶里是否藏着cDC2(CD1C/FCER1A/CLEC10A特征，转录组上接近单核细胞容易被漏判)
# 3. 全体630,979细胞里，CellTypist L1判为"DC"的细胞，目前分散在哪些Cell_Type_L1桶里

# 数据根目录（原始工作区，含 rds 与 results/）由环境变量 AGENCRNA_ROOT 指定，见 configs/paths.example.env
PROJECT_ROOT <- Sys.getenv("AGENCRNA_ROOT")
if (!nzchar(PROJECT_ROOT)) stop("请先设置环境变量 AGENCRNA_ROOT")

library(Seurat)
library(dplyr)

t0 <- Sys.time()

cat("读取当前最终注释对象(v2) meta.data...\n")
obj <- readRDS(file.path(PROJECT_ROOT, "rerun/08_reassembly/results/final_annotated_obj.rds"))
current_meta <- data.frame(barcode = rownames(obj@meta.data), Cell_Type_L1_v2 = obj$Cell_Type_L1)
rm(obj); gc()
cat("读取完成，用时:", format(Sys.time() - t0), "\n")

ct_pred <- read.csv(file.path(PROJECT_ROOT, "rerun/celltypist_test/results/celltypist_predictions_per_cell.csv"), row.names = 1)
ct_pred$barcode <- rownames(ct_pred)

merged <- merge(current_meta, ct_pred[, c("barcode", "celltypist_L1", "celltypist_L2", "celltypist_L3")], by = "barcode")
cat("合并后细胞数:", nrow(merged), "\n\n")

cat("============================================================\n")
cat("Q1: CellTypist L1判为'DC'的细胞，目前分散在哪些Cell_Type_L1桶？\n")
dc_l1 <- merged[merged$celltypist_L1 == "DC", ]
cat("总数:", nrow(dc_l1), "\n")
print(table(dc_l1$Cell_Type_L1_v2))

cat("\n这些DC细胞的L2/L3具体标签分布：\n")
cat("-- L2 --\n")
print(sort(table(dc_l1$celltypist_L2), decreasing = TRUE))
cat("-- L3(前10) --\n")
print(head(sort(table(dc_l1$celltypist_L3), decreasing = TRUE), 10))

cat("\n============================================================\n")
cat("Q2: pDC桶(2,804细胞)内部CellTypist L2/L3构成(是否混了cDC1)\n")
pdc_bucket <- merged[merged$Cell_Type_L1_v2 == "pDC", ]
cat("pDC桶总数:", nrow(pdc_bucket), "\n")
cat("-- L2分布 --\n")
print(round(100 * sort(table(pdc_bucket$celltypist_L2), decreasing = TRUE) / nrow(pdc_bucket), 1))
cat("-- L3分布(前10) --\n")
l3_dist <- round(100 * sort(table(pdc_bucket$celltypist_L3), decreasing = TRUE) / nrow(pdc_bucket), 1)
print(head(l3_dist, 10))

cat("\n============================================================\n")
cat("Q3: Monocyte桶(168,992细胞)内是否藏着cDC2/cDC1\n")
mono_bucket <- merged[merged$Cell_Type_L1_v2 == "Monocyte", ]
cat("Monocyte桶总数:", nrow(mono_bucket), "\n")
cat("-- L2分布(只看含DC关键词的) --\n")
l2_tab <- table(mono_bucket$celltypist_L2)
print(l2_tab[grepl("DC|cDC", names(l2_tab), ignore.case = TRUE)])
cat("-- 全部L2分布(前10) --\n")
print(head(sort(l2_tab, decreasing = TRUE), 10))
cat("-- L3分布(只看含DC关键词的) --\n")
l3_tab <- table(mono_bucket$celltypist_L3)
print(l3_tab[grepl("DC|cDC", names(l3_tab), ignore.case = TRUE)])

cat("\n全部完成，总用时:", format(Sys.time() - t0), "\n")
