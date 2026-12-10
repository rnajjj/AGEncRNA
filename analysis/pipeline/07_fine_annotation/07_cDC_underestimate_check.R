# 核查：cDC是否被低估？之前(04/05脚本)只信任CellTypist L2标签=cDC1/cDC2/ASDC的细胞，
# 拆出2,833个。但如果有一批细胞marker阳性、却被CellTypist误判成CD14 monocyte(没被拆出来)，
# 就会低估cDC规模。本脚本直接看marker基因本身的表达(不依赖CellTypist标签)，扫描当前
# Monocyte桶(166,159细胞，含v4改判后)里cDC2(CLEC10A/CD1C/FCER1A)和cDC1(XCR1/CLEC9A/THBD)
# 的marker阳性细胞，并与CellTypist L2标签交叉，看有没有"marker阳性但未被识别为cDC"的遗漏。

# 数据根目录（原始工作区，含 rds 与 results/）由环境变量 AGENCRNA_ROOT 指定，见 configs/paths.example.env
PROJECT_ROOT <- Sys.getenv("AGENCRNA_ROOT")
if (!nzchar(PROJECT_ROOT)) stop("请先设置环境变量 AGENCRNA_ROOT")

library(Seurat)
library(dplyr)

t0 <- Sys.time()

ct_pred <- read.csv(file.path(PROJECT_ROOT, "rerun/celltypist_test/results/celltypist_predictions_per_cell.csv"), row.names = 1)
ct_pred$barcode <- rownames(ct_pred)

cat("读取当前v4最终注释对象...\n")
obj <- readRDS(file.path(PROJECT_ROOT, "rerun/08_reassembly/results/final_annotated_obj.rds"))
cat("读取完成，用时:", format(Sys.time() - t0), "\n")

mono_barcodes <- rownames(obj@meta.data)[obj$Cell_Type_L1 == "Monocyte"]
cat("当前Monocyte桶细胞数:", length(mono_barcodes), "\n")

# 需要原始counts矩阵；Monocyte_clustered.rds(146,927，原始monocyte lineage子集)覆盖了
# 绝大部分Monocyte桶细胞(v4新增的22,065细胞来自T桶，已用marker确认0%表达T/NK marker，
# 是干净单核细胞，此处优先核查原始子集，覆盖率高，且是cDC最可能藏身之处)
mono_obj <- readRDS(file.path(PROJECT_ROOT, "rerun/06_fine_clustering/results/Monocyte/Monocyte_clustered.rds"))
rm(obj); gc()
cat("Monocyte_clustered.rds细胞数:", ncol(mono_obj), "\n")

cdc2_markers <- c("CLEC10A", "CD1C", "FCER1A")
cdc1_markers <- c("XCR1", "CLEC9A", "THBD")
all_markers <- c(cdc2_markers, cdc1_markers)
present <- intersect(all_markers, rownames(mono_obj))
cat("数据中存在的marker:", paste(present, collapse=", "), "\n")
missing <- setdiff(all_markers, rownames(mono_obj))
if (length(missing) > 0) cat("数据中不存在的marker:", paste(missing, collapse=", "), "\n")

# 取counts，逐基因判断阳性(count>0)
counts <- GetAssayData(mono_obj, layer = "counts")[present, ]
pos_mat <- counts > 0

cat("\n=== 全体Monocyte桶(146,927细胞原始子集)各marker阳性细胞数/比例 ===\n")
for (g in present) {
  n_pos <- sum(pos_mat[g, ])
  cat(g, ": ", n_pos, " (", round(100*n_pos/ncol(mono_obj), 2), "%)\n", sep="")
}

# cDC2阳性定义：CD1C或CLEC10A任一阳性(更宽松，避免漏检)
cdc2_present <- intersect(cdc2_markers, present)
cdc1_present <- intersect(cdc1_markers, present)
cdc2_any_pos <- colSums(pos_mat[cdc2_present, , drop=FALSE] ) >= 1
cdc1_any_pos <- if (length(cdc1_present) > 0) colSums(pos_mat[cdc1_present, , drop=FALSE]) >= 1 else rep(FALSE, ncol(mono_obj))

cat("\ncDC2候选(CD1C或CLEC10A任一阳性)细胞数:", sum(cdc2_any_pos), "(", round(100*sum(cdc2_any_pos)/ncol(mono_obj),2), "%)\n")
cat("cDC1候选(XCR1/CLEC9A/THBD任一阳性)细胞数:", sum(cdc1_any_pos), "(", round(100*sum(cdc1_any_pos)/ncol(mono_obj),2), "%)\n")

# 交叉CellTypist L2标签，看这些marker阳性细胞里，有多少已经被识别为cDC，多少被漏判(标成monocyte)
meta <- data.frame(barcode = colnames(mono_obj), cdc2_pos = cdc2_any_pos, cdc1_pos = cdc1_any_pos)
meta <- merge(meta, ct_pred[, c("barcode", "celltypist_L2")], by = "barcode")

cat("\n=== cDC2 marker阳性细胞的CellTypist L2标签分布 ===\n")
print(sort(table(meta$celltypist_L2[meta$cdc2_pos]), decreasing = TRUE)[1:10])

cat("\n=== cDC1 marker阳性细胞的CellTypist L2标签分布 ===\n")
print(sort(table(meta$celltypist_L2[meta$cdc1_pos]), decreasing = TRUE)[1:10])

# 更严格版本：要求marker基因pct同时较高(比如CD1C+CLEC10A同时阳性)，减少单基因噪音误判
strict_cdc2 <- pos_mat["CD1C", ] & pos_mat["CLEC10A", ]
cat("\n严格cDC2候选(CD1C且CLEC10A同时阳性)细胞数:", sum(strict_cdc2), "\n")
strict_meta <- data.frame(barcode = colnames(mono_obj)[strict_cdc2])
strict_meta <- merge(strict_meta, ct_pred[, c("barcode", "celltypist_L2")], by = "barcode")
cat("这些细胞的CellTypist L2标签分布:\n")
print(sort(table(strict_meta$celltypist_L2), decreasing = TRUE))

cat("\n全部完成，总用时:", format(Sys.time() - t0), "\n")
