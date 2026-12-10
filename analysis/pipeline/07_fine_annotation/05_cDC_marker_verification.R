# 验证Monocyte桶里被CellTypist L2判为cDC1/cDC2/ASDC的~2,833个细胞，是否有独立marker证据支持
# (不能只信CellTypist单一证据，参考本次NKT教训)。
# marker: cDC1(XCR1,CLEC9A,THBD,BATF3)、cDC2(CD1C,FCER1A,CLEC10A,SIRPA)、单核对照(CD14,FCGR3A,ITGAX,CST3)

# 数据根目录（原始工作区，含 rds 与 results/）由环境变量 AGENCRNA_ROOT 指定，见 configs/paths.example.env
PROJECT_ROOT <- Sys.getenv("AGENCRNA_ROOT")
if (!nzchar(PROJECT_ROOT)) stop("请先设置环境变量 AGENCRNA_ROOT")

library(Seurat)
library(dplyr)

t0 <- Sys.time()

ct_pred <- read.csv(file.path(PROJECT_ROOT, "rerun/celltypist_test/results/celltypist_predictions_per_cell.csv"), row.names = 1)
ct_pred$barcode <- rownames(ct_pred)

cat("读取Monocyte精细聚类对象...\n")
mono_obj <- readRDS(file.path(PROJECT_ROOT, "rerun/06_fine_clustering/results/Monocyte/Monocyte_clustered.rds"))
cat("细胞数:", ncol(mono_obj), "，用时:", format(Sys.time() - t0), "\n")

meta <- data.frame(barcode = colnames(mono_obj))
meta <- merge(meta, ct_pred[, c("barcode", "celltypist_L2")], by = "barcode")
rownames(meta) <- meta$barcode
meta <- meta[colnames(mono_obj), ]

group <- ifelse(meta$celltypist_L2 %in% c("cDC1", "cDC2", "ASDC"), meta$celltypist_L2, "Other_Monocyte")
cat("\n分组细胞数:\n")
print(table(group))

mono_obj$dc_check_group <- group

# 对照组用随机抽样，避免全量Other_Monocyte(14万+)拖慢DotPlot
set.seed(42)
other_idx <- which(group == "Other_Monocyte")
sample_other <- sample(other_idx, min(5000, length(other_idx)))
keep_idx <- c(which(group %in% c("cDC1", "cDC2", "ASDC")), sample_other)

sub_obj <- subset(mono_obj, cells = colnames(mono_obj)[keep_idx])
cat("\n验证子集细胞数(cDC候选+对照抽样):", ncol(sub_obj), "\n")

markers <- c("XCR1", "CLEC9A", "THBD", "BATF3",           # cDC1
             "CD1C", "FCER1A", "CLEC10A", "SIRPA",         # cDC2
             "CD14", "FCGR3A", "ITGAX", "CST3")            # monocyte/DC通用对照

markers_present <- intersect(markers, rownames(sub_obj))
markers_missing <- setdiff(markers, rownames(sub_obj))
if (length(markers_missing) > 0) cat("缺失基因:", paste(markers_missing, collapse=", "), "\n")

dp <- DotPlot(sub_obj, features = markers_present, group.by = "dc_check_group")
write.csv(dp$data, file.path(PROJECT_ROOT, "rerun/07_fine_annotation/results/cDC_marker_verification_dotplot.csv"), row.names = FALSE)

cat("\n=== 各组marker表达比例(pct.exp%) ===\n")
wide <- reshape(dp$data[, c("id", "features.plot", "pct.exp")],
                 idvar = "id", timevar = "features.plot", direction = "wide")
colnames(wide) <- gsub("^pct\\.exp\\.", "", colnames(wide))
print(wide, row.names = FALSE)

cat("\n全部完成，总用时:", format(Sys.time() - t0), "\n")
