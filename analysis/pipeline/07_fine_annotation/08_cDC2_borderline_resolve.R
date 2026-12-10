# 核查07脚本发现的2,526个"CD1C+CLEC10A+双阳性，但CellTypist仍判CD14 monocyte"细胞，
# 究竟是被CellTypist漏判的真cDC2，还是普通单核细胞的低水平背景/微弱表达噪音。
# 方法：对比三组的核心单核marker(CD14,LYZ,S100A8,S100A9,FCN1)和cDC2标志性marker(HLA-DRA,
# CD1C,CLEC10A,FCER1A)整体表达水平(pct.exp+avg.exp)：
#   A组=confirmed cDC2(CellTypist L2=cDC2, 已拆出)
#   B组=borderline(CD1C+CLEC10A双阳性但CellTypist仍判CD14 monocyte)
#   C组=clean monocyte对照(随机抽样，排除A/B)

# 数据根目录（原始工作区，含 rds 与 results/）由环境变量 AGENCRNA_ROOT 指定，见 configs/paths.example.env
PROJECT_ROOT <- Sys.getenv("AGENCRNA_ROOT")
if (!nzchar(PROJECT_ROOT)) stop("请先设置环境变量 AGENCRNA_ROOT")

library(Seurat)
library(dplyr)

t0 <- Sys.time()

ct_pred <- read.csv(file.path(PROJECT_ROOT, "rerun/celltypist_test/results/celltypist_predictions_per_cell.csv"), row.names = 1)
ct_pred$barcode <- rownames(ct_pred)

cat("读取Monocyte_clustered.rds...\n")
mono_obj <- readRDS(file.path(PROJECT_ROOT, "rerun/06_fine_clustering/results/Monocyte/Monocyte_clustered.rds"))
cat("细胞数:", ncol(mono_obj), "，用时:", format(Sys.time() - t0), "\n")

markers_check <- c("CD1C", "CLEC10A")
counts <- GetAssayData(mono_obj, layer = "counts")[markers_check, ]
strict_cdc2 <- counts["CD1C", ] > 0 & counts["CLEC10A", ] > 0

meta <- data.frame(barcode = colnames(mono_obj), strict_cdc2_marker = strict_cdc2)
meta <- merge(meta, ct_pred[, c("barcode", "celltypist_L2")], by = "barcode")
rownames(meta) <- meta$barcode
meta <- meta[colnames(mono_obj), ]

group <- rep("C_clean_monocyte", ncol(mono_obj))
group[meta$celltypist_L2 == "cDC2"] <- "A_confirmed_cDC2"
group[meta$strict_cdc2_marker & meta$celltypist_L2 == "CD14 monocyte"] <- "B_borderline_marker_pos_but_CT_monocyte"
cat("\n分组统计:\n")
print(table(group))

mono_obj$check_group <- group

set.seed(42)
c_idx <- which(group == "C_clean_monocyte")
c_sample <- sample(c_idx, 3000)
keep_idx <- c(which(group %in% c("A_confirmed_cDC2", "B_borderline_marker_pos_but_CT_monocyte")), c_sample)
sub_obj <- subset(mono_obj, cells = colnames(mono_obj)[keep_idx])
cat("\n验证子集细胞数:", ncol(sub_obj), "\n")
rm(mono_obj); gc()

check_markers <- c("CD14", "LYZ", "S100A8", "S100A9", "FCN1",   # 单核核心
                    "HLA-DRA", "CD1C", "CLEC10A", "FCER1A")     # cDC2标志
present <- intersect(check_markers, rownames(sub_obj))
missing <- setdiff(check_markers, rownames(sub_obj))
if (length(missing) > 0) cat("缺失基因:", paste(missing, collapse=", "), "\n")

dp <- DotPlot(sub_obj, features = present, group.by = "check_group")
write.csv(dp$data, file.path(PROJECT_ROOT, "rerun/07_fine_annotation/results/cDC2_borderline_resolve_dotplot.csv"), row.names = FALSE)

cat("\n=== 三组 pct.exp(%) 对比 ===\n")
wide_pct <- reshape(dp$data[, c("id", "features.plot", "pct.exp")], idvar = "id", timevar = "features.plot", direction = "wide")
colnames(wide_pct) <- gsub("^pct\\.exp\\.", "", colnames(wide_pct))
print(wide_pct, row.names = FALSE)

cat("\n=== 三组 avg.exp.scaled 对比(标准化后平均表达强度) ===\n")
wide_avg <- reshape(dp$data[, c("id", "features.plot", "avg.exp.scaled")], idvar = "id", timevar = "features.plot", direction = "wide")
colnames(wide_avg) <- gsub("^avg\\.exp\\.scaled\\.", "", colnames(wide_avg))
print(wide_avg, row.names = FALSE)

cat("\n全部完成，总用时:", format(Sys.time() - t0), "\n")
