# 核查T桶簇8/10/11/12(已reassign到Monocyte的22,065细胞)是否实际是cDC1/cDC2/pDC，
# 而非普通monocyte。AddModuleScore已发现簇8/11->cDC2最高分,簇12->cDC1最高分,簇10->pDC最高分，
# 与CellTypist L2(均判CD14 monocyte,70.6%-99.5%)矛盾，需要用CellTypist L3(论文原始71分类
# 专家标准)+独立marker DotPlot共同裁决。

# 数据根目录（原始工作区，含 rds 与 results/）由环境变量 AGENCRNA_ROOT 指定，见 configs/paths.example.env
PROJECT_ROOT <- Sys.getenv("AGENCRNA_ROOT")
if (!nzchar(PROJECT_ROOT)) stop("请先设置环境变量 AGENCRNA_ROOT")

library(Seurat)
library(dplyr)

t0 <- Sys.time()

ct_pred <- read.csv(file.path(PROJECT_ROOT, "rerun/celltypist_test/results/celltypist_predictions_per_cell.csv"), row.names = 1)
ct_pred$barcode <- rownames(ct_pred)

cat("读取T_cell_clustered.rds...\n")
t_obj <- readRDS(file.path(PROJECT_ROOT, "rerun/06_fine_clustering/results/T_cell/T_cell_clustered.rds"))
Idents(t_obj) <- "RNA_snn_res.0.05"
target_clusters <- c("8", "10", "11", "12")
sub_obj <- subset(t_obj, idents = target_clusters)
cat("目标簇合计细胞数:", ncol(sub_obj), "\n")
rm(t_obj); gc()

meta <- data.frame(barcode = colnames(sub_obj), cluster = as.character(Idents(sub_obj)))
meta <- merge(meta, ct_pred[, c("barcode", "celltypist_L3")], by = "barcode")

cat("\n============================================================\n")
cat("=== 各簇CellTypist L3(论文原始71分类)标签分布(前8) ===\n")
for (cl in target_clusters) {
  sub <- meta[meta$cluster == cl, ]
  dist <- round(100 * sort(table(sub$celltypist_L3), decreasing = TRUE) / nrow(sub), 1)
  cat("\n簇", cl, "(n=", nrow(sub), "):\n")
  print(head(dist, 8))
}

## marker DotPlot验证
markers <- c("XCR1", "CLEC9A", "BATF3",           # cDC1
             "CD1C", "CLEC10A", "FCER1A",         # cDC2
             "CLEC4C", "LILRA4", "IL3RA", "TCF4", # pDC
             "CD14", "LYZ", "S100A8", "FCGR3A")   # monocyte对照

markers_present <- intersect(markers, rownames(sub_obj))
dp <- DotPlot(sub_obj, features = markers_present, group.by = "RNA_snn_res.0.05")
write.csv(dp$data, file.path(PROJECT_ROOT, "rerun/07_fine_annotation/results/T_cluster_8_10_11_12_DC_dotplot.csv"), row.names = FALSE)

cat("\n============================================================\n")
cat("=== 各簇marker表达比例(pct.exp%) ===\n")
wide <- reshape(dp$data[, c("id", "features.plot", "pct.exp")], idvar = "id", timevar = "features.plot", direction = "wide")
colnames(wide) <- gsub("^pct\\.exp\\.", "", colnames(wide))
print(wide, row.names = FALSE)

cat("\n全部完成，总用时:", format(Sys.time() - t0), "\n")
