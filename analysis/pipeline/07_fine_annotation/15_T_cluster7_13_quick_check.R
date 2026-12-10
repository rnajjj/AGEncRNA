# 快速收尾T桶簇7(gdT vs T_CD4)和簇13(NK vs Proliferating T)两个AddModuleScore小分歧。
# 数据根目录（原始工作区，含 rds 与 results/）由环境变量 AGENCRNA_ROOT 指定，见 configs/paths.example.env
PROJECT_ROOT <- Sys.getenv("AGENCRNA_ROOT")
if (!nzchar(PROJECT_ROOT)) stop("请先设置环境变量 AGENCRNA_ROOT")

library(Seurat)

t_obj <- readRDS(file.path(PROJECT_ROOT, "rerun/06_fine_clustering/results/T_cell/T_cell_clustered.rds"))
Idents(t_obj) <- "RNA_snn_res.0.05"
sub <- subset(t_obj, idents = c("7", "13"))
rm(t_obj); gc()

markers <- c("TRDC", "TRGC1", "TRGC2", "CD4", "CD8A", "MKI67", "TOP2A", "GZMB", "PRF1", "NCAM1", "KLRD1")
markers <- intersect(markers, rownames(sub))
dp <- DotPlot(sub, features = markers, group.by = "RNA_snn_res.0.05")
wide <- reshape(dp$data[, c("id", "features.plot", "pct.exp")], idvar = "id", timevar = "features.plot", direction = "wide")
colnames(wide) <- gsub("^pct\\.exp\\.", "", colnames(wide))
print(wide, row.names = FALSE)
