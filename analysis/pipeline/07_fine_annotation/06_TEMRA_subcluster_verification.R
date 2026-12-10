# 第二步：对Pending_subcluster_review的两个簇(T桶簇1=60,848细胞，NK桶簇6=1,867细胞)做
# 更高分辨率子聚类+TEMRA/细胞毒性CD8验证marker面板(专家意见)。
# marker: CD3D/E(T身份) + CD8A/CD8B/CD4(谱系) + B3GAT1(CD57)/KLRG1(终末分化/衰老) +
#         GZMK(早期效应) + GZMB/PRF1(晚期强细胞毒性) + FCGR3A(CD16) + NCAM1/KLRD1/NKG7/GNLY(NK对照)

# 数据根目录（原始工作区，含 rds 与 results/）由环境变量 AGENCRNA_ROOT 指定，见 configs/paths.example.env
PROJECT_ROOT <- Sys.getenv("AGENCRNA_ROOT")
if (!nzchar(PROJECT_ROOT)) stop("请先设置环境变量 AGENCRNA_ROOT")

library(Seurat)
library(dplyr)

t0 <- Sys.time()
set.seed(42)

markers <- c("CD3D", "CD3E", "CD8A", "CD8B", "CD4",
             "B3GAT1", "KLRG1", "GZMK", "GZMB", "PRF1", "FCGR3A",
             "NCAM1", "KLRD1", "NKG7", "GNLY")

out_dir <- file.path(PROJECT_ROOT, "rerun/07_fine_annotation/results")

## ---- T桶簇1 ----
cat("============================================================\n")
cat("T桶簇1(60,848细胞)子聚类+marker验证\n")
t_obj <- readRDS(file.path(PROJECT_ROOT, "rerun/06_fine_clustering/results/T_cell/T_cell_clustered.rds"))
Idents(t_obj) <- "RNA_snn_res.0.05"
t_sub <- subset(t_obj, idents = "1")
cat("子集细胞数:", ncol(t_sub), "\n")
rm(t_obj); gc()

t_sub <- FindNeighbors(t_sub, reduction = "harmony", dims = 1:30, k.param = 50)
t_sub <- FindClusters(t_sub, resolution = 0.3, algorithm = 1)
cat("子聚类簇数:", length(unique(Idents(t_sub))), "\n")
print(table(Idents(t_sub)))

markers_present <- intersect(markers, rownames(t_sub))
dp_t <- DotPlot(t_sub, features = markers_present)
write.csv(dp_t$data, file.path(out_dir, "T_cluster1_TEMRA_subcluster_dotplot.csv"), row.names = FALSE)
cat("\n--- T桶簇1子簇 marker表达比例(pct.exp%) ---\n")
wide_t <- reshape(dp_t$data[, c("id", "features.plot", "pct.exp")], idvar = "id", timevar = "features.plot", direction = "wide")
colnames(wide_t) <- gsub("^pct\\.exp\\.", "", colnames(wide_t))
print(wide_t, row.names = FALSE)

saveRDS(t_sub, file.path(out_dir, "T_cluster1_subclustered.rds"))
rm(t_sub); gc()

## ---- NK桶簇6 ----
cat("\n============================================================\n")
cat("NK桶簇6(1,867细胞)子聚类+marker验证\n")
nk_obj <- readRDS(file.path(PROJECT_ROOT, "rerun/02_clisi_theta_select/results/fine_clustering/NK_cell/NK_cell_clustered.rds"))
Idents(nk_obj) <- "RNA_snn_res.0.05"
nk_sub <- subset(nk_obj, idents = "6")
cat("子集细胞数:", ncol(nk_sub), "\n")
rm(nk_obj); gc()

nk_sub <- FindNeighbors(nk_sub, reduction = "harmony", dims = 1:30, k.param = 30)
nk_sub <- FindClusters(nk_sub, resolution = 0.3, algorithm = 1)
cat("子聚类簇数:", length(unique(Idents(nk_sub))), "\n")
print(table(Idents(nk_sub)))

markers_present <- intersect(markers, rownames(nk_sub))
dp_nk <- DotPlot(nk_sub, features = markers_present)
write.csv(dp_nk$data, file.path(out_dir, "NK_cluster6_TEMRA_subcluster_dotplot.csv"), row.names = FALSE)
cat("\n--- NK桶簇6子簇 marker表达比例(pct.exp%) ---\n")
wide_nk <- reshape(dp_nk$data[, c("id", "features.plot", "pct.exp")], idvar = "id", timevar = "features.plot", direction = "wide")
colnames(wide_nk) <- gsub("^pct\\.exp\\.", "", colnames(wide_nk))
print(wide_nk, row.names = FALSE)

saveRDS(nk_sub, file.path(out_dir, "NK_cluster6_subclustered.rds"))

cat("\n全部完成，总用时:", format(Sys.time() - t0), "\n")
