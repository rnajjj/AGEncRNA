# Step 2: for the two Pending_subcluster_review clusters (T bucket cluster 1 = 60,848 cells, NK bucket cluster 6 = 1,867 cells), run
# higher-resolution sub-clustering + a TEMRA/cytotoxic CD8 verification marker panel (expert suggestion).
# markers: CD3D/E (T identity) + CD8A/CD8B/CD4 (lineage) + B3GAT1 (CD57)/KLRG1 (terminal differentiation/senescence) +
#         GZMK (early effector) + GZMB/PRF1 (late, strongly cytotoxic) + FCGR3A (CD16) + NCAM1/KLRD1/NKG7/GNLY (NK controls)

# Data root (original workspace with the rds files and results/) is set by the AGENCRNA_ROOT environment variable; see configs/paths.example.env
PROJECT_ROOT <- Sys.getenv("AGENCRNA_ROOT")
if (!nzchar(PROJECT_ROOT)) stop("Please set the AGENCRNA_ROOT environment variable first")

library(Seurat)
library(dplyr)

t0 <- Sys.time()
set.seed(42)

markers <- c("CD3D", "CD3E", "CD8A", "CD8B", "CD4",
             "B3GAT1", "KLRG1", "GZMK", "GZMB", "PRF1", "FCGR3A",
             "NCAM1", "KLRD1", "NKG7", "GNLY")

out_dir <- file.path(PROJECT_ROOT, "rerun/07_fine_annotation/results")

## ---- T bucket cluster 1 ----
cat("============================================================\n")
cat("T bucket cluster 1 (60,848 cells) sub-clustering + marker verification\n")
t_obj <- readRDS(file.path(PROJECT_ROOT, "rerun/06_fine_clustering/results/T_cell/T_cell_clustered.rds"))
Idents(t_obj) <- "RNA_snn_res.0.05"
t_sub <- subset(t_obj, idents = "1")
cat("Subset cell count:", ncol(t_sub), "\n")
rm(t_obj); gc()

t_sub <- FindNeighbors(t_sub, reduction = "harmony", dims = 1:30, k.param = 50)
t_sub <- FindClusters(t_sub, resolution = 0.3, algorithm = 1)
cat("Number of sub-clusters:", length(unique(Idents(t_sub))), "\n")
print(table(Idents(t_sub)))

markers_present <- intersect(markers, rownames(t_sub))
dp_t <- DotPlot(t_sub, features = markers_present)
write.csv(dp_t$data, file.path(out_dir, "T_cluster1_TEMRA_subcluster_dotplot.csv"), row.names = FALSE)
cat("\n--- T bucket cluster 1 sub-cluster marker expression proportion (pct.exp%) ---\n")
wide_t <- reshape(dp_t$data[, c("id", "features.plot", "pct.exp")], idvar = "id", timevar = "features.plot", direction = "wide")
colnames(wide_t) <- gsub("^pct\\.exp\\.", "", colnames(wide_t))
print(wide_t, row.names = FALSE)

saveRDS(t_sub, file.path(out_dir, "T_cluster1_subclustered.rds"))
rm(t_sub); gc()

## ---- NK bucket cluster 6 ----
cat("\n============================================================\n")
cat("NK bucket cluster 6 (1,867 cells) sub-clustering + marker verification\n")
nk_obj <- readRDS(file.path(PROJECT_ROOT, "rerun/02_clisi_theta_select/results/fine_clustering/NK_cell/NK_cell_clustered.rds"))
Idents(nk_obj) <- "RNA_snn_res.0.05"
nk_sub <- subset(nk_obj, idents = "6")
cat("Subset cell count:", ncol(nk_sub), "\n")
rm(nk_obj); gc()

nk_sub <- FindNeighbors(nk_sub, reduction = "harmony", dims = 1:30, k.param = 30)
nk_sub <- FindClusters(nk_sub, resolution = 0.3, algorithm = 1)
cat("Number of sub-clusters:", length(unique(Idents(nk_sub))), "\n")
print(table(Idents(nk_sub)))

markers_present <- intersect(markers, rownames(nk_sub))
dp_nk <- DotPlot(nk_sub, features = markers_present)
write.csv(dp_nk$data, file.path(out_dir, "NK_cluster6_TEMRA_subcluster_dotplot.csv"), row.names = FALSE)
cat("\n--- NK bucket cluster 6 sub-cluster marker expression proportion (pct.exp%) ---\n")
wide_nk <- reshape(dp_nk$data[, c("id", "features.plot", "pct.exp")], idvar = "id", timevar = "features.plot", direction = "wide")
colnames(wide_nk) <- gsub("^pct\\.exp\\.", "", colnames(wide_nk))
print(wide_nk, row.names = FALSE)

saveRDS(nk_sub, file.path(out_dir, "NK_cluster6_subclustered.rds"))

cat("\nAll done, total elapsed:", format(Sys.time() - t0), "\n")
