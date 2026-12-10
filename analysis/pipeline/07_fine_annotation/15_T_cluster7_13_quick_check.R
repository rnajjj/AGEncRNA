# Quickly wrap up the two small AddModuleScore discrepancies: T bucket cluster 7 (gdT vs T_CD4) and cluster 13 (NK vs Proliferating T).
# Data root (original workspace with the rds files and results/) is set by the AGENCRNA_ROOT environment variable; see configs/paths.example.env
PROJECT_ROOT <- Sys.getenv("AGENCRNA_ROOT")
if (!nzchar(PROJECT_ROOT)) stop("Please set the AGENCRNA_ROOT environment variable first")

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
