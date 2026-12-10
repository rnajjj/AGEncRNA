# 补充：重新跑一次同样的小类聚类(参数、种子跟10号脚本完全一致，得到相同的簇划分)，
# 这次把每个子簇的细胞数也存下来，供解读污染信号的实际影响权重用。

# 数据根目录（原始工作区，含 rds 与 results/）由环境变量 AGENCRNA_ROOT 指定，见 configs/paths.example.env
PROJECT_ROOT <- Sys.getenv("AGENCRNA_ROOT")
if (!nzchar(PROJECT_ROOT)) stop("请先设置环境变量 AGENCRNA_ROOT")

library(Seurat)
library(harmony)
library(dplyr)

set.seed(42)
options(future.globals.maxSize = 4 * 1024^3)

lineages <- list(
  list(tag = "pDC", path = file.path(PROJECT_ROOT, "rerun/05_lineage_subsetting/results/subset_pDC.rds")),
  list(tag = "Platelet", path = file.path(PROJECT_ROOT, "rerun/05_lineage_subsetting/results/subset_Platelet.rds")),
  list(tag = "Progenitor_cell", path = file.path(PROJECT_ROOT, "rerun/05_lineage_subsetting/results/subset_Progenitor_cell.rds")),
  list(tag = "RBC_Erythroid", path = file.path(PROJECT_ROOT, "rerun/05_lineage_subsetting/results/subset_RBC_Erythroid.rds"))
)

all_sizes <- list()
for (lin in lineages) {
  obj <- readRDS(lin$path)
  obj <- FindVariableFeatures(obj, selection.method = "vst", nfeatures = 2000, verbose = FALSE)
  obj <- ScaleData(obj, features = VariableFeatures(obj), verbose = FALSE)
  obj <- RunPCA(obj, features = VariableFeatures(obj), npcs = min(30, ncol(obj) - 1), verbose = FALSE)
  obj <- RunHarmony(obj, group.by.vars = "batch", theta = 0, dims.use = 1:min(30, ncol(obj) - 1), verbose = FALSE)
  obj <- FindNeighbors(obj, reduction = "harmony", dims = 1:min(30, ncol(obj) - 1), k.param = min(30, floor(ncol(obj)/10)), verbose = FALSE)
  obj <- FindClusters(obj, resolution = 0.3, algorithm = 1, verbose = FALSE)
  sizes <- as.data.frame(table(Idents(obj)))
  colnames(sizes) <- c("id", "n_cells")
  sizes$lineage <- lin$tag
  all_sizes[[lin$tag]] <- sizes
  cat(lin$tag, ":\n")
  print(sizes)
}

combined <- do.call(rbind, all_sizes)
write.csv(combined, file.path(PROJECT_ROOT, "rerun/07_fine_annotation/results/small_lineage_cluster_sizes.csv"), row.names = FALSE)
cat("done\n")
