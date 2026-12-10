# 第四步(下)：对pDC/Platelet/Progenitor cell/RBC-Erythroid四个小类做严格的内部异质性/
# 污染核查(用户要求标准要严格，不能让审稿人挑出问题)。这四类之前从未做过精细聚类，
# 直接用全套跨谱系marker面板核查是否存在被掩盖的污染/异质亚群。
#
# 方法：对每个小类子集，单独跑一次标准聚类流程(FindVariableFeatures->ScaleData->RunPCA->
# RunHarmony theta=0->FindNeighbors->FindClusters->DotPlot跨谱系marker)，不复用全局embedding，
# 因为全局embedding是为区分大类优化的，不一定能分辨小类内部的细微异质性。

# 数据根目录（原始工作区，含 rds 与 results/）由环境变量 AGENCRNA_ROOT 指定，见 configs/paths.example.env
PROJECT_ROOT <- Sys.getenv("AGENCRNA_ROOT")
if (!nzchar(PROJECT_ROOT)) stop("请先设置环境变量 AGENCRNA_ROOT")

library(Seurat)
library(harmony)
library(dplyr)

set.seed(42)
options(future.globals.maxSize = 4 * 1024^3)

t0 <- Sys.time()

marker_panel <- c(
  # own core markers
  "CLEC4C", "LILRA4", "IL3RA", "TCF4",     # pDC
  "PPBP", "PF4", "ITGA2B",                  # Platelet
  "CD34", "KIT",                            # Progenitor
  "HBB", "HBM",                             # RBC/Erythroid
  # cross-lineage contamination check
  "CD3D", "CD3E",                           # T
  "MS4A1", "CD79A",                         # B
  "KLRD1", "NKG7",                          # NK
  "CD14", "FCGR3A",                         # Monocyte
  "CD1C", "CLEC9A"                          # cDC
)

lineages <- list(
  list(tag = "pDC", path = file.path(PROJECT_ROOT, "rerun/05_lineage_subsetting/results/subset_pDC.rds")),
  list(tag = "Platelet", path = file.path(PROJECT_ROOT, "rerun/05_lineage_subsetting/results/subset_Platelet.rds")),
  list(tag = "Progenitor_cell", path = file.path(PROJECT_ROOT, "rerun/05_lineage_subsetting/results/subset_Progenitor_cell.rds")),
  list(tag = "RBC_Erythroid", path = file.path(PROJECT_ROOT, "rerun/05_lineage_subsetting/results/subset_RBC_Erythroid.rds"))
)

out_dir <- file.path(PROJECT_ROOT, "rerun/07_fine_annotation/results")
all_results <- list()

for (lin in lineages) {
  cat("============================================================\n")
  cat("小类:", lin$tag, "\n")
  t1 <- Sys.time()
  obj <- readRDS(lin$path)
  cat("细胞数:", ncol(obj), "\n")

  obj <- FindVariableFeatures(obj, selection.method = "vst", nfeatures = 2000, verbose = FALSE)
  obj <- ScaleData(obj, features = VariableFeatures(obj), verbose = FALSE)
  obj <- RunPCA(obj, features = VariableFeatures(obj), npcs = min(30, ncol(obj) - 1), verbose = FALSE)
  obj <- RunHarmony(obj, group.by.vars = "batch", theta = 0, dims.use = 1:min(30, ncol(obj) - 1), verbose = FALSE)
  obj <- FindNeighbors(obj, reduction = "harmony", dims = 1:min(30, ncol(obj) - 1), k.param = min(30, floor(ncol(obj)/10)), verbose = FALSE)
  obj <- FindClusters(obj, resolution = 0.3, algorithm = 1, verbose = FALSE)
  n_clusters <- length(unique(Idents(obj)))
  cat("聚类完成，簇数:", n_clusters, "\n")
  print(table(Idents(obj)))

  markers_present <- intersect(marker_panel, rownames(obj))
  dp <- DotPlot(obj, features = markers_present)
  dp$data$lineage <- lin$tag
  write.csv(dp$data, file.path(out_dir, paste0(lin$tag, "_heterogeneity_dotplot.csv")), row.names = FALSE)
  all_results[[lin$tag]] <- dp$data

  cat("\n--- 各子簇marker表达比例(pct.exp%) ---\n")
  wide <- reshape(dp$data[, c("id", "features.plot", "pct.exp")], idvar = "id", timevar = "features.plot", direction = "wide")
  colnames(wide) <- gsub("^pct\\.exp\\.", "", colnames(wide))
  print(wide, row.names = FALSE)

  rm(obj); gc()
  cat("本小类用时:", format(Sys.time() - t1), "\n")
}

combined <- do.call(rbind, all_results)
write.csv(combined, file.path(out_dir, "small_lineages_heterogeneity_all.csv"), row.names = FALSE)

cat("\n全部完成，总用时:", format(Sys.time() - t0), "\n")
