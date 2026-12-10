# 阶段7 v6：标记4个小类内部的doublet/污染子簇为Unclassified_technical(2026-08-21)。
# 依据：rerun/07_fine_annotation/scripts/10_small_lineage_heterogeneity_check.R的marker
# 核查结果，同参数(seed=42, resolution=0.3)重新聚类以获取逐细胞barcode。
#
# 标记规则：
# - pDC: 簇1(367,CD3D 43%+CD3E 62%)/簇3(308,CD14 60%)/簇9(69,PPBP/PF4升高) -> Unclassified_technical
# - Platelet: 簇3(317,CD3D 63%+CD3E 73%,血小板-T doublet) -> Unclassified_technical
# - Progenitor_cell: 簇4(154,CD3D 34%+CD3E 52%)/簇5(31,KLRD1 94%+NKG7 100%+CD3D/E>45%)/
#   簇6(28,CD14 61%) -> Unclassified_technical
# - RBC_Erythroid: 簇0(431,CD3D 61%+CD3E 86%)/簇3(82,CD3D 29%+NKG7 100%)/
#   簇4(48,CD3D/E各52%+KLRD1 48%+NKG7 79%) -> Unclassified_technical

# 数据根目录（原始工作区，含 rds 与 results/）由环境变量 AGENCRNA_ROOT 指定，见 configs/paths.example.env
PROJECT_ROOT <- Sys.getenv("AGENCRNA_ROOT")
if (!nzchar(PROJECT_ROOT)) stop("请先设置环境变量 AGENCRNA_ROOT")

library(Seurat)
library(harmony)
library(dplyr)

set.seed(42)
options(future.globals.maxSize = 4 * 1024^3)
t0 <- Sys.time()

lineages <- list(
  list(tag = "pDC", path = file.path(PROJECT_ROOT, "rerun/05_lineage_subsetting/results/subset_pDC.rds"),
       flag_clusters = c("1", "3", "9")),
  list(tag = "Platelet", path = file.path(PROJECT_ROOT, "rerun/05_lineage_subsetting/results/subset_Platelet.rds"),
       flag_clusters = c("3")),
  list(tag = "Progenitor_cell", path = file.path(PROJECT_ROOT, "rerun/05_lineage_subsetting/results/subset_Progenitor_cell.rds"),
       flag_clusters = c("4", "5", "6")),
  list(tag = "RBC_Erythroid", path = file.path(PROJECT_ROOT, "rerun/05_lineage_subsetting/results/subset_RBC_Erythroid.rds"),
       flag_clusters = c("0", "3", "4"))
)

flag_barcodes <- c()
for (lin in lineages) {
  obj <- readRDS(lin$path)
  obj <- FindVariableFeatures(obj, selection.method = "vst", nfeatures = 2000, verbose = FALSE)
  obj <- ScaleData(obj, features = VariableFeatures(obj), verbose = FALSE)
  obj <- RunPCA(obj, features = VariableFeatures(obj), npcs = min(30, ncol(obj) - 1), verbose = FALSE)
  obj <- RunHarmony(obj, group.by.vars = "batch", theta = 0, dims.use = 1:min(30, ncol(obj) - 1), verbose = FALSE)
  obj <- FindNeighbors(obj, reduction = "harmony", dims = 1:min(30, ncol(obj) - 1), k.param = min(30, floor(ncol(obj)/10)), verbose = FALSE)
  obj <- FindClusters(obj, resolution = 0.3, algorithm = 1, verbose = FALSE)

  cl_ids <- as.character(Idents(obj))
  is_flag <- cl_ids %in% lin$flag_clusters
  cat(lin$tag, ": 标记为doublet的细胞数:", sum(is_flag), "/", ncol(obj), "\n")
  flag_barcodes <- c(flag_barcodes, colnames(obj)[is_flag])
  rm(obj); gc()
}

cat("\n合计标记细胞数:", length(flag_barcodes), "(预期1,835)\n")

cat("\n读取阶段7 v5最终注释对象...\n")
final_obj <- readRDS(file.path(PROJECT_ROOT, "rerun/08_reassembly/results/final_annotated_obj.rds"))
cat("读取完成，用时:", format(Sys.time() - t0), "\n")

idx <- rownames(final_obj@meta.data) %in% flag_barcodes
cat("匹配到的细胞数:", sum(idx), "\n")
cat("改判前这些细胞的Cell_Type_L1分布:\n")
print(table(final_obj$Cell_Type_L1[idx]))

final_obj$Cell_Type_L1[idx] <- "Unclassified_technical"
final_obj$Sub_cell_type[idx] <- "Doublet_multilineage_marker_coexpression"

cat("\n=== 最终Cell_Type_L1分布(v6) ===\n")
print(table(final_obj$Cell_Type_L1))

out_path <- file.path(PROJECT_ROOT, "rerun/08_reassembly/results/final_annotated_obj.rds")
saveRDS(final_obj, out_path)
cat("\n已覆盖保存(v6):", out_path, "\n")

write.csv(as.data.frame(table(final_obj$Cell_Type_L1, final_obj$Sub_cell_type, useNA = "ifany")),
          file.path(PROJECT_ROOT, "rerun/08_reassembly/results/final_Cell_Type_L1_Sub_cell_type_counts.csv"), row.names = FALSE)

cat("\n全部完成，总用时:", format(Sys.time() - t0), "\n")
