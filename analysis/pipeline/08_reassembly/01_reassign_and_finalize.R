# 阶段7：合并回总表 + 执行阶段6确定的reassign方案。
#
# 依据：rerun/07_fine_annotation/results/all_lineages_L2_primary_final.csv（每个精细簇的
# CellTypist L2众数标签+是否跨谱系污染的判定，2026-08-20与用户确认标准并批准执行）。
#
# 处理规则：
# - T_cell桶 簇1(60,848细胞) -> 改判NK cell（CellTypist L2众数=CD56dim NK cell）
# - T_cell桶 簇8/10/11/12(合计22,065细胞) -> 改判Monocyte（CellTypist L2众数=CD14 monocyte）
# - NK_cell桶 簇0/3/5/6(合计38,320细胞) -> 改判T cell（CellTypist L2众数=Naive/Memory CD4 T cell）
# - 其余簇（T/Monocyte/NK/B四个大类里CellTypist L2众数谱系与原桶一致的）：Cell_Type_L1不变，
#   Sub_cell_type记为该簇的CellTypist L2众数标签（阶段6精细注释）
# - pDC/Platelet/Progenitor cell/RBC/Erythroid（未做精细聚类的小类）：Cell_Type_L1不变，
#   Sub_cell_type留空(未细分)

# 数据根目录（原始工作区，含 rds 与 results/）由环境变量 AGENCRNA_ROOT 指定，见 configs/paths.example.env
PROJECT_ROOT <- Sys.getenv("AGENCRNA_ROOT")
if (!nzchar(PROJECT_ROOT)) stop("请先设置环境变量 AGENCRNA_ROOT")

library(Seurat)
library(dplyr)

t0 <- Sys.time()

vote_table <- read.csv(file.path(PROJECT_ROOT, "rerun/07_fine_annotation/results/all_lineages_L2_primary_final.csv"))
vote_table$cluster <- as.character(vote_table$cluster)

lineage_target_map <- c(
  "T_cell" = "T cell", "NK_cell" = "NK cell", "B_cell" = "B cell", "Monocyte" = "Monocyte"
)

fine_sources <- list(
  list(bucket = "T_cell",   path = file.path(PROJECT_ROOT, "rerun/06_fine_clustering/results/T_cell/T_cell_clustered.rds"), res_col = "RNA_snn_res.0.05"),
  list(bucket = "Monocyte", path = file.path(PROJECT_ROOT, "rerun/06_fine_clustering/results/Monocyte/Monocyte_clustered.rds"), res_col = "RNA_snn_res.0.02"),
  list(bucket = "NK_cell",  path = file.path(PROJECT_ROOT, "rerun/02_clisi_theta_select/results/fine_clustering/NK_cell/NK_cell_clustered.rds"), res_col = "RNA_snn_res.0.05"),
  list(bucket = "B_cell",   path = file.path(PROJECT_ROOT, "rerun/02_clisi_theta_select/results/fine_clustering/B_cell/B_cell_clustered.rds"), res_col = "RNA_snn_res.0.05")
)

cell_updates <- list()
for (src in fine_sources) {
  cat("读取", src$bucket, "精细聚类meta...\n")
  obj <- readRDS(src$path)
  cluster_meta <- data.frame(
    barcode = rownames(obj@meta.data),
    cluster = as.character(obj@meta.data[[src$res_col]]),
    bucket = src$bucket
  )
  rm(obj); gc()

  merged <- merge(cluster_meta, vote_table[vote_table$lineage == src$bucket,
                                             c("cluster", "celltypist_majority_L2", "celltypist_L2_lineage", "cross_lineage_contamination")],
                   by = "cluster")

  merged$Sub_cell_type <- merged$celltypist_majority_L2
  merged$Cell_Type_L1_new <- ifelse(
    merged$cross_lineage_contamination,
    unname(lineage_target_map[merged$celltypist_L2_lineage]),
    lineage_target_map[src$bucket]
  )
  cell_updates[[src$bucket]] <- merged[, c("barcode", "bucket", "cluster", "Sub_cell_type", "Cell_Type_L1_new", "cross_lineage_contamination")]
  cat(src$bucket, "处理完成，细胞数:", nrow(merged), "，跨谱系改判:", sum(merged$cross_lineage_contamination), "\n")
}

all_updates <- do.call(rbind, cell_updates)
cat("\n合计带精细标签的细胞数:", nrow(all_updates), "\n")
write.csv(all_updates, file.path(PROJECT_ROOT, "rerun/08_reassembly/results/per_cell_reassign_table.csv"), row.names = FALSE)

cat("\n读取阶段3粗注释对象(全体630,979细胞)...\n")
obj <- readRDS(file.path(PROJECT_ROOT, "rerun/04_coarse_annotation/results/coarse_annotated.rds"))
cat("读取完成，用时:", format(Sys.time() - t0), "\n")

obj$Cell_Type_L1_before_reassign <- obj$Cell_Type_L1
obj$Sub_cell_type <- NA_character_

idx <- match(rownames(obj@meta.data), all_updates$barcode)
has_update <- !is.na(idx)
obj$Cell_Type_L1[has_update] <- all_updates$Cell_Type_L1_new[idx[has_update]]
obj$Sub_cell_type[has_update] <- all_updates$Sub_cell_type[idx[has_update]]

cat("\n=== reassign前后Cell_Type_L1对照 ===\n")
print(table(obj$Cell_Type_L1_before_reassign, obj$Cell_Type_L1, useNA = "ifany"))

cat("\n=== 最终Cell_Type_L1分布 ===\n")
print(table(obj$Cell_Type_L1))

cat("\n=== 精细注释覆盖情况(Sub_cell_type非空的细胞数，按最终Cell_Type_L1分组) ===\n")
print(table(obj$Cell_Type_L1, is.na(obj$Sub_cell_type)))

out_path <- file.path(PROJECT_ROOT, "rerun/08_reassembly/results/final_annotated_obj.rds")
saveRDS(obj, out_path)
cat("\n已保存:", out_path, "\n")

write.csv(as.data.frame(table(obj$Cell_Type_L1, obj$Sub_cell_type, useNA = "ifany")),
          file.path(PROJECT_ROOT, "rerun/08_reassembly/results/final_Cell_Type_L1_Sub_cell_type_counts.csv"), row.names = FALSE)

cat("\n全部完成，总用时:", format(Sys.time() - t0), "\n")
