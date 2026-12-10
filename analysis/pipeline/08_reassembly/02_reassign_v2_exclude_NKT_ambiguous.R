# 阶段7 v2：撤销T_cell桶簇1和NK_cell桶簇6的整簇reassign(2026-08-20，用户指出CellTypist
# 多数票判定存在"细胞毒性CD8T/gdT/NKT与NK marker重叠"的漏洞，marker验证(03_verify_NKT_ambiguity.R)
# 证实这两个簇CD3D/E/G+TRBC1/2和NK/细胞毒性marker同时中高比例表达，是真实的混合/中间态群体，
# 不应该被CellTypist多数票强行二选一)。
#
# 其余7个簇(T桶8/10/11/12->Monocyte，NK桶0/3/5->T cell)经marker独立验证(CD3高、NK marker低，
# 或反之)支持原reassign方案，予以保留。
#
# 处理：T_cell桶簇1、NK_cell桶簇6，Cell_Type_L1保持原桶不变，Sub_cell_type标记为
# "Ambiguous_NKT_pending_subcluster"，留待后续对这两个簇单独做更高分辨率子聚类+marker细分
# (真NK / 细胞毒性CD8T-gdT / 真NKT三分)，不在本次归入任何一方。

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

# 撤销reassign、改为待定的簇
pending_clusters <- list(
  T_cell  = c("1"),
  NK_cell = c("6")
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

  is_pending <- merged$cluster %in% pending_clusters[[src$bucket]]

  merged$Sub_cell_type <- ifelse(is_pending, "Ambiguous_NKT_pending_subcluster", merged$celltypist_majority_L2)
  merged$Cell_Type_L1_new <- ifelse(
    is_pending,
    lineage_target_map[src$bucket],  # 待定簇：保留原桶，不reassign
    ifelse(merged$cross_lineage_contamination,
           unname(lineage_target_map[merged$celltypist_L2_lineage]),
           lineage_target_map[src$bucket])
  )
  cell_updates[[src$bucket]] <- merged[, c("barcode", "bucket", "cluster", "Sub_cell_type", "Cell_Type_L1_new", "cross_lineage_contamination")]
  cat(src$bucket, "处理完成，细胞数:", nrow(merged), "，跨谱系改判:", sum(merged$cross_lineage_contamination & !is_pending),
      "，待定(撤销reassign):", sum(is_pending), "\n")
}

all_updates <- do.call(rbind, cell_updates)
cat("\n合计带精细标签的细胞数:", nrow(all_updates), "\n")
write.csv(all_updates, file.path(PROJECT_ROOT, "rerun/08_reassembly/results/per_cell_reassign_table_v2.csv"), row.names = FALSE)

cat("\n读取阶段3粗注释对象(全体630,979细胞)...\n")
obj <- readRDS(file.path(PROJECT_ROOT, "rerun/04_coarse_annotation/results/coarse_annotated.rds"))
cat("读取完成，用时:", format(Sys.time() - t0), "\n")

obj$Cell_Type_L1_before_reassign <- obj$Cell_Type_L1
obj$Sub_cell_type <- NA_character_

idx <- match(rownames(obj@meta.data), all_updates$barcode)
has_update <- !is.na(idx)
obj$Cell_Type_L1[has_update] <- all_updates$Cell_Type_L1_new[idx[has_update]]
obj$Sub_cell_type[has_update] <- all_updates$Sub_cell_type[idx[has_update]]

cat("\n=== reassign前后Cell_Type_L1对照(v2，撤销簇1/簇6后) ===\n")
print(table(obj$Cell_Type_L1_before_reassign, obj$Cell_Type_L1, useNA = "ifany"))

cat("\n=== 最终Cell_Type_L1分布(v2) ===\n")
print(table(obj$Cell_Type_L1))

cat("\n=== 待定(Ambiguous_NKT_pending_subcluster)细胞数 ===\n")
print(table(obj$Cell_Type_L1[obj$Sub_cell_type == "Ambiguous_NKT_pending_subcluster" & !is.na(obj$Sub_cell_type)]))

out_path <- file.path(PROJECT_ROOT, "rerun/08_reassembly/results/final_annotated_obj.rds")
saveRDS(obj, out_path)
cat("\n已覆盖保存(v2):", out_path, "\n")

write.csv(as.data.frame(table(obj$Cell_Type_L1, obj$Sub_cell_type, useNA = "ifany")),
          file.path(PROJECT_ROOT, "rerun/08_reassembly/results/final_Cell_Type_L1_Sub_cell_type_counts.csv"), row.names = FALSE)

cat("\n全部完成，总用时:", format(Sys.time() - t0), "\n")
