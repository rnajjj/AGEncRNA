# 阶段7 v4：应用T桶簇1(9子簇)和NK桶簇6(5子簇)的TEMRA/细胞毒性CD8验证结果(2026-08-20)。
# 依据：rerun/07_fine_annotation/scripts/06_TEMRA_subcluster_verification.R的marker证据
# (CD3D/E, CD8A/B, CD4, KLRG1, GZMK, GZMB/PRF1, FCGR3A/KLRD1/NKG7/GNLY)，已与用户确认执行。

# 数据根目录（原始工作区，含 rds 与 results/）由环境变量 AGENCRNA_ROOT 指定，见 configs/paths.example.env
PROJECT_ROOT <- Sys.getenv("AGENCRNA_ROOT")
if (!nzchar(PROJECT_ROOT)) stop("请先设置环境变量 AGENCRNA_ROOT")

library(Seurat)
library(dplyr)

t0 <- Sys.time()

## ---- T桶簇1的9个子簇 ----
t_sub <- readRDS(file.path(PROJECT_ROOT, "rerun/07_fine_annotation/results/T_cluster1_subclustered.rds"))
t_meta <- data.frame(barcode = colnames(t_sub), subcluster = as.character(t_sub$seurat_clusters))
rm(t_sub); gc()

t_L1_map <- c("0" = "NK cell", "1" = "NK cell", "2" = "T cell", "3" = "T cell",
              "4" = "T cell", "5" = "T cell", "6" = "T cell", "7" = "T cell", "8" = "T cell")
t_sub_map <- c(
  "0" = "CD56dim NK cell",
  "1" = "CD56dim NK cell (FCGR3A+KLRD1+)",
  "2" = "Cytotoxic CD8 T (TEMRA-like)",
  "3" = "Cytotoxic gdT/DN T",
  "4" = "Cytotoxic CD8 T",
  "5" = "Low_confidence_pending_review",
  "6" = "Low_confidence_NK_leaning_pending_review",
  "7" = "Cytotoxic DN T/gdT",
  "8" = "Mixed_CD4CD8_cytotoxic_pending_review"
)
t_meta$Cell_Type_L1_new <- unname(t_L1_map[t_meta$subcluster])
t_meta$Sub_cell_type_new <- unname(t_sub_map[t_meta$subcluster])
cat("T桶簇1(60,848细胞)改判统计:\n")
print(table(t_meta$Cell_Type_L1_new))

## ---- NK桶簇6的5个子簇：全部归入T cell ----
nk_sub <- readRDS(file.path(PROJECT_ROOT, "rerun/07_fine_annotation/results/NK_cluster6_subclustered.rds"))
nk_meta <- data.frame(barcode = colnames(nk_sub), subcluster = as.character(nk_sub$seurat_clusters))
rm(nk_sub); gc()

nk_sub_map <- c(
  "0" = "Memory CD4 T cell",
  "1" = "Naive CD4 T cell",
  "2" = "Naive CD8 T cell",
  "3" = "GZMK+ effector memory CD8 T",
  "4" = "Cytotoxic CD8 T (TEMRA-like)"
)
nk_meta$Cell_Type_L1_new <- "T cell"
nk_meta$Sub_cell_type_new <- unname(nk_sub_map[nk_meta$subcluster])
cat("\nNK桶簇6(1,867细胞)改判统计: 全部->T cell\n")
print(table(nk_meta$Sub_cell_type_new))

all_updates <- rbind(t_meta[, c("barcode", "Cell_Type_L1_new", "Sub_cell_type_new")],
                      nk_meta[, c("barcode", "Cell_Type_L1_new", "Sub_cell_type_new")])
write.csv(all_updates, file.path(PROJECT_ROOT, "rerun/08_reassembly/results/TEMRA_reassign_table.csv"), row.names = FALSE)

## ---- 应用到v3最终对象 ----
cat("\n读取阶段7 v3最终注释对象...\n")
obj <- readRDS(file.path(PROJECT_ROOT, "rerun/08_reassembly/results/final_annotated_obj.rds"))
cat("读取完成，用时:", format(Sys.time() - t0), "，细胞数:", ncol(obj), "\n")

idx <- match(rownames(obj@meta.data), all_updates$barcode)
has_update <- !is.na(idx)
cat("匹配到待更新的细胞数:", sum(has_update), "(应为62,715 = 60,848+1,867)\n")

obj$Cell_Type_L1[has_update] <- all_updates$Cell_Type_L1_new[idx[has_update]]
obj$Sub_cell_type[has_update] <- all_updates$Sub_cell_type_new[idx[has_update]]

cat("\n=== 最终Cell_Type_L1分布(v4) ===\n")
print(table(obj$Cell_Type_L1))

out_path <- file.path(PROJECT_ROOT, "rerun/08_reassembly/results/final_annotated_obj.rds")
saveRDS(obj, out_path)
cat("\n已覆盖保存(v4):", out_path, "\n")

write.csv(as.data.frame(table(obj$Cell_Type_L1, obj$Sub_cell_type, useNA = "ifany")),
          file.path(PROJECT_ROOT, "rerun/08_reassembly/results/final_Cell_Type_L1_Sub_cell_type_counts.csv"), row.names = FALSE)

cat("\n全部完成，总用时:", format(Sys.time() - t0), "\n")
