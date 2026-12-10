# 阶段7 v5：把T桶簇8/10/11/12(22,065细胞，之前v1-v4误判为Monocyte)改判为Unclassified_technical。
# 依据(2026-08-21)：QC核查显示这批细胞nCount_RNA中位数756(正常T桶簇1759的43%)、
# nFeature_RNA中位数310(正常簇825的38%)、percent.mt中位数=0(簇8/11/12=100%细胞percent.mt
# 精确为0，簇10=30.9%)，与项目早期(2026-08-10~08-14)已排查并由师兄决定"保留不剔除、不再
# 追查根因"的CellRanger处理流程异常样本(109个样本中28个percent.mt异常)特征吻合。
# CellTypist L3显示Erythrocyte为主(63-77%)、marker DotPlot显示cDC/pDC/monocyte核心marker
# 均接近0%，综合判断为技术性低质量细胞，无法确信归入任何具体细胞类型。

# 数据根目录（原始工作区，含 rds 与 results/）由环境变量 AGENCRNA_ROOT 指定，见 configs/paths.example.env
PROJECT_ROOT <- Sys.getenv("AGENCRNA_ROOT")
if (!nzchar(PROJECT_ROOT)) stop("请先设置环境变量 AGENCRNA_ROOT")

library(Seurat)

t0 <- Sys.time()

t_obj <- readRDS(file.path(PROJECT_ROOT, "rerun/06_fine_clustering/results/T_cell/T_cell_clustered.rds"))
target_barcodes <- colnames(t_obj)[t_obj$RNA_snn_res.0.05 %in% c("8", "10", "11", "12")]
cat("待改判细胞数:", length(target_barcodes), "(应为22,065)\n")
rm(t_obj); gc()

cat("\n读取阶段7 v4最终注释对象...\n")
obj <- readRDS(file.path(PROJECT_ROOT, "rerun/08_reassembly/results/final_annotated_obj.rds"))
cat("读取完成，用时:", format(Sys.time() - t0), "\n")

idx <- rownames(obj@meta.data) %in% target_barcodes
cat("匹配到的细胞数:", sum(idx), "\n")
cat("改判前这些细胞的Cell_Type_L1分布:\n")
print(table(obj$Cell_Type_L1[idx]))

obj$Cell_Type_L1[idx] <- "Unclassified_technical"
obj$Sub_cell_type[idx] <- "Low_quality_percent.mt_anomaly_batch"

cat("\n=== 最终Cell_Type_L1分布(v5) ===\n")
print(table(obj$Cell_Type_L1))

out_path <- file.path(PROJECT_ROOT, "rerun/08_reassembly/results/final_annotated_obj.rds")
saveRDS(obj, out_path)
cat("\n已覆盖保存(v5):", out_path, "\n")

write.csv(as.data.frame(table(obj$Cell_Type_L1, obj$Sub_cell_type, useNA = "ifany")),
          file.path(PROJECT_ROOT, "rerun/08_reassembly/results/final_Cell_Type_L1_Sub_cell_type_counts.csv"), row.names = FALSE)

cat("\n全部完成，总用时:", format(Sys.time() - t0), "\n")
