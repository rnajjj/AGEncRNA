# 目的：验证之前基于CellTypist L2众数投票的reassign方案(T桶簇1/8/10/11/12，NK桶簇0/3/5/6)
# 是否忽略了"细胞毒性CD8 T细胞/NKT细胞"这一生物学可能性(用户2026-08-20提出的关键质疑)。
#
# 问题：GNLY/NKG7/GZMB/KLRD1等NK经典marker，跟高细胞毒性的CD8 T细胞/NKT细胞高度重叠，
# CellTypist可能把这类T细胞错判成NK。之前的reassign方案只看CellTypist多数票，没检查
# CD3D/CD3E/CD3G/TRBC1/TRBC2(T细胞身份的金标准marker，NK细胞不表达)，也把"过半"当
# 二元阈值处理，没报完整比例分布，可能把真实存在的NKT中间态强行二选一分错。
#
# 方法：
# 1. 对9个"污染"簇，取CD3D/CD3E/CD3G/TRBC1/TRBC2(T身份) + NCAM1/KLRD1/NKG7/GNLY/FCGR3A(NK/
#    细胞毒性) + CD8A(细胞毒性CD8背景)的表达比例(pct.exp)，判断簇内到底是"真NK(CD3-)"、
#    "细胞毒性CD8 T(CD3+,TRBC+)"还是"NKT样(CD3+且NK marker+)"。
# 2. 输出每个簇CellTypist L2的完整标签分布(不压缩成单一阈值)，看是"55/45混合"还是"90/10错分"。

# 数据根目录（原始工作区，含 rds 与 results/）由环境变量 AGENCRNA_ROOT 指定，见 configs/paths.example.env
PROJECT_ROOT <- Sys.getenv("AGENCRNA_ROOT")
if (!nzchar(PROJECT_ROOT)) stop("请先设置环境变量 AGENCRNA_ROOT")

library(Seurat)
library(dplyr)

t0 <- Sys.time()

t_markers  <- c("CD3D", "CD3E", "CD3G", "TRBC1", "TRBC2", "CD8A")
nk_markers <- c("NCAM1", "KLRD1", "NKG7", "GNLY", "FCGR3A", "GZMB")

targets <- list(
  list(bucket = "T_cell",  path = file.path(PROJECT_ROOT, "rerun/06_fine_clustering/results/T_cell/T_cell_clustered.rds"),
       res_col = "RNA_snn_res.0.05", clusters = c("1", "8", "10", "11", "12")),
  list(bucket = "NK_cell", path = file.path(PROJECT_ROOT, "rerun/02_clisi_theta_select/results/fine_clustering/NK_cell/NK_cell_clustered.rds"),
       res_col = "RNA_snn_res.0.05", clusters = c("0", "3", "5", "6"))
)

ct_pred <- read.csv(file.path(PROJECT_ROOT, "rerun/celltypist_test/results/celltypist_predictions_per_cell.csv"), row.names = 1)
ct_pred$barcode <- rownames(ct_pred)

out_dir <- file.path(PROJECT_ROOT, "rerun/07_fine_annotation/results")
all_dotplot <- list()
all_labeldist <- list()

for (tg in targets) {
  cat("============================================================\n")
  cat("大类:", tg$bucket, "\n")
  obj <- readRDS(tg$path)
  Idents(obj) <- tg$res_col
  obj_sub <- subset(obj, idents = tg$clusters)
  cat("子集细胞数:", ncol(obj_sub), "\n")

  # DotPlot: T marker + NK marker 联合表达比例
  markers_present <- intersect(c(t_markers, nk_markers), rownames(obj_sub))
  dp <- DotPlot(obj_sub, features = markers_present, group.by = tg$res_col)
  dp$data$bucket <- tg$bucket
  write.csv(dp$data, file.path(out_dir, paste0(tg$bucket, "_NKT_marker_dotplot.csv")), row.names = FALSE)
  all_dotplot[[tg$bucket]] <- dp$data

  cat("\n--- 各簇 T marker vs NK marker 表达比例(pct.exp%) ---\n")
  wide <- reshape(dp$data[, c("id", "features.plot", "pct.exp")],
                   idvar = "id", timevar = "features.plot", direction = "wide")
  colnames(wide) <- gsub("^pct\\.exp\\.", "", colnames(wide))
  print(wide, row.names = FALSE)

  # CellTypist L2完整标签分布(不压缩成单一阈值)，按簇分组
  barcode_cluster <- data.frame(barcode = colnames(obj_sub), cluster = as.character(obj_sub@meta.data[[tg$res_col]]))
  merged <- merge(barcode_cluster, ct_pred[, c("barcode", "celltypist_L2")], by = "barcode")
  cat("\n--- 各簇CellTypist L2标签完整分布(前5) ---\n")
  for (cl in tg$clusters) {
    sub <- merged[merged$cluster == cl, ]
    dist <- round(100 * table(sub$celltypist_L2) / nrow(sub), 1)
    dist <- sort(dist, decreasing = TRUE)
    cat("簇", cl, "(n=", nrow(sub), "):", paste(paste0(names(dist)[1:min(5,length(dist))], "=", dist[1:min(5,length(dist))], "%"), collapse=", "), "\n")
    all_labeldist[[paste(tg$bucket, cl)]] <- data.frame(bucket = tg$bucket, cluster = cl, n_cells = nrow(sub),
                                                          label = names(dist), pct = as.numeric(dist))
  }
  rm(obj, obj_sub); gc()
  cat("\n")
}

labeldist_df <- do.call(rbind, all_labeldist)
write.csv(labeldist_df, file.path(out_dir, "NKT_clusters_full_L2_distribution.csv"), row.names = FALSE)

cat("\n全部完成，总用时:", format(Sys.time() - t0), "\n")
