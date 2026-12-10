# 数据根目录（原始工作区，含 rds 与 results/）由环境变量 AGENCRNA_ROOT 指定，见 configs/paths.example.env
PROJECT_ROOT <- Sys.getenv("AGENCRNA_ROOT")
if (!nzchar(PROJECT_ROOT)) stop("请先设置环境变量 AGENCRNA_ROOT")

library(dplyr)
library(tidyr)

df <- read.csv(file.path(PROJECT_ROOT, "rerun/07_fine_annotation/results/small_lineages_heterogeneity_all.csv"))

own_markers <- list(
  pDC = c("CLEC4C", "LILRA4", "TCF4"),
  Platelet = c("PPBP", "PF4", "ITGA2B"),
  Progenitor_cell = c("CD34", "KIT"),
  RBC_Erythroid = c("HBB", "HBM")
)
contam_markers <- c("CD3D", "CD3E", "MS4A1", "CD79A", "KLRD1", "NKG7", "CD14", "FCGR3A", "CD1C", "CLEC9A")

# 需要cluster size；从dotplot本身拿不到，用pct.exp反推不了，改为读取原rds meta统计
EOF_placeholder <- TRUE
