# Data root (original workspace with the rds files and results/) is set by the AGENCRNA_ROOT environment variable; see configs/paths.example.env
PROJECT_ROOT <- Sys.getenv("AGENCRNA_ROOT")
if (!nzchar(PROJECT_ROOT)) stop("Please set the AGENCRNA_ROOT environment variable first")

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

# Cluster size is needed; it cannot be obtained from the dotplot itself nor back-derived from pct.exp, so read the original rds meta and tabulate instead
EOF_placeholder <- TRUE
