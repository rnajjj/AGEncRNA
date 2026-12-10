# 第五步：汇总最终注释表，加入annotation_confidence列(三级置信度体系)。

# 数据根目录（原始工作区，含 rds 与 results/）由环境变量 AGENCRNA_ROOT 指定，见 configs/paths.example.env
PROJECT_ROOT <- Sys.getenv("AGENCRNA_ROOT")
if (!nzchar(PROJECT_ROOT)) stop("请先设置环境变量 AGENCRNA_ROOT")

library(dplyr)

counts <- read.csv(file.path(PROJECT_ROOT, "rerun/08_reassembly/results/final_Cell_Type_L1_Sub_cell_type_counts.csv"))
colnames(counts) <- c("Cell_Type_L1", "Sub_cell_type", "n_cells")
counts <- counts[counts$n_cells > 0, ]

vote <- read.csv(file.path(PROJECT_ROOT, "rerun/07_fine_annotation/results/all_lineages_L2_primary_final.csv"))

# 用Sub_cell_type跟celltypist_majority_L2匹配，拿到对应的众数占比作为置信度依据
vote_lookup <- vote %>%
  group_by(celltypist_majority_L2) %>%
  summarise(max_frac = max(celltypist_majority_L2_frac))

counts <- merge(counts, vote_lookup, by.x = "Sub_cell_type", by.y = "celltypist_majority_L2", all.x = TRUE)

counts$annotation_confidence <- case_when(
  counts$Cell_Type_L1 == "Unclassified_technical" ~ "N/A(技术性/建议下游分析剔除)",
  counts$Sub_cell_type %in% c("cDC1", "cDC2", "ASDC") ~ "High(marker DotPlot独立验证:XCR1/CLEC9A/BATF3, CD1C/CLEC10A, THBD/CLEC10A)",
  grepl("TEMRA|Cytotoxic|GZMK\\+ effector", counts$Sub_cell_type) ~ "High(marker DotPlot独立验证:CD8A/B,KLRG1,GZMK,GZMB/PRF1,FCGR3A/KLRD1)",
  counts$Sub_cell_type %in% c("Naive CD8 T cell", "Naive CD4 T cell", "Memory CD4 T cell") &
    counts$Cell_Type_L1 == "T cell" ~ "High(marker DotPlot独立验证,NK桶簇0/3/5来源:CD3高NK marker低)",
  !is.na(counts$max_frac) & counts$max_frac >= 0.70 ~ paste0("High(CellTypist L2众数占比", round(counts$max_frac*100,1), "%)"),
  !is.na(counts$max_frac) & counts$max_frac >= 0.50 ~ paste0("Medium(CellTypist L2众数占比", round(counts$max_frac*100,1), "%)"),
  !is.na(counts$max_frac) ~ paste0("Medium-低(CellTypist L2众数占比", round(counts$max_frac*100,1), "%,已用AddModuleScore/marker交叉核实非误判)"),
  counts$Cell_Type_L1 %in% c("pDC", "Platelet", "Progenitor cell", "RBC/Erythroid") ~ "Medium(小类未做精细聚类,已排除doublet子簇,整体marker核实)",
  TRUE ~ "未标注"
)

counts <- counts[order(counts$Cell_Type_L1, -counts$n_cells), ]
counts$max_frac <- NULL

write.csv(counts, file.path(PROJECT_ROOT, "rerun/08_reassembly/results/FINAL_annotation_table_with_confidence.csv"), row.names = FALSE)

cat("=== 最终注释表(含置信度) ===\n")
print(counts, row.names = FALSE)

cat("\n\n=== 各Cell_Type_L1总数 ===\n")
print(counts %>% group_by(Cell_Type_L1) %>% summarise(total = sum(n_cells)))
