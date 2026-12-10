# 阶段6：把注释主判定层级从L3改为L2(据2026-08-20与用户讨论：L2粒度已能覆盖论文/数据库
# 需要的亚型精细度，L3的ISG+/IL1B+等标签是细胞状态而非稳定身份，作为诊断工具保留，
# 不作为最终发表粒度)。复用01脚本已经算好的L2/L3众数投票结果(all_lineages_L3_majority_vote.csv)，
# 重新按L2占比>=70%判定置信度，并标注每个簇相对于所在大类桶是否为跨谱系污染。

# 数据根目录（原始工作区，含 rds 与 results/）由环境变量 AGENCRNA_ROOT 指定，见 configs/paths.example.env
PROJECT_ROOT <- Sys.getenv("AGENCRNA_ROOT")
if (!nzchar(PROJECT_ROOT)) stop("请先设置环境变量 AGENCRNA_ROOT")

library(dplyr)

df <- read.csv(file.path(PROJECT_ROOT, "rerun/07_fine_annotation/results/all_lineages_L3_majority_vote.csv"))

# L2标签->大类谱系的映射，用于判断簇的CellTypist L2主标签是否跟它所在的大类桶谱系一致
l2_to_lineage <- function(l2) {
  case_when(
    grepl("CD4 T|CD8 T|Treg|MAIT|gdT|DN T|CD8aa|Proliferating T", l2) ~ "T_cell",
    grepl("NK cell|ILC", l2) ~ "NK_cell",
    grepl("B cell|Plasma", l2) ~ "B_cell",
    grepl("monocyte", l2) ~ "Monocyte",
    grepl("DC|pDC", l2) ~ "DC",
    grepl("Erythrocyte", l2) ~ "RBC_Erythroid",
    grepl("Platelet", l2) ~ "Platelet",
    grepl("Progenitor", l2) ~ "Progenitor",
    TRUE ~ "Other"
  )
}

df$celltypist_L2_lineage <- l2_to_lineage(df$celltypist_majority_L2)
df$confident_L2 <- df$celltypist_majority_L2_frac >= 0.70
df$cross_lineage_contamination <- df$celltypist_L2_lineage != df$lineage

df <- df %>%
  select(lineage, cluster, n_cells,
         celltypist_majority_L2, celltypist_majority_L2_frac, confident_L2,
         celltypist_L2_lineage, cross_lineage_contamination,
         celltypist_majority_L3, celltypist_majority_L3_frac,
         celltypist_L3_mean_conf) %>%
  arrange(lineage, as.numeric(as.character(cluster)))

write.csv(df, file.path(PROJECT_ROOT, "rerun/07_fine_annotation/results/all_lineages_L2_primary_final.csv"), row.names = FALSE)

cat("=== 全部簇，L2为主判定 ===\n")
print(as.data.frame(df), row.names = FALSE)

cat("\n=== 跨谱系污染簇汇总(celltypist L2主标签谱系 != 所在大类桶) ===\n")
contam <- df[df$cross_lineage_contamination, ]
print(as.data.frame(contam[, c("lineage", "cluster", "n_cells", "celltypist_majority_L2", "celltypist_majority_L2_frac", "celltypist_L2_lineage")]), row.names = FALSE)

cat("\n各大类桶内污染细胞数占比:\n")
summary_by_lineage <- df %>%
  group_by(lineage) %>%
  summarise(
    total_cells = sum(n_cells),
    contaminated_cells = sum(n_cells[cross_lineage_contamination]),
    contam_pct = round(100 * contaminated_cells / total_cells, 1)
  )
print(as.data.frame(summary_by_lineage))
