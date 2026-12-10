# 重新画theta=0按Cell_Type_L1上色的UMAP：加大图例圆点，换用区分度更高的配色方案
# (原图用ggplot默认色相环，T cell和RBC/Erythroid两个颜色太接近，容易混淆)。
# 直接复用已保存的UMAP坐标(umap_theta0_with_meta.csv)，不用重新跑UMAP。

# 数据根目录（原始工作区，含 rds 与 results/）由环境变量 AGENCRNA_ROOT 指定，见 configs/paths.example.env
PROJECT_ROOT <- Sys.getenv("AGENCRNA_ROOT")
if (!nzchar(PROJECT_ROOT)) stop("请先设置环境变量 AGENCRNA_ROOT")

library(ggplot2)
library(dplyr)

df <- read.csv(file.path(PROJECT_ROOT, "rerun/02_clisi_theta_select/results/umap_theta0_with_meta.csv"))

set.seed(42)
if (nrow(df) > 200000) df <- df[sample(nrow(df), 200000), ]

# 9个大类，手动指定区分度高的配色(参考Okabe-Ito色盲友好配色+补充)
celltype_colors <- c(
  "T cell"          = "#4E79A7",  # 蓝
  "Monocyte"        = "#F28E2B",  # 橙
  "NK cell"         = "#59A14F",  # 绿
  "B cell"          = "#E15759",  # 红
  "cDC"             = "#B07AA1",  # 紫
  "pDC"             = "#76B7B2",  # 青
  "Platelet"        = "#EDC948",  # 黄
  "Progenitor cell" = "#9C755F",  # 棕
  "RBC/Erythroid"   = "#000000"   # 黑(细胞数最少，用最突出的颜色避免被忽略)
)

p <- ggplot(df, aes(x = UMAP1, y = UMAP2, color = Cell_Type_L1)) +
  geom_point(size = 0.3, alpha = 0.5) +
  scale_color_manual(values = celltype_colors) +
  theme_minimal(base_size = 13) +
  guides(color = guide_legend(override.aes = list(size = 6, alpha = 1))) +
  labs(title = "theta=0, colored by Cell_Type_L1", color = "Cell_Type_L1") +
  theme(legend.text = element_text(size = 11), legend.title = element_text(size = 12))

ggsave(file.path(PROJECT_ROOT, "rerun/02_clisi_theta_select/results/umap_theta0_by_celltype_v2.png"),
       p, width = 10, height = 7.5, dpi = 150)

cat("已保存: umap_theta0_by_celltype_v2.png\n")
