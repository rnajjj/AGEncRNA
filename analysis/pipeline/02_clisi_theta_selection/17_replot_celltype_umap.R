# Replot the theta=0 UMAP colored by Cell_Type_L1: enlarge the legend dots and use a more distinguishable palette
# (the original figure used the default ggplot hue wheel, where the T cell and RBC/Erythroid colors are too close and easily confused).
# Directly reuse the saved UMAP coordinates (umap_theta0_with_meta.csv), without rerunning UMAP.

# Data root (original workspace with the rds files and results/) is set by the AGENCRNA_ROOT environment variable; see configs/paths.example.env
PROJECT_ROOT <- Sys.getenv("AGENCRNA_ROOT")
if (!nzchar(PROJECT_ROOT)) stop("Please set the AGENCRNA_ROOT environment variable first")

library(ggplot2)
library(dplyr)

df <- read.csv(file.path(PROJECT_ROOT, "rerun/02_clisi_theta_select/results/umap_theta0_with_meta.csv"))

set.seed(42)
if (nrow(df) > 200000) df <- df[sample(nrow(df), 200000), ]

# 9 major classes, with manually specified high-contrast colors (based on the Okabe-Ito colorblind-friendly palette + additions)
celltype_colors <- c(
  "T cell"          = "#4E79A7",  # blue
  "Monocyte"        = "#F28E2B",  # orange
  "NK cell"         = "#59A14F",  # green
  "B cell"          = "#E15759",  # red
  "cDC"             = "#B07AA1",  # purple
  "pDC"             = "#76B7B2",  # teal
  "Platelet"        = "#EDC948",  # yellow
  "Progenitor cell" = "#9C755F",  # brown
  "RBC/Erythroid"   = "#000000"   # black (fewest cells; use the most prominent color so it is not overlooked)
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

cat("Saved: umap_theta0_by_celltype_v2.png\n")
