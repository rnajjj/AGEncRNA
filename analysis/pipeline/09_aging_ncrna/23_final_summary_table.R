# 汇总表：细胞类型/基因数量/捐献者数/细胞数量(标注偏少的)/p<0.1与p<0.05的实际数量vs理论零假设数量。
# 细胞数量口径：该亚型里实际进入批次固定效应模型的捐献者(性别已知+该亚型细胞数>=20)所贡献的细胞总数之和。

# 数据根目录（原始工作区，含 rds 与 results/）由环境变量 AGENCRNA_ROOT 指定，见 configs/paths.example.env
PROJECT_ROOT <- Sys.getenv("AGENCRNA_ROOT")
if (!nzchar(PROJECT_ROOT)) stop("请先设置环境变量 AGENCRNA_ROOT")

raw <- readRDS(file.path(PROJECT_ROOT, "rerun/09_aging_ncRNA/results/pseudobulk/pseudobulk_all.rds"))
donor_meta_list <- raw$donor_meta

dir_path <- file.path(PROJECT_ROOT, "rerun/09_aging_ncRNA/results/DE_fixedeffect_batch")
files <- list.files(dir_path, pattern = "_Age_results\\.csv$", full.names = TRUE)

MIN_CELLS_PER_DONOR <- 20
LOW_CELL_FLAG_THRESHOLD <- 5000  # 该亚型总细胞数低于此值标注为"偏少"

unit_name_map <- c(
  "CD14_monocyte" = "CD14 monocyte", "CD56dim_NK_cell" = "CD56dim NK cell",
  "CD56dim_NK_cell_FCGR3A_KLRD1_" = "CD56dim NK cell (FCGR3A+KLRD1+)",
  "cDC2" = "cDC2", "Cytotoxic_CD8_T_TEMRA_like_" = "Cytotoxic CD8 T (TEMRA-like)",
  "Cytotoxic_DN_T_gdT" = "Cytotoxic DN T/gdT",
  "Low_confidence_NK_leaning_pending_review" = "Low_confidence_NK_leaning_pending_review",
  "Naive_B_cell" = "Naive B cell", "Naive_CD4_T_cell" = "Naive CD4 T cell",
  "pDC" = "pDC", "Plasma_cell" = "Plasma cell", "Whole_PBMC" = "Whole_PBMC"
)

rows <- list()
for (f in files) {
  tag <- gsub("_Age_results\\.csv$", "", basename(f))
  unit <- unit_name_map[[tag]]
  df <- read.csv(f)
  n_genes <- nrow(df)
  n_p01 <- sum(df$PValue < 0.1, na.rm = TRUE)
  n_p005 <- sum(df$PValue < 0.05, na.rm = TRUE)

  dm <- donor_meta_list[[unit]]
  dm_used <- dm[dm$gender %in% c("F","M") & dm$n_cells >= MIN_CELLS_PER_DONOR, ]
  n_donors <- nrow(dm_used)
  n_cells <- sum(dm_used$n_cells)

  rows[[tag]] <- data.frame(
    细胞类型 = unit,
    基因数量 = n_genes,
    捐献者数 = n_donors,
    细胞数量 = n_cells,
    细胞数偏少 = ifelse(n_cells < LOW_CELL_FLAG_THRESHOLD, "是", ""),
    p0.1_实际数量 = n_p01,
    p0.1_理论零假设数量 = round(n_genes * 0.1, 0),
    p0.05_实际数量 = n_p005,
    p0.05_理论零假设数量 = round(n_genes * 0.05, 0)
  )
}

out <- do.call(rbind, rows)
out <- out[order(-out$细胞数量), ]
write.csv(out, file.path(PROJECT_ROOT, "rerun/09_aging_ncRNA/results/DE_fixedeffect_batch/final_summary_table.csv"), row.names = FALSE)
print(out, row.names = FALSE)
