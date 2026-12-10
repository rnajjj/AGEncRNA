# Summary table: cell type/number of genes/number of donors/number of cells (flag low counts)/actual vs theoretical null counts for p<0.1 and p<0.05.
# Cell count definition: total cells contributed by the donors that actually entered the batch fixed-effect model for that subtype (sex known + subtype cell count>=20).

# Data root (original workspace with the rds files and results/) is set by the AGENCRNA_ROOT environment variable; see configs/paths.example.env
PROJECT_ROOT <- Sys.getenv("AGENCRNA_ROOT")
if (!nzchar(PROJECT_ROOT)) stop("Please set the AGENCRNA_ROOT environment variable first")

raw <- readRDS(file.path(PROJECT_ROOT, "rerun/09_aging_ncRNA/results/pseudobulk/pseudobulk_all.rds"))
donor_meta_list <- raw$donor_meta

dir_path <- file.path(PROJECT_ROOT, "rerun/09_aging_ncRNA/results/DE_fixedeffect_batch")
files <- list.files(dir_path, pattern = "_Age_results\\.csv$", full.names = TRUE)

MIN_CELLS_PER_DONOR <- 20
LOW_CELL_FLAG_THRESHOLD <- 5000  # Subtypes with total cells below this value are flagged as "low"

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
    cell_type = unit,
    n_genes = n_genes,
    n_donors = n_donors,
    n_cells = n_cells,
    low_cell_count = ifelse(n_cells < LOW_CELL_FLAG_THRESHOLD, "Yes", ""),
    p0.1_observed_count = n_p01,
    p0.1_expected_null_count = round(n_genes * 0.1, 0),
    p0.05_observed_count = n_p005,
    p0.05_expected_null_count = round(n_genes * 0.05, 0)
  )
}

out <- do.call(rbind, rows)
out <- out[order(-out$n_cells), ]
write.csv(out, file.path(PROJECT_ROOT, "rerun/09_aging_ncRNA/results/DE_fixedeffect_batch/final_summary_table.csv"), row.names = FALSE)
print(out, row.names = FALSE)
