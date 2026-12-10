# Add an "age change trend" column to the 4 archive files in final_ncRNA_candidate_summary.
# The trend comes from the logFC in Age_results.csv of script 19 (batch fixed-effect model):
# this model fits age_c (centered age, in years) as a continuous covariate, and logFC is the log2 fold change per additional year of age,
# and its sign gives the direction: logFC>0 = up-regulated (increases with age), logFC<0 = down-regulated (decreases with age).
# Note (limitation to explain to the user): this model only tests linear trends and cannot detect non-monotonic
# "fluctuation" patterns such as "up then down"; if expression changes in a U or inverted-U shape with age, the logFC of the linear model may be tiny or even near 0,
# and this script would label it "no obvious change", although a nonlinear pattern masked by the linear assumption may exist; it is not tested here.

# Data root (original workspace with the rds files and results/) is set by the AGENCRNA_ROOT environment variable; see configs/paths.example.env
PROJECT_ROOT <- Sys.getenv("AGENCRNA_ROOT")
if (!nzchar(PROJECT_ROOT)) stop("Please set the AGENCRNA_ROOT environment variable first")

de_dir <- file.path(PROJECT_ROOT, "rerun/09_aging_ncRNA/results/DE_fixedeffect_batch")
out_dir <- file.path(PROJECT_ROOT, "rerun/09_aging_ncRNA/results/final_ncRNA_candidate_summary")

unit_tag_map <- c(
  "CD14 monocyte" = "CD14_monocyte",
  "CD56dim NK cell" = "CD56dim_NK_cell",
  "CD56dim NK cell (FCGR3A+KLRD1+)" = "CD56dim_NK_cell_FCGR3A_KLRD1_",
  "Naive B cell" = "Naive_B_cell",
  "Naive CD4 T cell" = "Naive_CD4_T_cell",
  "Plasma cell" = "Plasma_cell",
  "Whole_PBMC" = "Whole_PBMC"
)

age_results_all <- list()
for (u in names(unit_tag_map)) {
  f <- file.path(de_dir, paste0(unit_tag_map[[u]], "_Age_results.csv"))
  d <- read.csv(f)
  d$analysis_unit <- u
  age_results_all[[u]] <- d[, c("analysis_unit", "gene", "logFC")]
}
age_results_tbl <- do.call(rbind, age_results_all)

add_trend <- function(df, ncrna_col, unit_col) {
  m <- match(paste(df[[unit_col]], df[[ncrna_col]]), paste(age_results_tbl$analysis_unit, age_results_tbl$gene))
  df[["logFC_per\u5c81"]] <- round(age_results_tbl$logFC[m], 4)
  df[["\u5e74\u9f84\u53d8\u5316\u8d8b\u52bf"]] <- ifelse(is.na(df[["logFC_per\u5c81"]]), NA,
                       ifelse(df[["logFC_per\u5c81"]] > 0, "\u4e0a\u8c03(\u968f\u5e74\u9f84\u5347\u9ad8)", "\u4e0b\u8c03(\u968f\u5e74\u9f84\u964d\u4f4e)"))
  df
}

files_and_cols <- list(
  list(f = "FDR0.05_ncRNA\u57fa\u56e0\u6e05\u5355.csv", ncrna_col = "ncRNA\u57fa\u56e0", unit_col = "\u7ec6\u80de\u7c7b\u578b"),
  list(f = "FDR0.25_ncRNA\u57fa\u56e0\u6e05\u5355.csv", ncrna_col = "ncRNA\u57fa\u56e0", unit_col = "\u7ec6\u80de\u7c7b\u578b"),
  list(f = "FDR0.05_ncRNA\u76f8\u5173mRNA\u57fa\u56e0\u660e\u7ec6.csv", ncrna_col = "ncRNA\u57fa\u56e0", unit_col = "\u7ec6\u80de\u7c7b\u578b"),
  list(f = "FDR0.25_ncRNA\u76f8\u5173mRNA\u57fa\u56e0\u660e\u7ec6.csv", ncrna_col = "ncRNA\u57fa\u56e0", unit_col = "\u7ec6\u80de\u7c7b\u578b")
)

for (item in files_and_cols) {
  path <- file.path(out_dir, item$f)
  df <- read.csv(path, check.names = FALSE)
  df <- add_trend(df, item$ncrna_col, item$unit_col)
  write.csv(df, path, row.names = FALSE, fileEncoding = "UTF-8")
  cat("Updated:", item$f, "  (NA count:", sum(is.na(df[["\u5e74\u9f84\u53d8\u5316\u8d8b\u52bf"]])), ")\n")
}

cat("\n=== FDR<0.05 list: up-/down-regulation distribution ===\n")
d005 <- read.csv(file.path(out_dir, "FDR0.05_ncRNA\u57fa\u56e0\u6e05\u5355.csv"), check.names = FALSE)
print(table(d005[["\u5e74\u9f84\u53d8\u5316\u8d8b\u52bf"]]))

cat("\nDone.\n")
