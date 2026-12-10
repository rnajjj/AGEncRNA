# Calibration diagnostic step 2: positive control test.
# Check whether known age-varying immunosenescence marker genes have the correct direction in the Age coefficient of the batch fixed-effect main model.
# Known directions (commonly reported in the literature; original sources not internally verified):
#   LEF1/TCF7/CCR7/CD28/CD27 decrease with age (naive->effector/senescent transition, negative values)
#   GZMK increases with age (expansion of effector memory T cells, positive values)

# Data root (original workspace with the rds files and results/) is set by the AGENCRNA_ROOT environment variable; see configs/paths.example.env
PROJECT_ROOT <- Sys.getenv("AGENCRNA_ROOT")
if (!nzchar(PROJECT_ROOT)) stop("Please set the AGENCRNA_ROOT environment variable first")

MARKER_DIRECTION <- data.frame(
  gene = c("LEF1", "TCF7", "CCR7", "CD28", "CD27", "GZMK", "KLRG1", "GZMB", "PRF1"),
  expected_direction = c("down","down","down","down","down","up","up","up","up"),
  stringsAsFactors = FALSE
)

dir_path <- file.path(PROJECT_ROOT, "rerun/09_aging_ncRNA/results/DE_fixedeffect_batch")
files <- list.files(dir_path, pattern = "_Age_results\\.csv$", full.names = TRUE)

rows <- list()
for (f in files) {
  unit <- gsub("_Age_results\\.csv$", "", basename(f))
  df <- read.csv(f)
  hit <- merge(MARKER_DIRECTION, df[, c("gene","logFC","PValue","FDR")], by = "gene")
  if (nrow(hit) > 0) {
    hit$analysis_unit <- unit
    hit$observed_direction <- ifelse(hit$logFC > 0, "up", "down")
    hit$direction_match <- hit$observed_direction == hit$expected_direction
    rows[[f]] <- hit
  }
}

out <- do.call(rbind, rows)
out <- out[order(out$analysis_unit, out$gene), ]

out_dir <- file.path(PROJECT_ROOT, "rerun/09_aging_ncRNA/results/calibration_check")
write.csv(out, file.path(out_dir, "positive_control_immunosenescence.csv"), row.names = FALSE)

cat("=== Age effects of immunosenescence marker genes in the batch fixed-effect main model ===\n")
print(out[, c("analysis_unit","gene","expected_direction","observed_direction","direction_match","logFC","PValue","FDR")],
      row.names = FALSE)

cat(sprintf("\nDirection consistent: %d / %d (%.1f%%)\n", sum(out$direction_match), nrow(out), 100*mean(out$direction_match)))
cat(sprintf("Direction consistent and PValue<0.05: %d\n", sum(out$direction_match & out$PValue < 0.05)))
cat(sprintf("Direction consistent and FDR<0.05: %d\n", sum(out$direction_match & out$FDR < 0.05)))
