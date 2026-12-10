# Calibration diagnostic step 1: negative control test.
# If the statistical pipeline is valid, the Sex coefficient should strongly and consistently detect classic sex-marker genes (XIST/RPS4Y1/DDX3Y/UTY).
# Use the existing Sex test results (baseline edgeR, Option A dream) directly, without refitting models.
# Also check whether gender is confounded with batch (exp_names) like age.

# Data root (original workspace with the rds files and results/) is set by the AGENCRNA_ROOT environment variable; see configs/paths.example.env
PROJECT_ROOT <- Sys.getenv("AGENCRNA_ROOT")
if (!nzchar(PROJECT_ROOT)) stop("Please set the AGENCRNA_ROOT environment variable first")

library(dplyr)

MARKER_GENES <- c("XIST", "RPS4Y1", "DDX3Y", "UTY", "KDM5D", "EIF1AY")  # Classic sex-marker genes

dirBaseline <- file.path(PROJECT_ROOT, "rerun/09_aging_ncRNA/results/DE_age_sex")
dirDreamA <- file.path(PROJECT_ROOT, "rerun/09_aging_ncRNA/results/DE_optionA_dream")

check_dir <- function(dir_path, fdr_col, logfc_col, pattern) {
  files <- list.files(dir_path, pattern = pattern, full.names = TRUE)
  rows <- list()
  for (f in files) {
    unit <- gsub(pattern, "", basename(f))
    df <- read.csv(f)
    hit <- df[df$gene %in% MARKER_GENES, c("gene", logfc_col, fdr_col)]
    if (nrow(hit) > 0) {
      hit$analysis_unit <- unit
      rows[[f]] <- hit
    }
  }
  if (length(rows) == 0) return(NULL)
  out <- do.call(rbind, rows)
  colnames(out) <- c("gene", "logFC", "FDR_or_adjP", "analysis_unit")
  out[order(out$analysis_unit, out$gene), c("analysis_unit", "gene", "logFC", "FDR_or_adjP")]
}

cat("=== Sex coefficient results of baseline edgeR (no batch correction) ===\n")
res_baseline <- check_dir(dirBaseline, "FDR", "logFC", "_Sex_results\\.csv$")
print(res_baseline, row.names = FALSE)

cat("\n=== Sex coefficient results of Option A (dream mixed model) ===\n")
res_dreamA <- check_dir(dirDreamA, "adj.P.Val", "logFC", "_Sex_results\\.csv$")
print(res_dreamA, row.names = FALSE)

out_dir <- file.path(PROJECT_ROOT, "rerun/09_aging_ncRNA/results/calibration_check")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
write.csv(res_baseline, file.path(out_dir, "sex_marker_baseline.csv"), row.names = FALSE)
write.csv(res_dreamA, file.path(out_dir, "sex_marker_dreamA.csv"), row.names = FALSE)

# gender ~ exp_names confounding check (compare age R^2=0.956)
raw <- readRDS(file.path(PROJECT_ROOT, "rerun/09_aging_ncRNA/results/pseudobulk/pseudobulk_all.rds"))
dm_all <- raw$donor_meta[["Whole_PBMC"]]
dm_known <- dm_all[dm_all$gender %in% c("F", "M"), ]
dm_known$gender_bin <- as.numeric(factor(dm_known$gender))
aov_fit <- aov(gender_bin ~ factor(exp_names), data = dm_known)
ss <- summary(aov_fit)[[1]][, "Sum Sq"]
r2_batch_gender <- ss[1] / sum(ss)
cat(sprintf("\n=== gender~exp_names confounding check ===\nR^2 of gender explained by batch = %.4f (reference: R^2 of age explained by batch = 0.956)\n", r2_batch_gender))
writeLines(sprintf("gender~exp_names R^2 = %.4f", r2_batch_gender), file.path(out_dir, "gender_batch_confounding_check.txt"))

cat("\nDone.\n")
