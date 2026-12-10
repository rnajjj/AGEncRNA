# Data root (original workspace with the rds files and results/) is set by the AGENCRNA_ROOT environment variable; see configs/paths.example.env
PROJECT_ROOT <- Sys.getenv("AGENCRNA_ROOT")
if (!nzchar(PROJECT_ROOT)) stop("Please set the AGENCRNA_ROOT environment variable first")

out <- read.csv(file.path(PROJECT_ROOT, "rerun/09_aging_ncRNA/results/calibration_check/positive_control_immunosenescence.csv"))
t_units <- c("Naive_CD4_T_cell","Cytotoxic_CD8_T_TEMRA_like_","Cytotoxic_DN_T_gdT")
sub <- out[out$analysis_unit %in% t_units, ]
cat("=== T-cell-related subtypes only ===\n")
print(sub[order(sub$analysis_unit, sub$gene), c("analysis_unit","gene","expected_direction","observed_direction","direction_match","logFC","PValue","FDR")], row.names=FALSE)
cat(sprintf("\nDirection consistent: %d/%d (%.1f%%)\n", sum(sub$direction_match), nrow(sub), 100*mean(sub$direction_match)))
cat(sprintf("Direction consistent and p<0.05: %d\n", sum(sub$direction_match & sub$PValue<0.05)))
