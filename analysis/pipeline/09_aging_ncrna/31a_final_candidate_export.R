# Stage 8 ncRNA-focused analysis - compile the final candidate ncRNA list and their partner mRNA genes for the user to save/archive.
# Data source: Top200 partner gene results from the final version of script 27 (after 3 rounds of fixes: Sex residualization, exclusion of sex-marker genes,
#   removeBatchEffect with design=~age_c added to protect the age signal).
# Outputs 4 files: an "ncRNA list" (one row per ncRNA) for each of FDR<0.05 and FDR<0.25, plus one "partner gene detail"
#   (one row per ncRNA-mRNA pair). FDR<0.25 is the full set (including FDR<0.05); FDR<0.05 is its subset.

# Data root (original workspace with the rds files and results/) is set by the AGENCRNA_ROOT environment variable; see configs/paths.example.env
PROJECT_ROOT <- Sys.getenv("AGENCRNA_ROOT")
if (!nzchar(PROJECT_ROOT)) stop("Please set the AGENCRNA_ROOT environment variable first")

partners_dir <- file.path(PROJECT_ROOT, "rerun/09_aging_ncRNA/results/ncRNA_mRNA_partners")
out_dir <- file.path(PROJECT_ROOT, "rerun/09_aging_ncRNA/results/final_ncRNA_candidate_summary")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

partner_files <- list.files(partners_dir, pattern = "_partners_top200\\.csv$", full.names = TRUE)
all_partners <- do.call(rbind, lapply(partner_files, read.csv))

# --- ncRNA list (one row per candidate, deduplicated) ---
ncrna_list <- unique(all_partners[, c("analysis_unit", "ncRNA_gene", "tier", "FDR_ncRNA_subset",
                                        "observed_top200_cutoff", "null_median_cutoff", "perm_p")])
ncrna_list <- ncrna_list[order(ncrna_list$FDR_ncRNA_subset), ]
colnames(ncrna_list) <- c("\u7ec6\u80de\u7c7b\u578b", "ncRNA\u57fa\u56e0", "\u6863\u4f4d(high_confidence=FDR\u5c0f\u4e8e0.05, exploratory=FDR\u5c0f\u4e8e0.25)",
                           "FDR", "Top200\u76f8\u5173\u7cfb\u6570\u622a\u65ad\u503c(\u89c2\u6d4b)", "\u7f6e\u6362\u68c0\u9a8c\u96f6\u5206\u5e03\u4e2d\u4f4d\u6570\u622a\u65ad\u503c", "\u7f6e\u6362\u68c0\u9a8c\u7ecf\u9a8cp\u503c")

# --- Partner gene details (one row per pair of ncRNA-mRNA) ---
partners_detail <- all_partners[, c("analysis_unit", "ncRNA_gene", "tier", "FDR_ncRNA_subset",
                                      "mRNA_gene", "spearman_r", "rank", "perm_p")]
partners_detail <- partners_detail[order(partners_detail$analysis_unit, partners_detail$FDR_ncRNA_subset, partners_detail$rank), ]
colnames(partners_detail) <- c("\u7ec6\u80de\u7c7b\u578b", "ncRNA\u57fa\u56e0", "\u6863\u4f4d", "FDR", "\u76f8\u5173mRNA\u57fa\u56e0", "Spearman\u76f8\u5173\u7cfb\u6570", "\u76f8\u5173\u6027\u6392\u540d(1-200)", "\u8be5ncRNA\u7f6e\u6362\u68c0\u9a8c\u7ecf\u9a8cp\u503c")

# --- Split into the FDR<0.05 / FDR<0.25 tiers ---
list_005 <- ncrna_list[ncrna_list$FDR < 0.05, ]
list_025 <- ncrna_list  # all candidates were already selected at FDR<0.25 (same definition as scripts 26/27)
detail_005 <- partners_detail[partners_detail$FDR < 0.05, ]
detail_025 <- partners_detail  # same as above, the whole set is the FDR<0.25 full set

write.csv(list_005, file.path(out_dir, "FDR0.05_ncRNA\u57fa\u56e0\u6e05\u5355.csv"), row.names = FALSE, fileEncoding = "UTF-8")
write.csv(detail_005, file.path(out_dir, "FDR0.05_ncRNA\u76f8\u5173mRNA\u57fa\u56e0\u660e\u7ec6.csv"), row.names = FALSE, fileEncoding = "UTF-8")
write.csv(list_025, file.path(out_dir, "FDR0.25_ncRNA\u57fa\u56e0\u6e05\u5355.csv"), row.names = FALSE, fileEncoding = "UTF-8")
write.csv(detail_025, file.path(out_dir, "FDR0.25_ncRNA\u76f8\u5173mRNA\u57fa\u56e0\u660e\u7ec6.csv"), row.names = FALSE, fileEncoding = "UTF-8")

cat("FDR<0.05 candidate ncRNA count:", nrow(list_005), "(partner gene entries", nrow(detail_005), "rows)\n")
cat("FDR<0.25 candidate ncRNA count:", nrow(list_025), "(partner gene entries", nrow(detail_025), "rows)\n")
cat("\nSaved to:", out_dir, "\nDone.\n")
