# Stage 8 step 1: per Sub_cell_type, count cells per donor / donor coverage,
# as a diagnostic for whether downstream pseudobulk modeling is reliable (not used to exclude any subtype in advance).

# Data root (original workspace with the rds files and results/) is set by the AGENCRNA_ROOT environment variable; see configs/paths.example.env
PROJECT_ROOT <- Sys.getenv("AGENCRNA_ROOT")
if (!nzchar(PROJECT_ROOT)) stop("Please set the AGENCRNA_ROOT environment variable first")

library(dplyr)

obj <- readRDS(file.path(PROJECT_ROOT, "rerun/08_reassembly/results/final_annotated_obj.rds"))
md <- obj@meta.data
rm(obj); gc()

md$age <- as.numeric(md$age)

cat("Total raw cells:", nrow(md), "\n")

# Remove technical cells; they do not enter downstream analysis
md <- md[md$Cell_Type_L1 != "Unclassified_technical", ]
cat("After removing Unclassified_technical:", nrow(md), "\n")

# When Sub_cell_type is empty (pDC/Platelet/Progenitor/RBC not subdivided), fall back to Cell_Type_L1
md$analysis_unit <- ifelse(is.na(md$Sub_cell_type) | md$Sub_cell_type == "",
                            as.character(md$Cell_Type_L1),
                            as.character(md$Sub_cell_type))

# Note on gender outliers (None is not used in covariate statistics, but check how many there are first)
cat("\n=== gender distribution (all donors) ===\n")
print(table(md$gender, useNA = "ifany"))

# --- Cells per subtype x donor ---
per_donor <- md %>%
  group_by(analysis_unit, personid) %>%
  summarise(n_cells = n(), age = dplyr::first(age), gender = dplyr::first(gender), .groups = "drop")

# --- Summary per subtype ---
coverage <- per_donor %>%
  group_by(analysis_unit) %>%
  summarise(
    total_cells = sum(n_cells),
    n_donors = n_distinct(personid),
    n_donors_gender_known = n_distinct(personid[gender %in% c("F", "M")]),
    median_cells_per_donor = median(n_cells),
    mean_cells_per_donor = round(mean(n_cells), 1),
    min_cells_per_donor = min(n_cells),
    max_cells_per_donor = max(n_cells),
    n_donors_lt10cells = sum(n_cells < 10),
    age_min = min(age, na.rm = TRUE),
    age_max = max(age, na.rm = TRUE),
    n_female = n_distinct(personid[gender == "F"]),
    n_male = n_distinct(personid[gender == "M"]),
    .groups = "drop"
  ) %>%
  arrange(desc(total_cells))

write.csv(coverage, file.path(PROJECT_ROOT, "rerun/09_aging_ncRNA/results/subtype_donor_coverage.csv"), row.names = FALSE)
write.csv(per_donor, file.path(PROJECT_ROOT, "rerun/09_aging_ncRNA/results/subtype_per_donor_cellcounts.csv"), row.names = FALSE)

cat("\n=== Donor coverage diagnostic table per subtype ===\n")
print(as.data.frame(coverage), row.names = FALSE)

cat("\nDone.\n")
