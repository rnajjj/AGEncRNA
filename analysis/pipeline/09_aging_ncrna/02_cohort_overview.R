# Answers two design questions: 1) list of cell types (especially myeloid/monocyte) 2) sex distribution across all donors

# Data root (original workspace with the rds files and results/) is set by the AGENCRNA_ROOT environment variable; see configs/paths.example.env
PROJECT_ROOT <- Sys.getenv("AGENCRNA_ROOT")
if (!nzchar(PROJECT_ROOT)) stop("Please set the AGENCRNA_ROOT environment variable first")

library(dplyr)

obj <- readRDS(file.path(PROJECT_ROOT, "rerun/08_reassembly/results/final_annotated_obj.rds"))
md <- obj@meta.data
rm(obj); gc()

md$age <- as.numeric(md$age)
md <- md[md$Cell_Type_L1 != "Unclassified_technical", ]

cat("=== Cell_Type_L1 cell counts ===\n")
print(sort(table(md$Cell_Type_L1), decreasing = TRUE))

cat("\n=== Sub_cell_type cell counts (grouped by Cell_Type_L1) ===\n")
print(as.data.frame(md %>% count(Cell_Type_L1, Sub_cell_type, sort = TRUE)))

# At the all-donor level (deduplicated to one row per person)
donor_level <- md %>%
  group_by(personid) %>%
  summarise(age = dplyr::first(age), gender = dplyr::first(gender), n_cells_total = n(), .groups = "drop")

cat("\n=== Total number of donors ===\n")
cat("Total number of donors:", nrow(donor_level), "\n")

cat("\n=== Sex distribution across all donors ===\n")
print(table(donor_level$gender, useNA = "ifany"))

cat("\n=== Age distribution of donors with known sex (F/M) ===\n")
known <- donor_level[donor_level$gender %in% c("F", "M"), ]
print(known %>% group_by(gender) %>% summarise(n=n(), age_min=min(age), age_max=max(age), age_median=median(age)))

write.csv(donor_level, file.path(PROJECT_ROOT, "rerun/09_aging_ncRNA/results/cohort_donor_level.csv"), row.names = FALSE)

cat("\nDone.\n")
