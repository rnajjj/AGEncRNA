# Data root (original workspace with the rds files and results/) is set by the AGENCRNA_ROOT environment variable; see configs/paths.example.env
PROJECT_ROOT <- Sys.getenv("AGENCRNA_ROOT")
if (!nzchar(PROJECT_ROOT)) stop("Please set the AGENCRNA_ROOT environment variable first")

dm <- read.csv(file.path(PROJECT_ROOT, "rerun/09_aging_ncRNA/results/cohort_donor_level.csv"))

library(dplyr)
obj_meta <- readRDS(file.path(PROJECT_ROOT, "rerun/09_aging_ncRNA/results/pseudobulk/pseudobulk_all.rds"))$donor_meta[["Whole_PBMC"]]

tbl <- obj_meta %>%
  group_by(exp_names) %>%
  summarise(n_donors = n(), age_min = min(age), age_max = max(age), age_range = age_max - age_min,
            age_mean = round(mean(age),1), n_female = sum(gender=="F"), n_male = sum(gender=="M")) %>%
  arrange(desc(n_donors))

cat("=== Age range within each batch (exp_names) ===\n")
print(as.data.frame(tbl))

cat("\nNumber of batches with within-batch age range >=10 years:", sum(tbl$age_range >= 10), "/", nrow(tbl), "\n")
cat("Number of batches containing only a single age (age_range=0):", sum(tbl$age_range == 0), "/", nrow(tbl), "\n")

write.csv(tbl, file.path(PROJECT_ROOT, "rerun/09_aging_ncRNA/results/batch_age_detail.csv"), row.names = FALSE)
