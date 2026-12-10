# 数据根目录（原始工作区，含 rds 与 results/）由环境变量 AGENCRNA_ROOT 指定，见 configs/paths.example.env
PROJECT_ROOT <- Sys.getenv("AGENCRNA_ROOT")
if (!nzchar(PROJECT_ROOT)) stop("请先设置环境变量 AGENCRNA_ROOT")

dm <- read.csv(file.path(PROJECT_ROOT, "rerun/09_aging_ncRNA/results/cohort_donor_level.csv"))

library(dplyr)
obj_meta <- readRDS(file.path(PROJECT_ROOT, "rerun/09_aging_ncRNA/results/pseudobulk/pseudobulk_all.rds"))$donor_meta[["Whole_PBMC"]]

tbl <- obj_meta %>%
  group_by(exp_names) %>%
  summarise(n_donors = n(), age_min = min(age), age_max = max(age), age_range = age_max - age_min,
            age_mean = round(mean(age),1), n_female = sum(gender=="F"), n_male = sum(gender=="M")) %>%
  arrange(desc(n_donors))

cat("=== 每个批次(exp_names)内部的年龄跨度 ===\n")
print(as.data.frame(tbl))

cat("\n批次内年龄跨度>=10岁的批次数:", sum(tbl$age_range >= 10), "/", nrow(tbl), "\n")
cat("批次内只有单一年龄(age_range=0)的批次数:", sum(tbl$age_range == 0), "/", nrow(tbl), "\n")

write.csv(tbl, file.path(PROJECT_ROOT, "rerun/09_aging_ncRNA/results/batch_age_detail.csv"), row.names = FALSE)
