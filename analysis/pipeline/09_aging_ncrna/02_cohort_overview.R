# 回答两个设计问题：1) 细胞类型清单(尤其myeloid/monocyte) 2) 全体捐献者性别分布

# 数据根目录（原始工作区，含 rds 与 results/）由环境变量 AGENCRNA_ROOT 指定，见 configs/paths.example.env
PROJECT_ROOT <- Sys.getenv("AGENCRNA_ROOT")
if (!nzchar(PROJECT_ROOT)) stop("请先设置环境变量 AGENCRNA_ROOT")

library(dplyr)

obj <- readRDS(file.path(PROJECT_ROOT, "rerun/08_reassembly/results/final_annotated_obj.rds"))
md <- obj@meta.data
rm(obj); gc()

md$age <- as.numeric(md$age)
md <- md[md$Cell_Type_L1 != "Unclassified_technical", ]

cat("=== Cell_Type_L1 细胞数 ===\n")
print(sort(table(md$Cell_Type_L1), decreasing = TRUE))

cat("\n=== Sub_cell_type 细胞数(按Cell_Type_L1分组) ===\n")
print(as.data.frame(md %>% count(Cell_Type_L1, Sub_cell_type, sort = TRUE)))

# 全体捐献者层面(去重到人)
donor_level <- md %>%
  group_by(personid) %>%
  summarise(age = dplyr::first(age), gender = dplyr::first(gender), n_cells_total = n(), .groups = "drop")

cat("\n=== 全体捐献者数 ===\n")
cat("总捐献者人数:", nrow(donor_level), "\n")

cat("\n=== 全体捐献者性别分布 ===\n")
print(table(donor_level$gender, useNA = "ifany"))

cat("\n=== 性别已知(F/M)捐献者的年龄分布 ===\n")
known <- donor_level[donor_level$gender %in% c("F", "M"), ]
print(known %>% group_by(gender) %>% summarise(n=n(), age_min=min(age), age_max=max(age), age_median=median(age)))

write.csv(donor_level, file.path(PROJECT_ROOT, "rerun/09_aging_ncRNA/results/cohort_donor_level.csv"), row.names = FALSE)

cat("\n完成。\n")
