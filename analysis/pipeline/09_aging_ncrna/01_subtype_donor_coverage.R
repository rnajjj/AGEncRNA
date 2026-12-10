# 阶段8 第1步：按Sub_cell_type统计人均细胞数/捐献者覆盖情况，
# 作为后续pseudobulk建模是否可靠的诊断依据（不用于提前排除任何亚型）。

# 数据根目录（原始工作区，含 rds 与 results/）由环境变量 AGENCRNA_ROOT 指定，见 configs/paths.example.env
PROJECT_ROOT <- Sys.getenv("AGENCRNA_ROOT")
if (!nzchar(PROJECT_ROOT)) stop("请先设置环境变量 AGENCRNA_ROOT")

library(dplyr)

obj <- readRDS(file.path(PROJECT_ROOT, "rerun/08_reassembly/results/final_annotated_obj.rds"))
md <- obj@meta.data
rm(obj); gc()

md$age <- as.numeric(md$age)

cat("原始细胞总数:", nrow(md), "\n")

# 剔除技术性细胞，不进入下游分析
md <- md[md$Cell_Type_L1 != "Unclassified_technical", ]
cat("剔除Unclassified_technical后:", nrow(md), "\n")

# 用Sub_cell_type为空的情况(pDC/Platelet/Progenitor/RBC未做细分)时，退回用Cell_Type_L1
md$analysis_unit <- ifelse(is.na(md$Sub_cell_type) | md$Sub_cell_type == "",
                            as.character(md$Cell_Type_L1),
                            as.character(md$Sub_cell_type))

# 性别异常值处理提示（None不参与协变量统计，但先看看有多少）
cat("\n=== gender分布(全体) ===\n")
print(table(md$gender, useNA = "ifany"))

# --- 每个亚型 x 捐献者 的细胞数 ---
per_donor <- md %>%
  group_by(analysis_unit, personid) %>%
  summarise(n_cells = n(), age = dplyr::first(age), gender = dplyr::first(gender), .groups = "drop")

# --- 每个亚型汇总 ---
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

cat("\n=== 各亚型捐献者覆盖诊断表 ===\n")
print(as.data.frame(coverage), row.names = FALSE)

cat("\n完成。\n")
