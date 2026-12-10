# 数据根目录（原始工作区，含 rds 与 results/）由环境变量 AGENCRNA_ROOT 指定，见 configs/paths.example.env
PROJECT_ROOT <- Sys.getenv("AGENCRNA_ROOT")
if (!nzchar(PROJECT_ROOT)) stop("请先设置环境变量 AGENCRNA_ROOT")

obj <- readRDS(file.path(PROJECT_ROOT, "rerun/08_reassembly/results/final_annotated_obj.rds"))
md <- obj@meta.data
rm(obj); gc()

cat("class(age):", class(md$age), "\n")
cat("class(gender):", class(md$gender), "\n\n")

cat("=== age唯一值(按personid去重后) ===\n")
per_person <- unique(md[, c("personid", "age")])
print(table(per_person$age, useNA = "ifany"))

cat("\n=== 非纯数字的age取值 ===\n")
bad <- unique(per_person$age[is.na(suppressWarnings(as.numeric(as.character(per_person$age))))])
print(bad)
