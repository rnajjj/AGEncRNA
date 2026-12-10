# Data root (original workspace with the rds files and results/) is set by the AGENCRNA_ROOT environment variable; see configs/paths.example.env
PROJECT_ROOT <- Sys.getenv("AGENCRNA_ROOT")
if (!nzchar(PROJECT_ROOT)) stop("Please set the AGENCRNA_ROOT environment variable first")

obj <- readRDS(file.path(PROJECT_ROOT, "rerun/08_reassembly/results/final_annotated_obj.rds"))
md <- obj@meta.data
rm(obj); gc()

cat("class(age):", class(md$age), "\n")
cat("class(gender):", class(md$gender), "\n\n")

cat("=== Unique age values (after deduplicating by personid) ===\n")
per_person <- unique(md[, c("personid", "age")])
print(table(per_person$age, useNA = "ifany"))

cat("\n=== age values that are not purely numeric ===\n")
bad <- unique(per_person$age[is.na(suppressWarnings(as.numeric(as.character(per_person$age))))])
print(bad)
