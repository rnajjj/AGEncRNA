# 数据根目录（原始工作区，含 rds 与 results/）由环境变量 AGENCRNA_ROOT 指定，见 configs/paths.example.env
PROJECT_ROOT <- Sys.getenv("AGENCRNA_ROOT")
if (!nzchar(PROJECT_ROOT)) stop("请先设置环境变量 AGENCRNA_ROOT")

obj <- readRDS(file.path(PROJECT_ROOT, "rerun/08_reassembly/results/final_annotated_obj.rds"))
md <- obj@meta.data
rm(obj); gc()

cat("nrow(md):", nrow(md), "\n")
cat("class(personid):", class(md$personid), " class(batch):", class(md$batch), "\n")

cat("\n=== 全体去重后donor数(不管Cell_Type_L1) ===\n")
cat(length(unique(md$personid)), "\n")

target <- "105_770"
sub <- md[md$personid == target, ]
cat("\n=== personid==", target, "的细胞数:", nrow(sub), "===\n")
cat("该donor涉及的batch取值:\n")
print(table(sub$batch, useNA="ifany"))

cat("\n=== sample_names / exp_names / orig.ident 是否也随batch变化(同一人内) ===\n")
print(unique(sub[, c("batch","sample_names","exp_names","orig.ident")]))

cat("\n=== batch=='110' 里有多少不同personid，各自细胞数(前10) ===\n")
b110 <- md[md$batch == "110", ]
print(head(sort(table(b110$personid), decreasing=TRUE), 10))
cat("batch110总不同personid数:", length(unique(b110$personid)), "\n")
