# Data root (original workspace with the rds files and results/) is set by the AGENCRNA_ROOT environment variable; see configs/paths.example.env
PROJECT_ROOT <- Sys.getenv("AGENCRNA_ROOT")
if (!nzchar(PROJECT_ROOT)) stop("Please set the AGENCRNA_ROOT environment variable first")

obj <- readRDS(file.path(PROJECT_ROOT, "rerun/08_reassembly/results/final_annotated_obj.rds"))
md <- obj@meta.data
rm(obj); gc()

cat("nrow(md):", nrow(md), "\n")
cat("class(personid):", class(md$personid), " class(batch):", class(md$batch), "\n")

cat("\n=== Number of donors after deduplication across all cells (regardless of Cell_Type_L1) ===\n")
cat(length(unique(md$personid)), "\n")

target <- "105_770"
sub <- md[md$personid == target, ]
cat("\n=== personid==", target, "number of cells:", nrow(sub), "===\n")
cat("Batch values involved for this donor:\n")
print(table(sub$batch, useNA="ifany"))

cat("\n=== sample_names / exp_names / orig.ident also vary with batch? (within the same person) ===\n")
print(unique(sub[, c("batch","sample_names","exp_names","orig.ident")]))

cat("\n=== batch=='110' contains how many distinct personids, with cell counts each (top 10) ===\n")
b110 <- md[md$batch == "110", ]
print(head(sort(table(b110$personid), decreasing=TRUE), 10))
cat("batch110 total distinct personids:", length(unique(b110$personid)), "\n")
