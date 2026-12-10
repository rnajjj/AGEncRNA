# Data root (original workspace with the rds files and results/) is set by the AGENCRNA_ROOT environment variable; see configs/paths.example.env
PROJECT_ROOT <- Sys.getenv("AGENCRNA_ROOT")
if (!nzchar(PROJECT_ROOT)) stop("Please set the AGENCRNA_ROOT environment variable first")

obj <- readRDS(file.path(PROJECT_ROOT, "rerun/08_reassembly/results/final_annotated_obj.rds"))
md <- obj@meta.data
rm(obj); gc()

cat("class(batch):", class(md$batch), "\n")
cat("=== batch unique value count ===\n")
cat(length(unique(md$batch)), "\n")
cat("=== batch value distribution (top 30) ===\n")
print(head(sort(table(md$batch), decreasing = TRUE), 30))

cat("\n=== Number of personids per batch (check whether batch = sample/sequencing batch rather than one-to-one with donor) ===\n")
library(dplyr)
bt <- md %>% distinct(personid, batch) %>% count(batch, name="n_donors_in_batch") %>% arrange(desc(n_donors_in_batch))
print(head(bt, 20))

cat("\n=== Number of batches per personid (check whether the same person spans multiple batches) ===\n")
pb <- md %>% distinct(personid, batch) %>% count(personid, name="n_batches_per_donor") %>% arrange(desc(n_batches_per_donor))
print(head(pb, 20))
cat("Max number of batches:", max(pb$n_batches_per_donor), "\n")
