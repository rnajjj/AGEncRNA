# 数据根目录（原始工作区，含 rds 与 results/）由环境变量 AGENCRNA_ROOT 指定，见 configs/paths.example.env
PROJECT_ROOT <- Sys.getenv("AGENCRNA_ROOT")
if (!nzchar(PROJECT_ROOT)) stop("请先设置环境变量 AGENCRNA_ROOT")

obj <- readRDS(file.path(PROJECT_ROOT, "rerun/08_reassembly/results/final_annotated_obj.rds"))
md <- obj@meta.data
rm(obj); gc()

cat("class(batch):", class(md$batch), "\n")
cat("=== batch唯一值数量 ===\n")
cat(length(unique(md$batch)), "\n")
cat("=== batch取值分布(前30个) ===\n")
print(head(sort(table(md$batch), decreasing = TRUE), 30))

cat("\n=== 每个batch里有几个personid(检查batch是否=样本/测序批次而非跟donor一一对应) ===\n")
library(dplyr)
bt <- md %>% distinct(personid, batch) %>% count(batch, name="n_donors_in_batch") %>% arrange(desc(n_donors_in_batch))
print(head(bt, 20))

cat("\n=== 每个personid对应几个batch(检查同一人是否跨多个批次) ===\n")
pb <- md %>% distinct(personid, batch) %>% count(personid, name="n_batches_per_donor") %>% arrange(desc(n_batches_per_donor))
print(head(pb, 20))
cat("最多批次数:", max(pb$n_batches_per_donor), "\n")
