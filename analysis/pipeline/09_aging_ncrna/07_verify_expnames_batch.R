# 数据根目录（原始工作区，含 rds 与 results/）由环境变量 AGENCRNA_ROOT 指定，见 configs/paths.example.env
PROJECT_ROOT <- Sys.getenv("AGENCRNA_ROOT")
if (!nzchar(PROJECT_ROOT)) stop("请先设置环境变量 AGENCRNA_ROOT")

library(dplyr)
obj <- readRDS(file.path(PROJECT_ROOT, "rerun/08_reassembly/results/final_annotated_obj.rds"))
md <- obj@meta.data
rm(obj); gc()

cat("=== 每个personid对应几个exp_names(应该接近1才对) ===\n")
pe <- md %>% distinct(personid, exp_names) %>% count(personid, name="n_exp_per_donor")
print(table(pe$n_exp_per_donor))

cat("\n=== 每个exp_names包含几个personid ===\n")
ep <- md %>% distinct(personid, exp_names) %>% count(exp_names, name="n_donors_per_exp")
print(as.data.frame(ep))

cat("\n=== exp_names是否等于personid的数字前缀(抽查) ===\n")
chk <- md %>% distinct(personid, exp_names) %>%
  mutate(prefix = sub("_.*", "", personid), match = (prefix == exp_names))
print(table(chk$match))
print(head(chk[!chk$match, ], 10))

cat("\n=== 每个personid对应几个sample_names(SRR run) ===\n")
ps <- md %>% distinct(personid, sample_names) %>% count(personid, name="n_sample_per_donor")
print(table(ps$n_sample_per_donor))

cat("\n=== sample_names(SRR) 与 exp_names 的对应关系(每个SRR run只属于1个exp_names吗) ===\n")
se <- md %>% distinct(sample_names, exp_names) %>% count(sample_names, name="n_exp_per_sample")
print(table(se$n_exp_per_sample))
