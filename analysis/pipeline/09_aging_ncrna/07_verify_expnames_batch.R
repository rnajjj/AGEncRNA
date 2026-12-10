# Data root (original workspace with the rds files and results/) is set by the AGENCRNA_ROOT environment variable; see configs/paths.example.env
PROJECT_ROOT <- Sys.getenv("AGENCRNA_ROOT")
if (!nzchar(PROJECT_ROOT)) stop("Please set the AGENCRNA_ROOT environment variable first")

library(dplyr)
obj <- readRDS(file.path(PROJECT_ROOT, "rerun/08_reassembly/results/final_annotated_obj.rds"))
md <- obj@meta.data
rm(obj); gc()

cat("=== Number of exp_names per personid (should be close to 1) ===\n")
pe <- md %>% distinct(personid, exp_names) %>% count(personid, name="n_exp_per_donor")
print(table(pe$n_exp_per_donor))

cat("\n=== For each exp_names, number of personid ===\n")
ep <- md %>% distinct(personid, exp_names) %>% count(exp_names, name="n_donors_per_exp")
print(as.data.frame(ep))

cat("\n=== exp_names equals the numeric prefix of personid? (spot check) ===\n")
chk <- md %>% distinct(personid, exp_names) %>%
  mutate(prefix = sub("_.*", "", personid), match = (prefix == exp_names))
print(table(chk$match))
print(head(chk[!chk$match, ], 10))

cat("\n=== For each personid, number of matching sample_names(SRR run) ===\n")
ps <- md %>% distinct(personid, sample_names) %>% count(personid, name="n_sample_per_donor")
print(table(ps$n_sample_per_donor))

cat("\n=== sample_names(SRR) to exp_names mapping (does each SRR run belong to only 1 exp_names?) ===\n")
se <- md %>% distinct(sample_names, exp_names) %>% count(sample_names, name="n_exp_per_sample")
print(table(se$n_exp_per_sample))
