# 阶段8 ncRNA专项分析——整理最终候选ncRNA名单及其伙伴mRNA基因，供用户保存/存档。
# 数据来源：27号脚本最终版(已完成3轮修复：Sex残差化、剔除性别标志基因、
#   removeBatchEffect加design=~age_c保护年龄信号)的Top200伙伴基因结果。
# 输出4个文件：FDR<0.05和FDR<0.25各一份"ncRNA清单"(一行一个ncRNA)+一份"伙伴基因明细"
#   (一行一对ncRNA-mRNA)。FDR<0.25为全集(含FDR<0.05在内)，FDR<0.05为其子集。

# 数据根目录（原始工作区，含 rds 与 results/）由环境变量 AGENCRNA_ROOT 指定，见 configs/paths.example.env
PROJECT_ROOT <- Sys.getenv("AGENCRNA_ROOT")
if (!nzchar(PROJECT_ROOT)) stop("请先设置环境变量 AGENCRNA_ROOT")

partners_dir <- file.path(PROJECT_ROOT, "rerun/09_aging_ncRNA/results/ncRNA_mRNA_partners")
out_dir <- file.path(PROJECT_ROOT, "rerun/09_aging_ncRNA/results/final_ncRNA_candidate_summary")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

partner_files <- list.files(partners_dir, pattern = "_partners_top200\\.csv$", full.names = TRUE)
all_partners <- do.call(rbind, lapply(partner_files, read.csv))

# --- ncRNA清单(一行一个候选，去重) ---
ncrna_list <- unique(all_partners[, c("analysis_unit", "ncRNA_gene", "tier", "FDR_ncRNA_subset",
                                        "observed_top200_cutoff", "null_median_cutoff", "perm_p")])
ncrna_list <- ncrna_list[order(ncrna_list$FDR_ncRNA_subset), ]
colnames(ncrna_list) <- c("细胞类型", "ncRNA基因", "档位(high_confidence=FDR小于0.05, exploratory=FDR小于0.25)",
                           "FDR", "Top200相关系数截断值(观测)", "置换检验零分布中位数截断值", "置换检验经验p值")

# --- 伙伴基因明细(一行一对ncRNA-mRNA) ---
partners_detail <- all_partners[, c("analysis_unit", "ncRNA_gene", "tier", "FDR_ncRNA_subset",
                                      "mRNA_gene", "spearman_r", "rank", "perm_p")]
partners_detail <- partners_detail[order(partners_detail$analysis_unit, partners_detail$FDR_ncRNA_subset, partners_detail$rank), ]
colnames(partners_detail) <- c("细胞类型", "ncRNA基因", "档位", "FDR", "相关mRNA基因", "Spearman相关系数", "相关性排名(1-200)", "该ncRNA置换检验经验p值")

# --- 拆分FDR<0.05 / FDR<0.25两档 ---
list_005 <- ncrna_list[ncrna_list$FDR < 0.05, ]
list_025 <- ncrna_list  # 全部候选本身就是FDR<0.25筛出来的(26/27号脚本口径)
detail_005 <- partners_detail[partners_detail$FDR < 0.05, ]
detail_025 <- partners_detail  # 同上，全部即为FDR<0.25全集

write.csv(list_005, file.path(out_dir, "FDR0.05_ncRNA基因清单.csv"), row.names = FALSE, fileEncoding = "UTF-8")
write.csv(detail_005, file.path(out_dir, "FDR0.05_ncRNA相关mRNA基因明细.csv"), row.names = FALSE, fileEncoding = "UTF-8")
write.csv(list_025, file.path(out_dir, "FDR0.25_ncRNA基因清单.csv"), row.names = FALSE, fileEncoding = "UTF-8")
write.csv(detail_025, file.path(out_dir, "FDR0.25_ncRNA相关mRNA基因明细.csv"), row.names = FALSE, fileEncoding = "UTF-8")

cat("FDR<0.05候选ncRNA数:", nrow(list_005), "(伙伴基因条目", nrow(detail_005), "条)\n")
cat("FDR<0.25候选ncRNA数:", nrow(list_025), "(伙伴基因条目", nrow(detail_025), "条)\n")
cat("\n已保存到:", out_dir, "\n完成。\n")
