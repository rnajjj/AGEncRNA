# 第10步(任务1/A)：如果头部lncRNA的"广谱显著"是被核糖体产能/翻译活跃度这个中间
# 变量驱动的，那关联强度应该跟"这个通路多依赖快速翻译"挂钩——依赖翻译多的通路
# (如OXPHOS、MYC靶基因、蛋白分泌)关联该强，不依赖翻译的通路(如纯转录/表观调控、
# 免疫信号通路)关联该弱。本脚本检验这个预测是否成立。
#
# 翻译依赖度定义(固定的、不依赖本数据集的外部注释，避免循环论证)：每个Hallmark
# 通路的基因集跟GOBP_CYTOPLASMIC_TRANSLATION(细胞质翻译核心机器基因集)的重合比例
# (Jaccard指数)，纯粹是基因集注释层面的属性，不涉及任何donor层面的表达量计算。
#
# 关联强度：复用07号脚本已经算好的real_lncRNA_pathway.csv(全部单元、全部lncRNA、
# 全部通路都测过)，对每个目标lncRNA、每个通路，取跨11个单元的|spearman_r|中位数，
# 得到一个长度=通路数的向量，再跟通路的翻译依赖度做Spearman相关(n=50个通路)。
#
# 判断标准：若关联强度与翻译依赖度显著正相关→支持"核糖体产能"这个中间变量假说；
# 若无关/很弱→说明"广谱显著"不是靠这个机制，倾向于任务4已经提示的"更平淡的解释"
# (比如lncRNA本身丰度/统计功效效应)。

# 数据根目录（原始工作区，含 rds 与 results/）由环境变量 AGENCRNA_ROOT 指定，见 configs/paths.example.env
PROJECT_ROOT <- Sys.getenv("AGENCRNA_ROOT")
if (!nzchar(PROJECT_ROOT)) stop("请先设置环境变量 AGENCRNA_ROOT")

suppressPackageStartupMessages({
  library(msigdbr)
  library(dplyr)
})

TARGET_LNCRNA <- c("ZFAS1", "SNHG6", "SNHG7", "DANCR", "GAS5", "NEAT1",
                    "SNHG3", "SNHG5", "SNHG12")
TRANSLATION_REF_GS <- "GOBP_CYTOPLASMIC_TRANSLATION"

PROGRESS_FILE <- file.path(PROJECT_ROOT, "corre_test/logs/10_progress.txt")
write_progress <- function(msg) {
  cat(sprintf("[%s] %s\n", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), msg),
      file = PROGRESS_FILE, append = TRUE)
}
cat("", file = PROGRESS_FILE)
write_progress("脚本启动")

# 1. Hallmark通路基因集 + 翻译参照基因集
hallmark <- msigdbr(species = "Homo sapiens", collection = "H")
pathway_list <- split(hallmark$gene_symbol, hallmark$gs_name)

gobp <- msigdbr(species = "Homo sapiens", collection = "C5", subcollection = "GO:BP")
translation_genes <- unique(gobp$gene_symbol[gobp$gs_name == TRANSLATION_REF_GS])
write_progress(sprintf("翻译参照基因集%s: %d个基因", TRANSLATION_REF_GS, length(translation_genes)))

# 2. 每个Hallmark通路的翻译依赖度(Jaccard指数，纯基因集属性，不依赖本数据)
jaccard <- function(a, b) length(intersect(a, b)) / length(union(a, b))
translation_dependency <- sapply(pathway_list, function(g) jaccard(g, translation_genes))
dep_tbl <- data.frame(pathway = names(translation_dependency),
                       translation_dependency = translation_dependency)
write.csv(dep_tbl, file.path(PROJECT_ROOT, "corre_test/results/pathway_correlation/pathway_translation_dependency.csv"),
          row.names = FALSE)
write_progress(sprintf("50个Hallmark通路翻译依赖度算完，范围%.4f-%.4f", min(translation_dependency), max(translation_dependency)))

# 3. 汇总07号脚本的全部真实分析结果(只读一次，内存里筛选目标基因)
pathway_dir <- file.path(PROJECT_ROOT, "corre_test/results/pathway_correlation")
real_files <- list.files(pathway_dir, pattern = "_real_lncRNA_pathway\\.csv$", full.names = TRUE)
write_progress(sprintf("开始读取%d个单元的真实分析结果", length(real_files)))

target_rows <- list()
for (f in real_files) {
  df <- read.csv(f)
  df_sub <- df[df$lncRNA_gene %in% TARGET_LNCRNA, ]
  if (nrow(df_sub) > 0) target_rows[[f]] <- df_sub
}
all_target <- do.call(rbind, target_rows)
write_progress(sprintf("目标lncRNA相关记录汇总完成: %d行", nrow(all_target)))

# 4. 每个lncRNA x 每个通路，取跨单元|r|中位数
agg <- all_target %>%
  group_by(lncRNA_gene, pathway) %>%
  summarise(median_abs_r = median(abs(spearman_r)), n_units = n(), .groups = "drop") %>%
  left_join(dep_tbl, by = "pathway")

write.csv(agg, file.path(pathway_dir, "translation_dependency_check_data.csv"), row.names = FALSE)

# 5. 对每个目标lncRNA，跨通路做Spearman(median_abs_r vs translation_dependency)
test_rows <- list()
for (g in TARGET_LNCRNA) {
  sub <- agg[agg$lncRNA_gene == g, ]
  if (nrow(sub) < 10) next
  ct <- cor.test(sub$median_abs_r, sub$translation_dependency, method = "spearman", exact = FALSE)
  test_rows[[g]] <- data.frame(lncRNA_gene = g, n_pathways = nrow(sub),
                                spearman_rho = unname(ct$estimate), p_value = ct$p.value)
}
result_tbl <- do.call(rbind, test_rows)
result_tbl$FDR <- p.adjust(result_tbl$p_value, method = "BH")
result_tbl <- result_tbl[order(result_tbl$p_value), ]
write.csv(result_tbl, file.path(pathway_dir, "translation_dependency_test_results.csv"), row.names = FALSE)

write_progress("全部完成")

summary_txt <- file.path(pathway_dir, "translation_dependency_summary_readable.txt")
sink(summary_txt, split = TRUE)
cat("=== 关联强度(|r|中位数) vs 通路翻译依赖度(Jaccard) 的Spearman相关 ===\n")
cat("(rho>0且显著 = 支持'翻译/核糖体产能'中间变量假说)\n\n")
print(result_tbl, row.names = FALSE)
cat("\n完成。\n")
sink()
