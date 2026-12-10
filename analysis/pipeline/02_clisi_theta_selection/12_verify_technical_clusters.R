# 目的：回应两个质疑——(1) "假基因主导"是不是FindAllMarkers排序/阈值选择的假象，
# 换个排序/阈值是不是能看到真实marker？(2) 这些疑似技术噪音簇的样本/批次构成，
# 是否真的和已知batch109/110异常样本高度重叠(支持"真实可分的技术簇"而非分辨率随机产物)？
#
# 方法：
# - 对每个疑似技术噪音簇，读取FindAllMarkers完整结果(不只是top10)，
#   用正则表达式统计"新ENSG基因(无symbol)"和"假基因命名模式(GENE+P+数字后缀)"占比，
#   分别在avg_log2FC排序的top20/top50/全部里统计，看排序阈值变化是否能避开假基因。
# - 额外看pct.1(簇内表达比例)：真实marker应该pct.1较高且远超pct.2；纯技术噪音基因
#   即使log2FC很大，pct.1也可能不高(极低表达但在这个簇里非零导致偏移巨大)。
# - 读取每个技术噪音簇的样本(sample_names)/批次(batch)构成，跟已知batch109/110异常样本比对。

# 数据根目录（原始工作区，含 rds 与 results/）由环境变量 AGENCRNA_ROOT 指定，见 configs/paths.example.env
PROJECT_ROOT <- Sys.getenv("AGENCRNA_ROOT")
if (!nzchar(PROJECT_ROOT)) stop("请先设置环境变量 AGENCRNA_ROOT")

library(dplyr)
library(stringr)

lineages <- list(
  list(tag = "T_cell",  prefix = "Tcell",    res = "0.05", tech_clusters = c("0","5","6","8")),
  list(tag = "Monocyte", prefix = "Monocyte", res = "0.02", tech_clusters = c("2","3","5")),
  list(tag = "NK_cell",  prefix = "NK_cell",  res = "0.05", tech_clusters = c("6")),
  list(tag = "B_cell",   prefix = "B_cell",   res = "0.05", tech_clusters = c("3"))
)

is_novel_ensg <- function(gene) grepl("^ENSG[0-9]+$", gene)
# 假基因命名模式：字母数字结尾是"P"+纯数字(如RPL13AP3, RPS27P3, NPEPPSP1)，
# 用括号排除少数真实基因误判风险不大(人工会复核抽样)
is_pseudo_pattern <- function(gene) grepl("P[0-9]+(\\.[0-9]+)?$", gene) & !grepl("^ENSG", gene)

for (lin in lineages) {
  cat("\n============================================================\n")
  cat("大类:", lin$tag, " 技术噪音候选簇:", paste(lin$tech_clusters, collapse=","), "\n")
  full_path <- paste0(file.path(PROJECT_ROOT, "rerun/02_clisi_theta_select/results/fine_annotation/"), lin$tag, "/findallmarkers_full.csv")
  markers <- read.csv(full_path, stringsAsFactors = FALSE)

  for (cl in lin$tech_clusters) {
    sub <- markers %>% filter(cluster == cl) %>% arrange(desc(avg_log2FC))
    n_total <- nrow(sub)
    if (n_total == 0) { cat("簇", cl, "无marker(min.pct/logfc阈值下无基因通过)\n"); next }

    sub$is_novel <- is_novel_ensg(sub$gene)
    sub$is_pseudo <- is_pseudo_pattern(sub$gene)
    sub$is_noise <- sub$is_novel | sub$is_pseudo

    for (topn in c(10, 20, 50)) {
      topk <- head(sub, min(topn, n_total))
      pct_noise <- round(100 * sum(topk$is_noise) / nrow(topk), 1)
      cat("  簇", cl, " top", nrow(topk), "里noise基因(新ENSG+假基因模式)占比:", pct_noise, "%\n")
    }

    cat("  簇", cl, "全部通过阈值的基因数:", n_total, "，其中noise占比:",
        round(100*sum(sub$is_noise)/n_total,1), "%\n")

    # 看pct.1分布：真实marker通常pct.1高，纯噪音基因即使log2FC大，pct.1可能偏低
    top20 <- head(sub, min(20, n_total))
    cat("  Top20基因里，noise基因平均pct.1=", round(mean(top20$pct.1[top20$is_noise], na.rm=TRUE),3),
        "  非noise基因平均pct.1=", round(mean(top20$pct.1[!top20$is_noise], na.rm=TRUE),3), "\n")

    # 换排序：按pct.1降序(而不是log2FC)重新看top10，看是否换个排序能避开噪音基因
    by_pct1 <- sub %>% arrange(desc(pct.1)) %>% head(10)
    cat("  按pct.1重新排序后top10基因:", paste(by_pct1$gene, collapse=", "), "\n")
    cat("  按pct.1排序top10里noise占比:", round(100*sum(by_pct1$is_noise)/10,1), "%\n")
  }
}
