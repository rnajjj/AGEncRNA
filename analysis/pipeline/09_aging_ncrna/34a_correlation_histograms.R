# 给FDR<0.05的19条(候选ncRNA x 细胞类型)记录，各画一张"该ncRNA跟全部背景mRNA基因的
# Spearman相关系数分布直方图"，用于目视判断有没有自然的分界点，替代人为设定Top200或
# 固定|r|阈值这类武断做法。
# 计算流程(残差化/背景基因定义)与27号脚本最终版完全一致：
#   removeBatchEffect(batch=exp_names, batch2=Sex, design=~age_c)保护年龄信号，
#   背景基因=protein_coding，剔除XIST+chrY。
# 图上标两条参考线：
#   黑色虚线=27号脚本算出的Top200截断值(该ncRNA排名第200的|r|)
#   红色虚线=置换检验零分布的中位数截断值(该ncRNA打乱标签1000次后，排名第200的|r|中位数)
#   两条线之间的差距，直观反映"真实相关性排名第200的强度"比"纯噪声排名第200的强度"高多少。

# 数据根目录（原始工作区，含 rds 与 results/）由环境变量 AGENCRNA_ROOT 指定，见 configs/paths.example.env
PROJECT_ROOT <- Sys.getenv("AGENCRNA_ROOT")
if (!nzchar(PROJECT_ROOT)) stop("请先设置环境变量 AGENCRNA_ROOT")

suppressPackageStartupMessages({
  library(edgeR)
  library(limma)
  library(ggplot2)
  library(ragg)
})

CJK_FONT <- "Microsoft YaHei"
theme_set(theme_bw(base_size = 12, base_family = CJK_FONT))

MIN_CELLS_PER_DONOR <- 20
out_dir <- file.path(PROJECT_ROOT, "rerun/09_aging_ncRNA/results/final_ncRNA_candidate_summary")
hist_dir <- file.path(out_dir, "FDR0.05_correlation_histograms")
dir.create(hist_dir, recursive = TRUE, showWarnings = FALSE)

cand005 <- read.csv(file.path(out_dir, "FDR0.05_ncRNA基因清单.csv"), check.names = FALSE, fileEncoding = "UTF-8")

annot <- read.csv(file.path(PROJECT_ROOT, "rerun/09_aging_ncRNA/results/ncRNA_annotation/gene_biotype_annotation_full.csv"))
protein_coding_genes <- unique(annot$query_gene[annot$gene_biotype == "protein_coding"])
sexchr <- read.csv(file.path(PROJECT_ROOT, "rerun/09_aging_ncRNA/results/ncRNA_annotation/sex_chromosome_genes.csv"))
chrY_genes <- unique(sexchr$gene_name[sexchr$seqnames == "Y"])
protein_coding_genes <- setdiff(protein_coding_genes, unique(c("XIST", chrY_genes)))

raw <- readRDS(file.path(PROJECT_ROOT, "rerun/09_aging_ncRNA/results/pseudobulk/pseudobulk_all.rds"))
pseudobulk_list <- raw$pseudobulk
donor_meta_list <- raw$donor_meta

units <- unique(cand005[["细胞类型"]])
all_full_corr <- list()

for (u in units) {
  pb <- pseudobulk_list[[u]]
  dm <- donor_meta_list[[u]]
  keep <- dm$gender %in% c("F", "M") & dm$n_cells >= MIN_CELLS_PER_DONOR
  dm2 <- dm[keep, ]
  dm2$Sex <- factor(dm2$gender, levels = c("F", "M"))
  dm2$age_c <- dm2$age - mean(dm2$age)
  dm2$exp_names <- factor(dm2$exp_names)
  pb2 <- pb[, dm2$personid, drop = FALSE]

  y <- DGEList(counts = pb2, samples = dm2)
  design_full <- model.matrix(~ age_c + Sex + exp_names, data = dm2)
  keep_genes <- filterByExpr(y, design = design_full)
  y <- y[keep_genes, , keep.lib.sizes = FALSE]
  y <- calcNormFactors(y, method = "TMM")
  logcpm <- cpm(y, log = TRUE)

  design_age <- model.matrix(~ age_c, data = dm2)
  logcpm_resid <- removeBatchEffect(logcpm, batch = dm2$exp_names, batch2 = dm2$Sex, design = design_age)

  mrna_bg <- intersect(rownames(logcpm_resid), protein_coding_genes)
  X <- t(logcpm_resid[mrna_bg, , drop = FALSE])

  unit_tag <- gsub("[^A-Za-z0-9]+", "_", u)
  genes_this_unit <- cand005[["ncRNA基因"]][cand005[["细胞类型"]] == u]

  for (g in genes_this_unit) {
    if (!(g %in% rownames(logcpm_resid))) next
    y_vec <- as.numeric(logcpm_resid[g, ])
    r_vec <- as.numeric(cor(X, y_vec, method = "spearman", use = "pairwise.complete.obs"))
    r_vec <- r_vec[!is.na(r_vec)]

    row <- cand005[cand005[["细胞类型"]] == u & cand005[["ncRNA基因"]] == g, ]
    fdr_val <- row[["FDR"]][1]
    top200_cutoff <- row[["Top200相关系数截断值(观测)"]][1]
    null_cutoff <- row[["置换检验零分布中位数截断值"]][1]

    all_full_corr[[paste(u, g)]] <- data.frame(analysis_unit = u, ncRNA_gene = g, spearman_r = r_vec)

    plot_df <- data.frame(r = r_vec)
    p <- ggplot(plot_df, aes(x = r)) +
      geom_histogram(bins = 60, fill = "grey70", color = "grey40", linewidth = 0.2) +
      geom_vline(xintercept = c(top200_cutoff, -top200_cutoff), color = "black", linetype = "dashed", linewidth = 0.6) +
      geom_vline(xintercept = c(null_cutoff, -null_cutoff), color = "firebrick", linetype = "dashed", linewidth = 0.6) +
      labs(title = paste0(g, "  (", u, ")  —  与", length(mrna_bg), "个背景mRNA基因的相关系数分布"),
           subtitle = paste0("FDR=", signif(fdr_val, 3),
                              "   黑虚线=Top200截断值(±", round(top200_cutoff, 3), ")",
                              "   红虚线=置换零分布中位数截断值(±", round(null_cutoff, 3), ")"),
           x = "Spearman相关系数 r", y = "基因数") +
      theme(plot.subtitle = element_text(size = 8, color = "grey30"))

    fname <- paste0(unit_tag, "_", gsub("[^A-Za-z0-9.-]+", "_", g), "_corr_histogram.png")
    ggsave(file.path(hist_dir, fname), p, width = 7, height = 5, dpi = 150, device = ragg::agg_png)
    cat("已保存:", fname, "\n")
  }
}

full_corr_tbl <- do.call(rbind, all_full_corr)
write.csv(full_corr_tbl, file.path(out_dir, "FDR0.05_ncRNA完整相关系数分布.csv"), row.names = FALSE, fileEncoding = "UTF-8")

cat("\n完整相关系数数据已存至FDR0.05_ncRNA完整相关系数分布.csv，直方图存至", hist_dir, "\n完成。\n")
