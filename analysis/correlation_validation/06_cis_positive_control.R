# MVP方案第0/1步（合并执行）：cis阳性对照 + 表达匹配的诚实阴性对照。
#
# 背景：单基因trans分析(04号脚本)显示真实分析与阴性对照几乎无法区分，专家意见排查后
# 判定：(1)置换检验的零分布本身被"捐献者层面共享潜在因子"污染，不可信；(2)此前的
# 阴性对照(随机抽mRNA当假lncRNA)没做表达量匹配，mRNA整体表达/检出率远高于lncRNA，
# 对照天然偏高，会制造"真实<对照"的假象。
#
# 本脚本目的：用候选数天然很小的cis关系(lncRNA上下游±1Mb内的mRNA)做一次"体检"，
# 同时用表达匹配的诚实阴性对照(而非纯随机对照)，回答：这批数据在当前样本量下，
# 到底有没有能力测出任何lncRNA-mRNA关系？
# - 若cis都测不出信号：数据在这个样本量下没有回答这类问题的能力，如实报告局限性
# - 若cis有信号：说明有先验关系强、候选少的场景是能测出来的，为后续trans/通路层面
#   分析的方法选择提供依据
#
# 方法：
# 1. 用EnsDb.Hsapiens.v86查全部基因的染色体位置(chr/start/end)
# 2. 对每个分析单元、每个lncRNA，找同一条染色体上、基因中点距离lncRNA中点±1Mb内的
#    mRNA背景基因，作为cis候选(候选数预期个位数到十几个，天然远小于trans的几千上万)
# 3. 表达匹配的阴性对照：对每个lncRNA，按平均logCPM表达量分位数分箱，从"表达水平相近
#    但不在cis窗口内"的mRNA里抽取与cis候选数量相同的decoy，作为该lncRNA的trans对照
# 4. 因为候选数已经很小(不是"挑最强的那一个"这种winner's curse操作)，改用逐对
#    Spearman相关+理论p值(cor.test)，不再需要置换检验(此前置换检验的零分布本身
#    被污染，理论p值在候选数小、非"挑最优"的场景下反而更干净)，跨全部cis pair做
#    BH FDR校正
# 5. 对比：cis候选的FDR<0.05比例/|r|分布 vs 表达匹配trans对照的FDR<0.05比例/|r|分布
#    (Wilcoxon检验两组|r|分布是否有显著差异)

# 数据根目录（原始工作区，含 rds 与 results/）由环境变量 AGENCRNA_ROOT 指定，见 configs/paths.example.env
PROJECT_ROOT <- Sys.getenv("AGENCRNA_ROOT")
if (!nzchar(PROJECT_ROOT)) stop("请先设置环境变量 AGENCRNA_ROOT")

suppressPackageStartupMessages({
  library(EnsDb.Hsapiens.v86)
  library(edgeR)
  library(limma)
  library(dplyr)
})

set.seed(20260902)
CIS_WINDOW <- 1e6  # ±1Mb
N_EXPR_BINS <- 20
PROGRESS_FILE <- file.path(PROJECT_ROOT, "corre_test/logs/06_progress.txt")
write_progress <- function(msg) {
  cat(sprintf("[%s] %s\n", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), msg),
      file = PROGRESS_FILE, append = TRUE)
}
cat("", file = PROGRESS_FILE)
write_progress("脚本启动")

# 1. 基因坐标
edb <- EnsDb.Hsapiens.v86
gr <- genes(edb, columns = c("gene_id", "gene_name"))
coord_df <- data.frame(
  gene_name = gr$gene_name, gene_id = gr$gene_id,
  chr = as.character(GenomicRanges::seqnames(gr)),
  start = GenomicRanges::start(gr), end = GenomicRanges::end(gr)
)
coord_df$mid <- (coord_df$start + coord_df$end) / 2
# 同名symbol对应多个位点时，坐标本身就是歧义的，这里保留全部，匹配时按"任一位点落入窗口"处理
write_progress(sprintf("基因坐标查询完成，共%d条记录(含同名多位点)", nrow(coord_df)))

res_dir <- file.path(PROJECT_ROOT, "corre_test/results/clean_residuals")
out_dir <- file.path(PROJECT_ROOT, "corre_test/results/cis_control")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

units_summary <- read.csv(file.path(PROJECT_ROOT, "corre_test/results/clean_residuals_summary.csv"))
units <- units_summary$analysis_unit

raw <- readRDS(file.path(PROJECT_ROOT, "rerun/09_aging_ncRNA/results/pseudobulk/pseudobulk_all.rds"))

master_rows <- list()

for (u_i in seq_along(units)) {
  u <- units[u_i]
  unit_tag <- gsub("[^A-Za-z0-9]+", "_", u)
  write_progress(sprintf("===== 开始单元 %d/%d: %s =====", u_i, length(units), u))

  resid_mat <- readRDS(file.path(res_dir, paste0(unit_tag, "_residuals.rds")))
  gl <- readRDS(file.path(res_dir, paste0(unit_tag, "_gene_lists.rds")))
  mrna_genes <- gl$mrna_genes
  lncrna_genes <- gl$lncrna_genes
  dm2 <- gl$donor_meta

  # 重新算一版mean logCPM(检出率过滤前的filterByExpr产物没保留均值，这里轻量重算，
  # 不涉及置换，很快)，用于表达匹配分箱
  pb2 <- raw$pseudobulk[[u]][, dm2$personid, drop = FALSE]
  y <- DGEList(counts = pb2, samples = dm2)
  keep_g <- rownames(pb2) %in% rownames(resid_mat)
  y <- y[keep_g, , keep.lib.sizes = FALSE]
  y <- calcNormFactors(y, method = "TMM")
  mean_logcpm <- rowMeans(cpm(y, log = TRUE))

  mrna_expr <- mean_logcpm[mrna_genes]
  mrna_bin <- cut(rank(mrna_expr), breaks = N_EXPR_BINS, labels = FALSE)
  names(mrna_bin) <- mrna_genes

  cis_rows <- list()
  decoy_rows <- list()
  n_lncrna_with_cis <- 0

  for (g in lncrna_genes) {
    g_coord <- coord_df[coord_df$gene_name == g, ]
    if (nrow(g_coord) == 0) next

    cis_candidates <- character(0)
    for (k in seq_len(nrow(g_coord))) {
      same_chr <- coord_df$gene_name[coord_df$chr == g_coord$chr[k]]
      cand <- coord_df[coord_df$chr == g_coord$chr[k] &
                          abs(coord_df$mid - g_coord$mid[k]) <= CIS_WINDOW, "gene_name"]
      cis_candidates <- union(cis_candidates, cand)
    }
    cis_candidates <- intersect(cis_candidates, mrna_genes)
    cis_candidates <- setdiff(cis_candidates, g)
    if (length(cis_candidates) == 0) next
    n_lncrna_with_cis <- n_lncrna_with_cis + 1

    # 表达匹配decoy(修正版，2026-09-02)：第一版按lncRNA自身表达量分箱选decoy，
    # 导致decoy系统性偏向低表达/稀疏mRNA(因为lncRNA普遍比mRNA低表达)，而稀疏基因
    # 之间容易因并列值(ties)多而虚高相关系数，跟基因是否离得近无关——这会人为
    # 抬高decoy组、制造"decoy>cis"的假象(第一版结果已作废，见change_test.log)。
    # 改为给每一个cis候选mRNA单独找一个表达量相近的decoy(而非按lncRNA表达量选)，
    # 保证两组比较的是"同样表达水平下，离得近 vs 随机挑"，去掉表达水平这个混杂维度。
    decoy_set <- character(0)
    for (m in cis_candidates) {
      m_bin <- mrna_bin[m]
      pool <- setdiff(names(mrna_bin)[mrna_bin == m_bin], c(cis_candidates, decoy_set))
      if (length(pool) == 0) {
        pool <- setdiff(names(mrna_bin)[abs(mrna_bin - m_bin) <= 1], c(cis_candidates, decoy_set))
      }
      if (length(pool) == 0) next
      decoy_set <- c(decoy_set, sample(pool, 1))
    }
    if (length(decoy_set) < length(cis_candidates)) next  # 极少数情况凑不齐等量decoy，跳过该lncRNA保证两组样本量严格相等

    y_vec <- resid_mat[g, ]
    for (m in cis_candidates) {
      ct <- cor.test(y_vec, resid_mat[m, ], method = "spearman", exact = FALSE)
      cis_rows[[length(cis_rows) + 1]] <- data.frame(
        analysis_unit = u, lncRNA_gene = g, mRNA_gene = m,
        spearman_r = ct$estimate, p_value = ct$p.value, relation = "cis"
      )
    }
    for (m in decoy_set) {
      ct <- cor.test(y_vec, resid_mat[m, ], method = "spearman", exact = FALSE)
      decoy_rows[[length(decoy_rows) + 1]] <- data.frame(
        analysis_unit = u, lncRNA_gene = g, mRNA_gene = m,
        spearman_r = ct$estimate, p_value = ct$p.value, relation = "expr_matched_decoy"
      )
    }
  }

  if (length(cis_rows) == 0) {
    write_progress(sprintf("%s: 没有任何lncRNA找到cis候选，跳过", u))
    next
  }

  cis_tbl <- do.call(rbind, cis_rows)
  decoy_tbl <- do.call(rbind, decoy_rows)
  cis_tbl$FDR <- p.adjust(cis_tbl$p_value, method = "BH")
  decoy_tbl$FDR <- p.adjust(decoy_tbl$p_value, method = "BH")

  combined <- rbind(cis_tbl, decoy_tbl)
  write.csv(combined, file.path(out_dir, paste0(unit_tag, "_cis_vs_decoy.csv")), row.names = FALSE)

  wilcox_p <- tryCatch(
    wilcox.test(abs(cis_tbl$spearman_r), abs(decoy_tbl$spearman_r))$p.value,
    error = function(e) NA
  )

  n_fdr_cis <- sum(cis_tbl$FDR < 0.05)
  n_fdr_decoy <- sum(decoy_tbl$FDR < 0.05)

  write_progress(sprintf("===== 完成单元 %d/%d: %s | %d个lncRNA有cis候选, cis pair=%d(FDR<0.05=%d, %.1f%%, |r|中位数=%.3f) | decoy pair=%d(FDR<0.05=%d, %.1f%%, |r|中位数=%.3f) | Wilcoxon p=%.2e =====",
                          u_i, length(units), u, n_lncrna_with_cis,
                          nrow(cis_tbl), n_fdr_cis, 100 * n_fdr_cis / nrow(cis_tbl), median(abs(cis_tbl$spearman_r)),
                          nrow(decoy_tbl), n_fdr_decoy, 100 * n_fdr_decoy / nrow(decoy_tbl), median(abs(decoy_tbl$spearman_r)),
                          wilcox_p))

  master_rows[[u]] <- data.frame(
    analysis_unit = u, n_lncRNA_with_cis = n_lncrna_with_cis,
    n_cis_pairs = nrow(cis_tbl), cis_pct_FDR_lt_0.05 = round(100 * n_fdr_cis / nrow(cis_tbl), 2),
    cis_median_abs_r = round(median(abs(cis_tbl$spearman_r)), 3),
    n_decoy_pairs = nrow(decoy_tbl), decoy_pct_FDR_lt_0.05 = round(100 * n_fdr_decoy / nrow(decoy_tbl), 2),
    decoy_median_abs_r = round(median(abs(decoy_tbl$spearman_r)), 3),
    wilcox_p_cis_vs_decoy = wilcox_p
  )
}

master_tbl <- do.call(rbind, master_rows)
write.csv(master_tbl, file.path(out_dir, "master_summary_cis_vs_decoy.csv"), row.names = FALSE)
write_progress("全部完成")

summary_txt <- file.path(out_dir, "master_summary_readable.txt")
sink(summary_txt, split = TRUE)
cat("=== cis阳性对照 vs 表达匹配阴性对照 汇总 ===\n")
print(master_tbl, row.names = FALSE)
cat("\n完成。\n")
sink()
