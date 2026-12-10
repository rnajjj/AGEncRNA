# 第9步：诊断头部lncRNA(ZFAS1/SNHG6/SNHG7/DANCR/GAS5/NEAT1)跨通路的"广谱显著"
# 是否被总UMI数/检出基因数这类全局文库复杂度协变量绑架，还是真实的broad regulator。
#
# 背景：08号脚本汇总发现，按"跨多少个通路稳定复现"排名时，头部lncRNA横跨44-48/50个
# Hallmark通路都"显著"，跨度过广不像特异性调控，怀疑是文库复杂度这类全局协变量的
# 代理。这类争议(类似trans-eQTL hotspot)文献里没有公认的干净解法，只能用本数据做
# 具体诊断：把总UMI数、检出基因数当协变量回归掉，看这几个头部lncRNA跨通路的广谱
# 显著性是消失/大幅萎缩，还是基本不变。
#
# 方法：对每个分析单元，从原始pseudobulk counts算出每个捐献者的总UMI数(library size)
# 和检出基因数(count>0的基因数)作为协变量。对目标lncRNA的表达残差和每个通路打分，
# 各自单独对这两个协变量做线性回归取residuals，再用两边的残差重新做Spearman相关，
# 跟未控制协变量的原始结果对比FDR<0.05比例的变化。
#
# 若控制后FDR<0.05比例大幅萎缩：广谱显著是协变量代理，不是真实broad regulator，
#   应从"头部排名"里摘除，不影响已验证的通路特异性强的那批结论(ZFAS1-OXPHOS等)
# 若控制后依然广泛显著：可能是真实broad regulator，但要更谨慎排查协变量是否控干净

# 数据根目录（原始工作区，含 rds 与 results/）由环境变量 AGENCRNA_ROOT 指定，见 configs/paths.example.env
PROJECT_ROOT <- Sys.getenv("AGENCRNA_ROOT")
if (!nzchar(PROJECT_ROOT)) stop("请先设置环境变量 AGENCRNA_ROOT")

suppressPackageStartupMessages({
  library(msigdbr)
  library(dplyr)
})

TARGET_LNCRNA <- c("ZFAS1", "SNHG6", "SNHG7", "DANCR", "GAS5", "NEAT1")
MIN_PATHWAY_GENES <- 5

PROGRESS_FILE <- file.path(PROJECT_ROOT, "corre_test/logs/09_progress.txt")
write_progress <- function(msg) {
  cat(sprintf("[%s] %s\n", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), msg),
      file = PROGRESS_FILE, append = TRUE)
}
cat("", file = PROGRESS_FILE)
write_progress("脚本启动")

hallmark <- msigdbr(species = "Homo sapiens", collection = "H")
pathway_list <- split(hallmark$gene_symbol, hallmark$gs_name)
write_progress(sprintf("Hallmark通路集加载完成，共%d个通路", length(pathway_list)))

res_dir <- file.path(PROJECT_ROOT, "corre_test/results/clean_residuals")
out_dir <- file.path(PROJECT_ROOT, "corre_test/results/covariate_check")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

units_summary <- read.csv(file.path(PROJECT_ROOT, "corre_test/results/clean_residuals_summary.csv"))
units <- units_summary$analysis_unit

raw <- readRDS(file.path(PROJECT_ROOT, "rerun/09_aging_ncRNA/results/pseudobulk/pseudobulk_all.rds"))

score_pathways <- function(resid_mat, mrna_genes, pathway_list) {
  z <- t(scale(t(resid_mat[mrna_genes, , drop = FALSE])))
  scores <- list()
  kept_pathways <- character(0)
  for (pname in names(pathway_list)) {
    genes_in_bg <- intersect(pathway_list[[pname]], mrna_genes)
    if (length(genes_in_bg) < MIN_PATHWAY_GENES) next
    scores[[pname]] <- colMeans(z[genes_in_bg, , drop = FALSE], na.rm = TRUE)
    kept_pathways <- c(kept_pathways, pname)
  }
  score_mat <- do.call(rbind, scores)
  rownames(score_mat) <- kept_pathways
  score_mat
}

resid_out <- function(v, covar_df) {
  fit <- lm(v ~ log_umi + n_genes, data = covar_df)
  as.numeric(residuals(fit))
}

all_results <- list()

for (u_i in seq_along(units)) {
  u <- units[u_i]
  unit_tag <- gsub("[^A-Za-z0-9]+", "_", u)

  gl <- readRDS(file.path(res_dir, paste0(unit_tag, "_gene_lists.rds")))
  lncrna_genes <- gl$lncrna_genes
  targets_here <- intersect(TARGET_LNCRNA, lncrna_genes)
  if (length(targets_here) == 0) {
    write_progress(sprintf("%s: 目标lncRNA都不在此单元，跳过", u))
    next
  }

  resid_mat <- readRDS(file.path(res_dir, paste0(unit_tag, "_residuals.rds")))
  mrna_genes <- gl$mrna_genes
  dm2 <- gl$donor_meta

  pb_raw <- raw$pseudobulk[[u]][, dm2$personid, drop = FALSE]
  total_umi <- colSums(pb_raw)
  n_genes_detected <- colSums(pb_raw > 0)
  covar_df <- data.frame(log_umi = log2(total_umi), n_genes = n_genes_detected,
                          row.names = dm2$personid)
  covar_df <- covar_df[colnames(resid_mat), , drop = FALSE]

  score_mat <- score_pathways(resid_mat, mrna_genes, pathway_list)
  if (nrow(score_mat) < 5) {
    write_progress(sprintf("%s: 通路数太少，跳过", u))
    next
  }

  score_mat_adj <- t(apply(score_mat, 1, resid_out, covar_df = covar_df))
  colnames(score_mat_adj) <- colnames(score_mat)

  for (g in targets_here) {
    y_vec <- resid_mat[g, rownames(covar_df)]
    y_adj <- resid_out(y_vec, covar_df)

    for (p_i in seq_len(nrow(score_mat))) {
      p <- rownames(score_mat)[p_i]
      ct_raw <- cor.test(y_vec, score_mat[p_i, ], method = "spearman", exact = FALSE)
      ct_adj <- cor.test(y_adj, score_mat_adj[p_i, ], method = "spearman", exact = FALSE)

      all_results[[length(all_results) + 1]] <- data.frame(
        analysis_unit = u, lncRNA_gene = g, pathway = p,
        r_raw = unname(ct_raw$estimate), p_raw = ct_raw$p.value,
        r_adj = unname(ct_adj$estimate), p_adj = ct_adj$p.value
      )
    }
  }
  write_progress(sprintf("完成单元 %d/%d: %s (目标lncRNA: %s)",
                          u_i, length(units), u, paste(targets_here, collapse = ",")))
}

res_tbl <- do.call(rbind, all_results)
res_tbl$FDR_raw <- p.adjust(res_tbl$p_raw, method = "BH")
res_tbl$FDR_adj <- p.adjust(res_tbl$p_adj, method = "BH")
write.csv(res_tbl, file.path(out_dir, "broad_lncRNA_covariate_check.csv"), row.names = FALSE)

summary_tbl <- res_tbl %>%
  group_by(lncRNA_gene) %>%
  summarise(
    n_tests = n(),
    n_units = length(unique(analysis_unit)),
    pct_FDR_raw_sig = round(100 * mean(FDR_raw < 0.05), 1),
    pct_FDR_adj_sig = round(100 * mean(FDR_adj < 0.05), 1),
    median_abs_r_raw = round(median(abs(r_raw)), 3),
    median_abs_r_adj = round(median(abs(r_adj)), 3),
    .groups = "drop"
  ) %>%
  arrange(desc(pct_FDR_raw_sig))

write.csv(summary_tbl, file.path(out_dir, "broad_lncRNA_covariate_check_summary.csv"), row.names = FALSE)
write_progress("全部完成")

summary_txt <- file.path(out_dir, "summary_readable.txt")
sink(summary_txt, split = TRUE)
cat("=== 头部lncRNA 协变量(总UMI数+检出基因数)控制前后对比 ===\n")
print(summary_tbl, row.names = FALSE)
cat("\n完成。\n")
sink()
