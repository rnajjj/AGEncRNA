# For each of the 19 (candidate ncRNA x cell type) records with FDR<0.05, draw one "histogram of the distribution of
# Spearman correlation coefficients between that ncRNA and all background mRNA genes", used to visually judge whether there is a natural cutoff, replacing the arbitrary setting of Top200 or
# a fixed |r| threshold.
# The computation (residualization / background gene definition) is exactly the same as the final version of script 27:
#   removeBatchEffect(batch=exp_names, batch2=Sex, design=~age_c) protects the age signal,
#   background genes = protein_coding, excluding XIST+chrY.
# Two reference lines are marked on the plot:
#   black dashed line = Top200 cutoff computed by script 27 (for that ncRNA, the 200th-largest |r|)
#   red dashed line = median cutoff of the permutation null distribution (median of the |r| ranked 200th after shuffling labels 1000 times for that ncRNA)
#   The gap between the two lines intuitively shows how much stronger the "200th-ranked true correlation" is than the "200th-ranked pure noise".

# Data root (original workspace with the rds files and results/) is set by the AGENCRNA_ROOT environment variable; see configs/paths.example.env
PROJECT_ROOT <- Sys.getenv("AGENCRNA_ROOT")
if (!nzchar(PROJECT_ROOT)) stop("Please set the AGENCRNA_ROOT environment variable first")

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

cand005 <- read.csv(file.path(out_dir, "FDR0.05_ncRNA\u57fa\u56e0\u6e05\u5355.csv"), check.names = FALSE, fileEncoding = "UTF-8")

annot <- read.csv(file.path(PROJECT_ROOT, "rerun/09_aging_ncRNA/results/ncRNA_annotation/gene_biotype_annotation_full.csv"))
protein_coding_genes <- unique(annot$query_gene[annot$gene_biotype == "protein_coding"])
sexchr <- read.csv(file.path(PROJECT_ROOT, "rerun/09_aging_ncRNA/results/ncRNA_annotation/sex_chromosome_genes.csv"))
chrY_genes <- unique(sexchr$gene_name[sexchr$seqnames == "Y"])
protein_coding_genes <- setdiff(protein_coding_genes, unique(c("XIST", chrY_genes)))

raw <- readRDS(file.path(PROJECT_ROOT, "rerun/09_aging_ncRNA/results/pseudobulk/pseudobulk_all.rds"))
pseudobulk_list <- raw$pseudobulk
donor_meta_list <- raw$donor_meta

units <- unique(cand005[["\u7ec6\u80de\u7c7b\u578b"]])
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
  genes_this_unit <- cand005[["ncRNA\u57fa\u56e0"]][cand005[["\u7ec6\u80de\u7c7b\u578b"]] == u]

  for (g in genes_this_unit) {
    if (!(g %in% rownames(logcpm_resid))) next
    y_vec <- as.numeric(logcpm_resid[g, ])
    r_vec <- as.numeric(cor(X, y_vec, method = "spearman", use = "pairwise.complete.obs"))
    r_vec <- r_vec[!is.na(r_vec)]

    row <- cand005[cand005[["\u7ec6\u80de\u7c7b\u578b"]] == u & cand005[["ncRNA\u57fa\u56e0"]] == g, ]
    fdr_val <- row[["FDR"]][1]
    top200_cutoff <- row[["Top200\u76f8\u5173\u7cfb\u6570\u622a\u65ad\u503c(\u89c2\u6d4b)"]][1]
    null_cutoff <- row[["\u7f6e\u6362\u68c0\u9a8c\u96f6\u5206\u5e03\u4e2d\u4f4d\u6570\u622a\u65ad\u503c"]][1]

    all_full_corr[[paste(u, g)]] <- data.frame(analysis_unit = u, ncRNA_gene = g, spearman_r = r_vec)

    plot_df <- data.frame(r = r_vec)
    p <- ggplot(plot_df, aes(x = r)) +
      geom_histogram(bins = 60, fill = "grey70", color = "grey40", linewidth = 0.2) +
      geom_vline(xintercept = c(top200_cutoff, -top200_cutoff), color = "black", linetype = "dashed", linewidth = 0.6) +
      geom_vline(xintercept = c(null_cutoff, -null_cutoff), color = "firebrick", linetype = "dashed", linewidth = 0.6) +
      labs(title = paste0(g, "  (", u, ")  —  correlation distribution with ", length(mrna_bg), " background mRNA genes"),
           subtitle = paste0("FDR=", signif(fdr_val, 3),
                              "   black dashed=Top200 cutoff (±", round(top200_cutoff, 3), ")",
                              "   red dashed=median cutoff of permutation null (±", round(null_cutoff, 3), ")"),
           x = "Spearman correlation coefficient r", y = "Number of genes") +
      theme(plot.subtitle = element_text(size = 8, color = "grey30"))

    fname <- paste0(unit_tag, "_", gsub("[^A-Za-z0-9.-]+", "_", g), "_corr_histogram.png")
    ggsave(file.path(hist_dir, fname), p, width = 7, height = 5, dpi = 150, device = ragg::agg_png)
    cat("Saved:", fname, "\n")
  }
}

full_corr_tbl <- do.call(rbind, all_full_corr)
write.csv(full_corr_tbl, file.path(out_dir, "FDR0.05_ncRNA\u5b8c\u6574\u76f8\u5173\u7cfb\u6570\u5206\u5e03.csv"), row.names = FALSE, fileEncoding = "UTF-8")

cat("\nFull correlation data saved to FDR0.05_ncRNA\u5b8c\u6574\u76f8\u5173\u7cfb\u6570\u5206\u5e03.csv, histograms saved to", hist_dir, "\nDone.\n")
