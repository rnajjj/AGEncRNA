# 1) Fix the Chinese encoding problem of the 4 CSV files in final_ncRNA_candidate_summary:
#    base R's write.csv(fileEncoding="UTF-8") does not add a UTF-8 BOM on Windows,
#    so Excel and similar software read it by default with the system code page (GBK), garbling the Chinese text. Switched to readr::write_excel_csv(),
#    which writes a UTF-8 BOM automatically so that Windows/Excel recognize it correctly.
# 2) For each of the 19 candidate ncRNAs with FDR<0.05, draw an "expression vs age" scatter plot:
#    donor-level logCPM (TMM-normalized, without batch correction - deliberately left in the raw state, with points colored by batch,
#    so that the fact that "batch and age are highly confounded" is directly visible in the plot instead of being hidden by corrected data),
#    x axis actual age (years), y axis logCPM, color by batch (exp_names, sorted by the mean age of donors within the batch and
#    mapped to a continuous viridis color scale so that the correspondence between batch and age is easy to see), with a linear trend line overlaid.

# Data root (original workspace with the rds files and results/) is set by the AGENCRNA_ROOT environment variable; see configs/paths.example.env
PROJECT_ROOT <- Sys.getenv("AGENCRNA_ROOT")
if (!nzchar(PROJECT_ROOT)) stop("Please set the AGENCRNA_ROOT environment variable first")

suppressPackageStartupMessages({
  library(edgeR)
  library(ggplot2)
  library(readr)
  library(ragg)
})

# Chinese font rendering fix: the default PNG device + default font on some Chinese characters (e.g. the characters for "up"/"sex"/"local smoothing")
# fail to render (no error, characters are silently dropped), so the ragg::agg_png device is used with the locally installed
# Microsoft YaHei font specified explicitly, together with theme(text=element_text(family=...)) to force all text to use this font.
CJK_FONT <- "Microsoft YaHei"
theme_set(theme_bw(base_size = 12, base_family = CJK_FONT))

out_dir <- file.path(PROJECT_ROOT, "rerun/09_aging_ncRNA/results/final_ncRNA_candidate_summary")
plot_dir <- file.path(out_dir, "FDR0.05_age_trend_plots")
dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)

# --- Step 1: fix encoding ---
csv_files <- c("FDR0.05_ncRNA\u57fa\u56e0\u6e05\u5355.csv", "FDR0.25_ncRNA\u57fa\u56e0\u6e05\u5355.csv",
               "FDR0.05_ncRNA\u76f8\u5173mRNA\u57fa\u56e0\u660e\u7ec6.csv", "FDR0.25_ncRNA\u76f8\u5173mRNA\u57fa\u56e0\u660e\u7ec6.csv")
for (fn in csv_files) {
  path <- file.path(out_dir, fn)
  df <- read.csv(path, check.names = FALSE, fileEncoding = "UTF-8")
  write_excel_csv(df, path)
  cat("Encoding fixed:", fn, "\n")
}

# --- Step 2: plotting ---
raw <- readRDS(file.path(PROJECT_ROOT, "rerun/09_aging_ncRNA/results/pseudobulk/pseudobulk_all.rds"))
pseudobulk_list <- raw$pseudobulk
donor_meta_list <- raw$donor_meta
MIN_CELLS_PER_DONOR <- 20

cand005 <- read.csv(file.path(out_dir, "FDR0.05_ncRNA\u57fa\u56e0\u6e05\u5355.csv"), check.names = FALSE, fileEncoding = "UTF-8")
cat("\nNumber of candidate ncRNAs to plot:", nrow(cand005), "\n\n")

units <- unique(cand005[["\u7ec6\u80de\u7c7b\u578b"]])

for (u in units) {
  pb <- pseudobulk_list[[u]]
  dm <- donor_meta_list[[u]]
  keep <- dm$gender %in% c("F", "M") & dm$n_cells >= MIN_CELLS_PER_DONOR
  dm2 <- dm[keep, ]
  dm2$Sex <- factor(dm2$gender, levels = c("F", "M"))
  dm2$age_c <- dm2$age - mean(dm2$age)
  dm2$exp_names <- factor(dm2$exp_names)
  pb2 <- pb[, dm2$personid, drop = FALSE]

  y <- DGEList(counts = pb2)
  # Use the same filterByExpr design matrix as scripts 19/27 to keep the gene filtering criteria consistent,
  # avoiding candidate ncRNAs being missed because a simpler formula is used here
  design_full <- model.matrix(~ age_c + Sex + exp_names, data = dm2)
  keep_genes <- filterByExpr(y, design = design_full)
  y <- y[keep_genes, , keep.lib.sizes = FALSE]
  y <- calcNormFactors(y, method = "TMM")
  logcpm <- cpm(y, log = TRUE)

  batch_mean_age <- sort(tapply(dm2$age, dm2$exp_names, mean))
  dm2$batch_ordered <- factor(dm2$exp_names, levels = names(batch_mean_age))

  unit_tag <- gsub("[^A-Za-z0-9]+", "_", u)
  genes_this_unit <- cand005[["ncRNA\u57fa\u56e0"]][cand005[["\u7ec6\u80de\u7c7b\u578b"]] == u]

  for (g in genes_this_unit) {
    if (!(g %in% rownames(logcpm))) {
      cat("[skipped, not in expression matrix]", u, g, "\n")
      next
    }
    row <- cand005[cand005[["\u7ec6\u80de\u7c7b\u578b"]] == u & cand005[["ncRNA\u57fa\u56e0"]] == g, ]
    fdr_val <- row[["FDR"]][1]
    trend_val <- row[["\u5e74\u9f84\u53d8\u5316\u8d8b\u52bf"]][1]

    plot_df <- data.frame(age = dm2$age, expr = as.numeric(logcpm[g, ]), batch = dm2$batch_ordered)

    p <- ggplot(plot_df, aes(x = age, y = expr)) +
      geom_point(aes(color = as.integer(batch)), size = 2.5, alpha = 0.85) +
      geom_smooth(aes(linetype = "Linear trend (lm)"), method = "lm", se = FALSE,
                  color = "black", linewidth = 0.6, formula = y ~ x) +
      geom_smooth(aes(linetype = "Local smoothing (LOESS)"), method = "loess", se = TRUE,
                  span = 1, color = "steelblue", fill = "steelblue", alpha = 0.15,
                  linewidth = 0.7, formula = y ~ x) +
      scale_linetype_manual(name = NULL, values = c("Linear trend (lm)" = "dashed", "Local smoothing (LOESS)" = "solid")) +
      scale_color_viridis_c(name = "Batch\n(sorted by\nmean batch age)") +
      labs(title = paste0(g, "  (", u, ")"),
           subtitle = paste0("FDR=", signif(fdr_val, 3), "   ", trend_val, "   point color=batch (no batch correction)",
                              "\nDashed line = linear fit  solid line + shading = LOESS local smoothing",
                              "\nNote: neither is batch-corrected, so the curvature may also come from batch structure and does not indicate a confirmed nonlinear biological effect"),
           x = "Age (years)", y = "logCPM") +
      theme(plot.subtitle = element_text(size = 8, color = "grey30"), legend.position = "right")

    fname <- paste0(unit_tag, "_", gsub("[^A-Za-z0-9.-]+", "_", g), "_age_trend.png")
    ggsave(file.path(plot_dir, fname), p, width = 7, height = 5.3, dpi = 150, device = ragg::agg_png)
    cat("Saved:", fname, "\n")
  }
}

cat("\nAll plots saved to:", plot_dir, "\nDone.\n")
