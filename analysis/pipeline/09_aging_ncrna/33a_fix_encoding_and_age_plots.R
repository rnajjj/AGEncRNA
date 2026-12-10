# 1) 修复final_ncRNA_candidate_summary里4个CSV文件的中文编码问题：
#    base R的write.csv(fileEncoding="UTF-8")在Windows上不会加UTF-8 BOM，
#    Excel等软件默认按系统代码页(GBK)解读，导致中文乱码。改用readr::write_excel_csv()，
#    会自动写入UTF-8 BOM，Windows/Excel能正确识别。
# 2) 给FDR<0.05的19个候选ncRNA各画一张"表达量-年龄"散点图：
#    donor水平logCPM(TMM归一化，未做批次校正——刻意保留原始状态，用颜色标出批次，
#    让"批次和年龄高度混杂"这个事实在图上直接可见，而不是用校正后的数据掩盖它)，
#    x轴实际年龄(岁)，y轴logCPM，颜色按批次(exp_names，按批次内捐献者平均年龄排序后
#    映射viridis连续色阶，方便看出批次和年龄的对应关系)，叠加一条线性趋势线。

# 数据根目录（原始工作区，含 rds 与 results/）由环境变量 AGENCRNA_ROOT 指定，见 configs/paths.example.env
PROJECT_ROOT <- Sys.getenv("AGENCRNA_ROOT")
if (!nzchar(PROJECT_ROOT)) stop("请先设置环境变量 AGENCRNA_ROOT")

suppressPackageStartupMessages({
  library(edgeR)
  library(ggplot2)
  library(readr)
  library(ragg)
})

# 中文字体渲染修复：默认PNG设备+默认字体在部分中文字符(如"上"/"性"/"局部平滑"等)上
# 渲染缺失(不是报错，是静默丢字)，改用ragg::agg_png设备并显式指定本机已装的
# Microsoft YaHei字体，配合theme(text=element_text(family=...))强制全部文字用这个字体。
CJK_FONT <- "Microsoft YaHei"
theme_set(theme_bw(base_size = 12, base_family = CJK_FONT))

out_dir <- file.path(PROJECT_ROOT, "rerun/09_aging_ncRNA/results/final_ncRNA_candidate_summary")
plot_dir <- file.path(out_dir, "FDR0.05_age_trend_plots")
dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)

# --- 第1步：修复编码 ---
csv_files <- c("FDR0.05_ncRNA基因清单.csv", "FDR0.25_ncRNA基因清单.csv",
               "FDR0.05_ncRNA相关mRNA基因明细.csv", "FDR0.25_ncRNA相关mRNA基因明细.csv")
for (fn in csv_files) {
  path <- file.path(out_dir, fn)
  df <- read.csv(path, check.names = FALSE, fileEncoding = "UTF-8")
  write_excel_csv(df, path)
  cat("已修复编码:", fn, "\n")
}

# --- 第2步：画图 ---
raw <- readRDS(file.path(PROJECT_ROOT, "rerun/09_aging_ncRNA/results/pseudobulk/pseudobulk_all.rds"))
pseudobulk_list <- raw$pseudobulk
donor_meta_list <- raw$donor_meta
MIN_CELLS_PER_DONOR <- 20

cand005 <- read.csv(file.path(out_dir, "FDR0.05_ncRNA基因清单.csv"), check.names = FALSE, fileEncoding = "UTF-8")
cat("\n待画图候选ncRNA数:", nrow(cand005), "\n\n")

units <- unique(cand005[["细胞类型"]])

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
  # 与19/27号脚本用同一个filterByExpr设计矩阵，保证基因过滤标准一致，
  # 避免候选ncRNA因为这里换了个更简单的公式而被漏筛掉
  design_full <- model.matrix(~ age_c + Sex + exp_names, data = dm2)
  keep_genes <- filterByExpr(y, design = design_full)
  y <- y[keep_genes, , keep.lib.sizes = FALSE]
  y <- calcNormFactors(y, method = "TMM")
  logcpm <- cpm(y, log = TRUE)

  batch_mean_age <- sort(tapply(dm2$age, dm2$exp_names, mean))
  dm2$batch_ordered <- factor(dm2$exp_names, levels = names(batch_mean_age))

  unit_tag <- gsub("[^A-Za-z0-9]+", "_", u)
  genes_this_unit <- cand005[["ncRNA基因"]][cand005[["细胞类型"]] == u]

  for (g in genes_this_unit) {
    if (!(g %in% rownames(logcpm))) {
      cat("[跳过，未在表达矩阵中]", u, g, "\n")
      next
    }
    row <- cand005[cand005[["细胞类型"]] == u & cand005[["ncRNA基因"]] == g, ]
    fdr_val <- row[["FDR"]][1]
    trend_val <- row[["年龄变化趋势"]][1]

    plot_df <- data.frame(age = dm2$age, expr = as.numeric(logcpm[g, ]), batch = dm2$batch_ordered)

    p <- ggplot(plot_df, aes(x = age, y = expr)) +
      geom_point(aes(color = as.integer(batch)), size = 2.5, alpha = 0.85) +
      geom_smooth(aes(linetype = "线性趋势(lm)"), method = "lm", se = FALSE,
                  color = "black", linewidth = 0.6, formula = y ~ x) +
      geom_smooth(aes(linetype = "局部平滑(LOESS)"), method = "loess", se = TRUE,
                  span = 1, color = "steelblue", fill = "steelblue", alpha = 0.15,
                  linewidth = 0.7, formula = y ~ x) +
      scale_linetype_manual(name = NULL, values = c("线性趋势(lm)" = "dashed", "局部平滑(LOESS)" = "solid")) +
      scale_color_viridis_c(name = "批次\n(按批次平均\n年龄排序)") +
      labs(title = paste0(g, "  (", u, ")"),
           subtitle = paste0("FDR=", signif(fdr_val, 3), "   ", trend_val, "   点颜色=批次(未做批次校正)",
                              "\n虚线=线性拟合  实线+阴影=LOESS局部平滑",
                              "\n注：两者均未做批次校正，弯曲也可能来自批次结构，不代表已证实的非线性生物学效应"),
           x = "年龄(岁)", y = "logCPM") +
      theme(plot.subtitle = element_text(size = 8, color = "grey30"), legend.position = "right")

    fname <- paste0(unit_tag, "_", gsub("[^A-Za-z0-9.-]+", "_", g), "_age_trend.png")
    ggsave(file.path(plot_dir, fname), p, width = 7, height = 5.3, dpi = 150, device = ragg::agg_png)
    cat("已保存:", fname, "\n")
  }
}

cat("\n全部图片已保存到:", plot_dir, "\n完成。\n")
