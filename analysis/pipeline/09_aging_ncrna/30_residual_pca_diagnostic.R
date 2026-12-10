# 阶段8 ncRNA专项分析——专家审核意见诊断：验证removeBatchEffect()未传design参数
# 是否把年龄信号当批次效应一并回归掉了。
# 对每个有候选ncRNA的细胞类型，构建3个版本的表达矩阵：
#   (1) raw: 原始logCPM(TMM归一化后，未做任何去混杂)，作为参照基线
#   (2) no_design: 27号脚本当前用的removeBatchEffect(batch=exp_names, batch2=Sex)，不传design(有bug版)
#   (3) with_design: 修复版removeBatchEffect(..., design=model.matrix(~age_c))，保护年龄信号
# 对每个版本做PCA(donor x gene矩阵，prcomp，不做基因层面标准化以保持可比性)，
# 取前5个主成分，分别用age_c/exp_names/Sex对每个PC做单变量线性回归，记录R²。
# 判断标准：若(2)相比(1)，age_c的R²大幅下降(尤其是原本age_c解释力强的PC)，
# 而(3)相比(2)有明显恢复，则证实"未传design导致年龄信号被批次吸收"这一诊断成立。

# 数据根目录（原始工作区，含 rds 与 results/）由环境变量 AGENCRNA_ROOT 指定，见 configs/paths.example.env
PROJECT_ROOT <- Sys.getenv("AGENCRNA_ROOT")
if (!nzchar(PROJECT_ROOT)) stop("请先设置环境变量 AGENCRNA_ROOT")

suppressPackageStartupMessages({
  library(edgeR)
  library(limma)
})

MIN_CELLS_PER_DONOR <- 20
N_PC_CHECK <- 5

raw <- readRDS(file.path(PROJECT_ROOT, "rerun/09_aging_ncRNA/results/pseudobulk/pseudobulk_all.rds"))
pseudobulk_list <- raw$pseudobulk
donor_meta_list <- raw$donor_meta

subset_dir <- file.path(PROJECT_ROOT, "rerun/09_aging_ncRNA/results/ncRNA_subset_DE")
out_dir <- file.path(PROJECT_ROOT, "rerun/09_aging_ncRNA/results/residual_diagnostic")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

units <- names(pseudobulk_list)
all_rows <- list()

for (u in units) {
  unit_tag <- gsub("[^A-Za-z0-9]+", "_", u)
  subset_f <- file.path(subset_dir, paste0(unit_tag, "_ncRNA_subset_results.csv"))
  if (!file.exists(subset_f)) next
  cand <- read.csv(subset_f)
  if (sum(cand$FDR_ncRNA_subset < 0.25) == 0) next

  pb <- pseudobulk_list[[u]]
  dm <- donor_meta_list[[u]]
  keep <- dm$gender %in% c("F", "M") & dm$n_cells >= MIN_CELLS_PER_DONOR
  dm2 <- dm[keep, ]
  dm2$Sex <- factor(dm2$gender, levels = c("F", "M"))
  dm2$age_c <- dm2$age - mean(dm2$age)
  dm2$exp_names <- factor(dm2$exp_names)
  pb2 <- pb[, dm2$personid, drop = FALSE]

  n_batches <- length(unique(dm2$exp_names))
  min_batch_size <- min(table(dm2$exp_names))

  y <- DGEList(counts = pb2, samples = dm2)
  design_full <- model.matrix(~ age_c + Sex + exp_names, data = dm2)
  keep_genes <- filterByExpr(y, design = design_full)
  y <- y[keep_genes, , keep.lib.sizes = FALSE]
  y <- calcNormFactors(y, method = "TMM")
  logcpm_raw <- cpm(y, log = TRUE)

  logcpm_nodesign <- removeBatchEffect(logcpm_raw, batch = dm2$exp_names, batch2 = dm2$Sex)

  design_age <- model.matrix(~ age_c, data = dm2)
  logcpm_withdesign <- removeBatchEffect(logcpm_raw, batch = dm2$exp_names, batch2 = dm2$Sex, design = design_age)

  versions <- list(raw = logcpm_raw, no_design = logcpm_nodesign, with_design = logcpm_withdesign)

  for (vname in names(versions)) {
    mat <- versions[[vname]]
    pca <- prcomp(t(mat), scale. = FALSE)
    var_explained <- (pca$sdev^2 / sum(pca$sdev^2))[1:N_PC_CHECK]
    for (pc_i in seq_len(N_PC_CHECK)) {
      pc_vec <- pca$x[, pc_i]
      r2_age <- summary(lm(pc_vec ~ dm2$age_c))$r.squared
      r2_batch <- summary(lm(pc_vec ~ dm2$exp_names))$r.squared
      r2_sex <- summary(lm(pc_vec ~ dm2$Sex))$r.squared
      all_rows[[paste(u, vname, pc_i)]] <- data.frame(
        analysis_unit = u, n_donors = nrow(dm2), n_batches = n_batches, min_batch_size = min_batch_size,
        version = vname, PC = pc_i, pct_var_explained = round(100 * var_explained[pc_i], 1),
        R2_age_c = round(r2_age, 4), R2_exp_names = round(r2_batch, 4), R2_sex = round(r2_sex, 4)
      )
    }
  }
  cat(sprintf("[完成] %s: 已算完raw/no_design/with_design三版PCA诊断\n", u))
}

result_tbl <- do.call(rbind, all_rows)
write.csv(result_tbl, file.path(out_dir, "residual_pca_diagnostic.csv"), row.names = FALSE)

cat("\n=== 每个细胞类型PC1的age_c R²，三版对比(核心诊断结果) ===\n")
pc1 <- result_tbl[result_tbl$PC == 1, ]
print(pc1[order(pc1$analysis_unit, pc1$version), c("analysis_unit","version","pct_var_explained","R2_age_c","R2_exp_names","R2_sex")], row.names = FALSE)

cat("\n=== 每个细胞类型前5个PC，age_c R²总和(粗略衡量整体年龄信号保留量) ===\n")
agg <- aggregate(R2_age_c ~ analysis_unit + version, data = result_tbl, FUN = sum)
agg <- agg[order(agg$analysis_unit, agg$version), ]
print(agg, row.names = FALSE)

cat("\n完成。\n")
