# 探索性通路富集(用户明确要求跳过零假设诊断，先看信号)。
# 主分析用limma::camera(显式校正基因间相关性，比fgsea的competitive test更保守)，
# fgsea仅用于可视化排序图，不作为判断依据。
# 排序统计量用批次固定效应模型(19号脚本)Age系数的t值(logFC/sqrt(1/F)近似，直接用edgeR的F统计量方向)。
# 基因集：MSigDB Hallmark(50个，检验负担小，通路特异性高于GO BP)。
# 结果性质：探索性，未做零假设/置换检验验证，需在报告中明确标注。

# 数据根目录（原始工作区，含 rds 与 results/）由环境变量 AGENCRNA_ROOT 指定，见 configs/paths.example.env
PROJECT_ROOT <- Sys.getenv("AGENCRNA_ROOT")
if (!nzchar(PROJECT_ROOT)) stop("请先设置环境变量 AGENCRNA_ROOT")

suppressPackageStartupMessages({
  library(limma)
  library(msigdbr)
  library(edgeR)
  library(dplyr)
})

dir_path <- file.path(PROJECT_ROOT, "rerun/09_aging_ncRNA/results/DE_fixedeffect_batch")
out_dir <- file.path(PROJECT_ROOT, "rerun/09_aging_ncRNA/results/camera_hallmark")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

FOCUS_UNITS <- c("Whole_PBMC", "CD14_monocyte", "Naive_CD4_T_cell", "Naive_B_cell")

# Hallmark基因集(human, symbol)
hallmark <- msigdbr(species = "Homo sapiens", category = "H")
hallmark_list <- split(hallmark$gene_symbol, hallmark$gs_name)
cat("Hallmark基因集数:", length(hallmark_list), "\n\n")

# camera需要基因表达矩阵(logCPM)+design矩阵+对比列，不是直接用t值列表；
# 用edgeR的y$counts重建voom风格的logCPM，配合原design做camera检验。
raw <- readRDS(file.path(PROJECT_ROOT, "rerun/09_aging_ncRNA/results/pseudobulk/pseudobulk_all.rds"))
pseudobulk_list <- raw$pseudobulk
donor_meta_list <- raw$donor_meta
MIN_CELLS_PER_DONOR <- 20

unit_name_map <- c("CD14_monocyte"="CD14 monocyte", "Naive_CD4_T_cell"="Naive CD4 T cell",
                    "Naive_B_cell"="Naive B cell", "Whole_PBMC"="Whole_PBMC")

all_camera <- list()
for (tag in FOCUS_UNITS) {
  u <- unit_name_map[[tag]]
  pb <- pseudobulk_list[[u]]
  dm <- donor_meta_list[[u]]
  dm2 <- dm[dm$gender %in% c("F","M") & dm$n_cells >= MIN_CELLS_PER_DONOR, ]
  dm2$Sex <- factor(dm2$gender, levels = c("F","M"))
  dm2$age_c <- dm2$age - mean(dm2$age)
  dm2$exp_names <- factor(dm2$exp_names)
  pb2 <- pb[, dm2$personid, drop = FALSE]

  y <- DGEList(counts = pb2, samples = dm2)
  design <- model.matrix(~ age_c + Sex + exp_names, data = dm2)
  keep_genes <- filterByExpr(y, design = design)
  y <- y[keep_genes, , keep.lib.sizes = FALSE]
  y <- calcNormFactors(y, method = "TMM")
  logcpm <- cpm(y, log = TRUE)

  # 基因ID映射：行名混用symbol和ENSG，camera按symbol匹配gene set，ENSG形式的行天然匹配不上(忽略)
  idx <- ids2indices(hallmark_list, rownames(logcpm))
  idx <- idx[sapply(idx, length) >= 5]  # 基因集里实际测到的基因数太少的跳过

  age_col <- grep("^age_c$", colnames(design), value = TRUE)
  cam <- camera(logcpm, idx, design, contrast = age_col)
  cam$pathway <- rownames(cam)
  cam$analysis_unit <- u

  write.csv(cam, file.path(out_dir, paste0(tag, "_camera_hallmark.csv")), row.names = FALSE)
  all_camera[[tag]] <- cam[, c("analysis_unit","pathway","NGenes","Direction","PValue","FDR")]

  cat(sprintf("[%s] 测试了%d个Hallmark通路, FDR<0.25的通路数=%d\n", u, nrow(cam), sum(cam$FDR < 0.25)))
}

combined <- do.call(rbind, all_camera)
combined <- combined[order(combined$analysis_unit, combined$PValue), ]
write.csv(combined, file.path(out_dir, "camera_hallmark_all_units.csv"), row.names = FALSE)

cat("\n=== 各亚型FDR<0.25的Hallmark通路(探索性阈值) ===\n")
print(combined[combined$FDR < 0.25, ], row.names = FALSE)

cat("\n=== 各亚型排名前5的通路(不论是否显著) ===\n")
for (u in unique(combined$analysis_unit)) {
  cat("\n--", u, "--\n")
  print(head(combined[combined$analysis_unit == u, ], 5), row.names = FALSE)
}

cat("\n完成。\n")
