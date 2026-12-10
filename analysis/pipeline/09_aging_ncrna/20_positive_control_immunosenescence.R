# 校准诊断第2步：阳性对照检验。
# 查已知随年龄变化的免疫衰老标志基因，在批次固定效应主模型的Age系数里方向是否正确。
# 已知方向(文献常见报道，未经内部核实原文)：
#   LEF1/TCF7/CCR7/CD28/CD27 随年龄下降(naive->effector/senescent转化，负值)
#   GZMK 随年龄升高(效应记忆T细胞扩增，正值)

# 数据根目录（原始工作区，含 rds 与 results/）由环境变量 AGENCRNA_ROOT 指定，见 configs/paths.example.env
PROJECT_ROOT <- Sys.getenv("AGENCRNA_ROOT")
if (!nzchar(PROJECT_ROOT)) stop("请先设置环境变量 AGENCRNA_ROOT")

MARKER_DIRECTION <- data.frame(
  gene = c("LEF1", "TCF7", "CCR7", "CD28", "CD27", "GZMK", "KLRG1", "GZMB", "PRF1"),
  expected_direction = c("down","down","down","down","down","up","up","up","up"),
  stringsAsFactors = FALSE
)

dir_path <- file.path(PROJECT_ROOT, "rerun/09_aging_ncRNA/results/DE_fixedeffect_batch")
files <- list.files(dir_path, pattern = "_Age_results\\.csv$", full.names = TRUE)

rows <- list()
for (f in files) {
  unit <- gsub("_Age_results\\.csv$", "", basename(f))
  df <- read.csv(f)
  hit <- merge(MARKER_DIRECTION, df[, c("gene","logFC","PValue","FDR")], by = "gene")
  if (nrow(hit) > 0) {
    hit$analysis_unit <- unit
    hit$observed_direction <- ifelse(hit$logFC > 0, "up", "down")
    hit$direction_match <- hit$observed_direction == hit$expected_direction
    rows[[f]] <- hit
  }
}

out <- do.call(rbind, rows)
out <- out[order(out$analysis_unit, out$gene), ]

out_dir <- file.path(PROJECT_ROOT, "rerun/09_aging_ncRNA/results/calibration_check")
write.csv(out, file.path(out_dir, "positive_control_immunosenescence.csv"), row.names = FALSE)

cat("=== 免疫衰老标志基因在批次固定效应主模型里的Age效应 ===\n")
print(out[, c("analysis_unit","gene","expected_direction","observed_direction","direction_match","logFC","PValue","FDR")],
      row.names = FALSE)

cat(sprintf("\n方向一致: %d / %d (%.1f%%)\n", sum(out$direction_match), nrow(out), 100*mean(out$direction_match)))
cat(sprintf("方向一致且PValue<0.05: %d\n", sum(out$direction_match & out$PValue < 0.05)))
cat(sprintf("方向一致且FDR<0.05: %d\n", sum(out$direction_match & out$FDR < 0.05)))
