# 数据根目录（原始工作区，含 rds 与 results/）由环境变量 AGENCRNA_ROOT 指定，见 configs/paths.example.env
PROJECT_ROOT <- Sys.getenv("AGENCRNA_ROOT")
if (!nzchar(PROJECT_ROOT)) stop("请先设置环境变量 AGENCRNA_ROOT")

out <- read.csv(file.path(PROJECT_ROOT, "rerun/09_aging_ncRNA/results/calibration_check/positive_control_immunosenescence.csv"))
t_units <- c("Naive_CD4_T_cell","Cytotoxic_CD8_T_TEMRA_like_","Cytotoxic_DN_T_gdT")
sub <- out[out$analysis_unit %in% t_units, ]
cat("=== 仅T细胞相关亚型 ===\n")
print(sub[order(sub$analysis_unit, sub$gene), c("analysis_unit","gene","expected_direction","observed_direction","direction_match","logFC","PValue","FDR")], row.names=FALSE)
cat(sprintf("\n方向一致: %d/%d (%.1f%%)\n", sum(sub$direction_match), nrow(sub), 100*mean(sub$direction_match)))
cat(sprintf("方向一致且p<0.05: %d\n", sum(sub$direction_match & sub$PValue<0.05)))
