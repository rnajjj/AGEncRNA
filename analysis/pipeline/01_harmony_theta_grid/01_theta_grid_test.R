# 目的：在阶段0的checkpoint(20250106harmony_decompressed.rds)上，测试一组Harmony theta值，
# 用批次混合程度这一个量化指标挑出最合适的theta，供阶段2(全局粗聚类)使用。
#
# 设计说明：
# - 只对比"批次混合程度"，不在这里做完整聚类+UMAP(每个theta做一次UMAP成本太高)。
#   等选定theta后，在阶段2里对这一个theta做完整聚类+UMAP。
# - 批次混合指标：对每个细胞，取它在Harmony embedding空间里最近的k个近邻，
#   计算这k个近邻的批次(batch)标签的Shannon熵，熵越高说明这个细胞周围的批次越混合，
#   全体细胞熵的均值/中位数作为该theta的整体评分。这是LISI(Harmony原论文里评估
#   批次整合效果的指标)的简化版思路，不需要额外安装lisi/kBET这类包。
# - 复现性：RunHarmony有随机初始化，跑之前固定随机种子；最终选定的theta会在
#   下一步单独做一次同参数双跑对比(按协作规则6要求)，这里先不对每个候选theta都双跑，
#   避免成本翻倍。

# 数据根目录（原始工作区，含 rds 与 results/）由环境变量 AGENCRNA_ROOT 指定，见 configs/paths.example.env
PROJECT_ROOT <- Sys.getenv("AGENCRNA_ROOT")
if (!nzchar(PROJECT_ROOT)) stop("请先设置环境变量 AGENCRNA_ROOT")

library(Seurat)
library(harmony)
library(dplyr)
library(ggplot2)

set.seed(42)

in_path  <- file.path(PROJECT_ROOT, "20250106harmony_decompressed.rds")
out_dir  <- file.path(PROJECT_ROOT, "rerun/01_theta_grid/results")

theta_candidates <- c(0, 1, 2, 3, 4, 5)  # Harmony默认是2

t0 <- Sys.time()
cat("开始读取:", format(t0), "\n")
seurat_obj <- readRDS(in_path)
cat("读取完成，用时:", format(Sys.time() - t0), "\n")
cat("现有 reductions:", paste(names(seurat_obj@reductions), collapse = ", "), "\n")
if (!"pca" %in% names(seurat_obj@reductions)) {
  stop("pca reduction不存在，无法测试theta，需要检查上游步骤")
}

batch_labels <- seurat_obj$batch

# 计算一个embedding下的批次混合熵
compute_batch_mixing_entropy <- function(embedding, batch_vec, k = 30) {
  nn <- Seurat:::NNHelper(
    data = embedding,
    k = k + 1,           # 包含自己，之后不特别剔除，k+1一起算
    method = "annoy"
  )
  idx <- nn@nn.idx
  batch_levels <- unique(batch_vec)
  entropies <- vapply(seq_len(nrow(idx)), function(i) {
    neighbor_batches <- batch_vec[idx[i, ]]
    p <- table(neighbor_batches) / length(neighbor_batches)
    -sum(p * log(p))
  }, numeric(1))
  entropies
}

results_summary <- list()

for (theta in theta_candidates) {
  cat("\n=== theta =", theta, "===\n")
  t_theta <- Sys.time()

  reduction_name <- paste0("harmony_theta", theta)
  seurat_obj <- RunHarmony(
    seurat_obj,
    group.by.vars = "batch",
    theta = theta,
    reduction.save = reduction_name,
    plot_convergence = FALSE
  )

  embedding <- Embeddings(seurat_obj, reduction = reduction_name)[, 1:10]
  entropies <- compute_batch_mixing_entropy(embedding, batch_labels, k = 30)

  summary_row <- data.frame(
    theta = theta,
    mean_entropy = mean(entropies),
    median_entropy = median(entropies),
    sd_entropy = sd(entropies),
    q25_entropy = quantile(entropies, 0.25),
    q75_entropy = quantile(entropies, 0.75),
    runtime_secs = as.numeric(difftime(Sys.time(), t_theta, units = "secs"))
  )
  results_summary[[as.character(theta)]] <- summary_row

  # 保存这个theta的embedding矩阵(体积小)，供之后需要时复用，不保存整个Seurat对象
  saveRDS(embedding, file.path(out_dir, paste0("embedding_theta", theta, ".rds")))

  cat("theta =", theta, "完成，用时:", format(Sys.time() - t_theta), "\n")
  cat("  mean_entropy =", summary_row$mean_entropy, "\n")

  # 算完一个theta的embedding就从对象里移除，控制内存占用
  seurat_obj@reductions[[reduction_name]] <- NULL
  gc()
}

final_summary <- do.call(rbind, results_summary)
rownames(final_summary) <- NULL
write.csv(final_summary, file.path(out_dir, "theta_grid_summary.csv"), row.names = FALSE)

cat("\n=== 全部theta测试完成 ===\n")
print(final_summary)

p <- ggplot(final_summary, aes(x = theta, y = mean_entropy)) +
  geom_line() + geom_point(size = 3) +
  geom_errorbar(aes(ymin = q25_entropy, ymax = q75_entropy), width = 0.1) +
  theme_minimal() +
  labs(title = "批次混合熵 vs Harmony theta", x = "theta", y = "mean batch-mixing entropy (越高越混合)")
ggsave(file.path(out_dir, "theta_vs_batch_mixing_entropy.png"), p, width = 8, height = 6, dpi = 300)

cat("\n全部完成，总用时:", format(Sys.time() - t0), "\n")
