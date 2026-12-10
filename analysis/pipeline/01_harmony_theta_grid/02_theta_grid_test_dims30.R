# 目的：01_theta_grid_test.R用前10维做批次混合熵评估，6个theta几乎打平(2.2238附近)，
# 且和未校正的原始PCA(2.2229)几乎一样，无法判断是"批次效应本来就弱"还是"指标不敏感"。
# 这里把embedding维度从10提高到30(该对象pca/harmony reduction共算了50维)，同一套theta网格
# (0,1,2,3,4,5)重新测一次，同时补测未校正原始PCA在30维下的基线熵，看能否揭示theta之间的差异。

# 数据根目录（原始工作区，含 rds 与 results/）由环境变量 AGENCRNA_ROOT 指定，见 configs/paths.example.env
PROJECT_ROOT <- Sys.getenv("AGENCRNA_ROOT")
if (!nzchar(PROJECT_ROOT)) stop("请先设置环境变量 AGENCRNA_ROOT")

library(Seurat)
library(harmony)
library(dplyr)
library(ggplot2)

set.seed(42)
options(future.globals.maxSize = 4 * 1024^3)  # 30维近邻查询单次传输对象超过默认500MB上限(future并行)，调到4GB

in_path  <- file.path(PROJECT_ROOT, "20250106harmony_decompressed.rds")
out_dir  <- file.path(PROJECT_ROOT, "rerun/01_theta_grid/results")

n_dims <- 30
theta_candidates <- c(0, 1, 2, 3, 4, 5)

t0 <- Sys.time()
cat("开始读取:", format(t0), "\n")
seurat_obj <- readRDS(in_path)
cat("读取完成，用时:", format(Sys.time() - t0), "\n")

batch_labels <- seurat_obj$batch

compute_batch_mixing_entropy <- function(embedding, batch_vec, k = 30) {
  nn <- Seurat:::NNHelper(data = embedding, k = k + 1, method = "annoy")
  idx <- nn@nn.idx
  entropies <- vapply(seq_len(nrow(idx)), function(i) {
    neighbor_batches <- batch_vec[idx[i, ]]
    p <- table(neighbor_batches) / length(neighbor_batches)
    -sum(p * log(p))
  }, numeric(1))
  entropies
}

# 基线：未校正原始PCA，30维
cat("\n=== 基线：未校正raw PCA, 30维 ===\n")
t_base <- Sys.time()
pca_emb_30 <- Embeddings(seurat_obj, "pca")[, 1:n_dims]
ent_pca_30 <- compute_batch_mixing_entropy(pca_emb_30, batch_labels, k = 30)
cat("raw PCA(30维) mean_entropy =", mean(ent_pca_30), " sd =", sd(ent_pca_30), " 用时:", format(Sys.time() - t_base), "\n")

results_summary <- list()
results_summary[["raw_pca"]] <- data.frame(
  theta = NA, label = "raw_pca_30dims",
  mean_entropy = mean(ent_pca_30), median_entropy = median(ent_pca_30),
  sd_entropy = sd(ent_pca_30),
  q25_entropy = quantile(ent_pca_30, 0.25), q75_entropy = quantile(ent_pca_30, 0.75),
  runtime_secs = as.numeric(difftime(Sys.time(), t_base, units = "secs"))
)

for (theta in theta_candidates) {
  cat("\n=== theta =", theta, "(30维) ===\n")
  t_theta <- Sys.time()

  reduction_name <- paste0("harmony_theta", theta)
  seurat_obj <- RunHarmony(
    seurat_obj,
    group.by.vars = "batch",
    theta = theta,
    reduction.save = reduction_name,
    plot_convergence = FALSE
  )

  embedding <- Embeddings(seurat_obj, reduction = reduction_name)[, 1:n_dims]
  entropies <- compute_batch_mixing_entropy(embedding, batch_labels, k = 30)

  summary_row <- data.frame(
    theta = theta, label = paste0("theta", theta),
    mean_entropy = mean(entropies), median_entropy = median(entropies),
    sd_entropy = sd(entropies),
    q25_entropy = quantile(entropies, 0.25), q75_entropy = quantile(entropies, 0.75),
    runtime_secs = as.numeric(difftime(Sys.time(), t_theta, units = "secs"))
  )
  results_summary[[as.character(theta)]] <- summary_row

  saveRDS(embedding, file.path(out_dir, paste0("embedding_theta", theta, "_dims30.rds")))

  cat("theta =", theta, "完成，用时:", format(Sys.time() - t_theta), "\n")
  cat("  mean_entropy =", summary_row$mean_entropy, "\n")

  seurat_obj@reductions[[reduction_name]] <- NULL
  gc()
}

final_summary <- do.call(rbind, results_summary)
rownames(final_summary) <- NULL
write.csv(final_summary, file.path(out_dir, "theta_grid_summary_dims30.csv"), row.names = FALSE)

cat("\n=== 全部完成(30维) ===\n")
print(final_summary)

p <- ggplot(subset(final_summary, !is.na(theta)), aes(x = theta, y = mean_entropy)) +
  geom_hline(yintercept = mean(ent_pca_30), linetype = "dashed", color = "grey50") +
  geom_line() + geom_point(size = 3) +
  geom_errorbar(aes(ymin = q25_entropy, ymax = q75_entropy), width = 0.1) +
  theme_minimal() +
  labs(title = "批次混合熵 vs Harmony theta (30维, 虚线=未校正raw PCA基线)",
       x = "theta", y = "mean batch-mixing entropy")
ggsave(file.path(out_dir, "theta_vs_batch_mixing_entropy_dims30.png"), p, width = 8, height = 6, dpi = 300)

cat("\n全部完成，总用时:", format(Sys.time() - t0), "\n")
