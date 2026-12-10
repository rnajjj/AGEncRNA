# Purpose: 01_theta_grid_test.R evaluated batch-mixing entropy with the first 10 dims; the 6 thetas were almost tied (around 2.2238),
# and almost identical to uncorrected raw PCA (2.2229), so it is unclear whether "the batch effect is inherently weak" or "the metric is insensitive".
# Here the embedding dimension is raised from 10 to 30 (the pca/harmony reductions of this object have 50 dims), and the same theta grid
# (0,1,2,3,4,5) is tested again, together with the baseline entropy of uncorrected raw PCA at 30 dims, to see whether differences between thetas emerge.

# Data root (original workspace with the rds files and results/) is set by the AGENCRNA_ROOT environment variable; see configs/paths.example.env
PROJECT_ROOT <- Sys.getenv("AGENCRNA_ROOT")
if (!nzchar(PROJECT_ROOT)) stop("Please set the AGENCRNA_ROOT environment variable first")

library(Seurat)
library(harmony)
library(dplyr)
library(ggplot2)

set.seed(42)
options(future.globals.maxSize = 4 * 1024^3)  # a single 30-dim neighbor query transfers objects above the default 500MB limit (future parallel); raised to 4GB

in_path  <- file.path(PROJECT_ROOT, "20250106harmony_decompressed.rds")
out_dir  <- file.path(PROJECT_ROOT, "rerun/01_theta_grid/results")

n_dims <- 30
theta_candidates <- c(0, 1, 2, 3, 4, 5)

t0 <- Sys.time()
cat("Start reading:", format(t0), "\n")
seurat_obj <- readRDS(in_path)
cat("Reading finished, elapsed:", format(Sys.time() - t0), "\n")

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

# Baseline: uncorrected raw PCA, 30 dims
cat("\n=== Baseline: uncorrected raw PCA, 30 dims ===\n")
t_base <- Sys.time()
pca_emb_30 <- Embeddings(seurat_obj, "pca")[, 1:n_dims]
ent_pca_30 <- compute_batch_mixing_entropy(pca_emb_30, batch_labels, k = 30)
cat("raw PCA (30 dims) mean_entropy =", mean(ent_pca_30), " sd =", sd(ent_pca_30), " elapsed:", format(Sys.time() - t_base), "\n")

results_summary <- list()
results_summary[["raw_pca"]] <- data.frame(
  theta = NA, label = "raw_pca_30dims",
  mean_entropy = mean(ent_pca_30), median_entropy = median(ent_pca_30),
  sd_entropy = sd(ent_pca_30),
  q25_entropy = quantile(ent_pca_30, 0.25), q75_entropy = quantile(ent_pca_30, 0.75),
  runtime_secs = as.numeric(difftime(Sys.time(), t_base, units = "secs"))
)

for (theta in theta_candidates) {
  cat("\n=== theta =", theta, "(30 dims) ===\n")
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

  cat("theta =", theta, "done, elapsed:", format(Sys.time() - t_theta), "\n")
  cat("  mean_entropy =", summary_row$mean_entropy, "\n")

  seurat_obj@reductions[[reduction_name]] <- NULL
  gc()
}

final_summary <- do.call(rbind, results_summary)
rownames(final_summary) <- NULL
write.csv(final_summary, file.path(out_dir, "theta_grid_summary_dims30.csv"), row.names = FALSE)

cat("\n=== All done (30 dims) ===\n")
print(final_summary)

p <- ggplot(subset(final_summary, !is.na(theta)), aes(x = theta, y = mean_entropy)) +
  geom_hline(yintercept = mean(ent_pca_30), linetype = "dashed", color = "grey50") +
  geom_line() + geom_point(size = 3) +
  geom_errorbar(aes(ymin = q25_entropy, ymax = q75_entropy), width = 0.1) +
  theme_minimal() +
  labs(title = "Batch-mixing entropy vs Harmony theta (30 dims, dashed line = uncorrected raw PCA baseline)",
       x = "theta", y = "mean batch-mixing entropy")
ggsave(file.path(out_dir, "theta_vs_batch_mixing_entropy_dims30.png"), p, width = 8, height = 6, dpi = 300)

cat("\nAll done, total elapsed:", format(Sys.time() - t0), "\n")
