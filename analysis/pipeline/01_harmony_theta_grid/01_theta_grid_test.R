# Purpose: on the Stage 0 checkpoint (20250106harmony_decompressed.rds), test a set of Harmony theta values,
# and use a single quantitative batch-mixing metric to pick the most suitable theta for Stage 2 (global coarse clustering).
#
# Design notes:
# - Only compare "batch mixing"; no full clustering + UMAP here (one UMAP per theta is too costly).
#   Once theta is chosen, run the full clustering + UMAP for that single theta in Stage 2.
# - Batch-mixing metric: for each cell, take its k nearest neighbors in the Harmony embedding space,
#   and compute the Shannon entropy of the batch labels of those k neighbors; higher entropy means better batch mixing around the cell.
#   The mean/median entropy over all cells is the overall score for that theta. This is a simplified version of LISI (the metric used in the original Harmony paper to evaluate
#   batch integration), and needs no extra packages such as lisi/kBET.
# - Reproducibility: RunHarmony has random initialization, so fix the random seed before running; the final chosen theta will be
#   run twice with identical parameters in the next step for comparison (as required by collaboration rule 6); not every candidate theta is run twice here,
#   to avoid doubling the cost.

# Data root (original workspace with the rds files and results/) is set by the AGENCRNA_ROOT environment variable; see configs/paths.example.env
PROJECT_ROOT <- Sys.getenv("AGENCRNA_ROOT")
if (!nzchar(PROJECT_ROOT)) stop("Please set the AGENCRNA_ROOT environment variable first")

library(Seurat)
library(harmony)
library(dplyr)
library(ggplot2)

set.seed(42)

in_path  <- file.path(PROJECT_ROOT, "20250106harmony_decompressed.rds")
out_dir  <- file.path(PROJECT_ROOT, "rerun/01_theta_grid/results")

theta_candidates <- c(0, 1, 2, 3, 4, 5)  # Harmony default is 2

t0 <- Sys.time()
cat("Start reading:", format(t0), "\n")
seurat_obj <- readRDS(in_path)
cat("Reading finished, elapsed:", format(Sys.time() - t0), "\n")
cat("Existing reductions:", paste(names(seurat_obj@reductions), collapse = ", "), "\n")
if (!"pca" %in% names(seurat_obj@reductions)) {
  stop("pca reduction does not exist; cannot test theta, check the upstream steps")
}

batch_labels <- seurat_obj$batch

# Compute the batch-mixing entropy for one embedding
compute_batch_mixing_entropy <- function(embedding, batch_vec, k = 30) {
  nn <- Seurat:::NNHelper(
    data = embedding,
    k = k + 1,           # includes the cell itself; it is not removed afterwards, so k+1 is used throughout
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

  # Save this theta's embedding matrix (small) for reuse later if needed; the whole Seurat object is not saved
  saveRDS(embedding, file.path(out_dir, paste0("embedding_theta", theta, ".rds")))

  cat("theta =", theta, "done, elapsed:", format(Sys.time() - t_theta), "\n")
  cat("  mean_entropy =", summary_row$mean_entropy, "\n")

  # Remove this theta's embedding from the object once computed, to limit memory use
  seurat_obj@reductions[[reduction_name]] <- NULL
  gc()
}

final_summary <- do.call(rbind, results_summary)
rownames(final_summary) <- NULL
write.csv(final_summary, file.path(out_dir, "theta_grid_summary.csv"), row.names = FALSE)

cat("\n=== All theta tests finished ===\n")
print(final_summary)

p <- ggplot(final_summary, aes(x = theta, y = mean_entropy)) +
  geom_line() + geom_point(size = 3) +
  geom_errorbar(aes(ymin = q25_entropy, ymax = q75_entropy), width = 0.1) +
  theme_minimal() +
  labs(title = "Batch-mixing entropy vs Harmony theta", x = "theta", y = "mean batch-mixing entropy (higher = better mixed)")
ggsave(file.path(out_dir, "theta_vs_batch_mixing_entropy.png"), p, width = 8, height = 6, dpi = 300)

cat("\nAll done, total elapsed:", format(Sys.time() - t0), "\n")
