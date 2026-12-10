# Stage 1.5 supplement: formal cLISI computation (2026-08-20; an expert pointed out that the choice of Harmony theta=0 lacked cLISI as justification,
# it was previously decided to skip it, and it is now filled in).
#
# Use the current final Cell_Type_L1 (9 major classes, v4, already including the cDC/TEMRA corrections) as the cell-type reference labels, and for
# the 30-dim embeddings of theta=0,1,2,3,4,5 (and the uncorrected raw PCA baseline) compute the cell-type entropy separately
# (same method as the Stage 1 batch-mixing entropy, just with batch replaced by Cell_Type_L1; lower entropy is better,
# meaning the neighbors' cell types are purer and the cluster structure has not been over-corrected into a mix), with k=30 (consistent with the Stage 1 batch entropy computation,
# to allow paired comparison).

# Data root (original workspace with the rds files and results/) is set by the AGENCRNA_ROOT environment variable; see configs/paths.example.env
PROJECT_ROOT <- Sys.getenv("AGENCRNA_ROOT")
if (!nzchar(PROJECT_ROOT)) stop("Please set the AGENCRNA_ROOT environment variable first")

library(Seurat)
library(dplyr)

options(future.globals.maxSize = 4 * 1024^3)

t0 <- Sys.time()

cat("Reading the current final annotation object (v4) meta.data, taking Cell_Type_L1...\n")
obj <- readRDS(file.path(PROJECT_ROOT, "rerun/08_reassembly/results/final_annotated_obj.rds"))
celltype_meta <- data.frame(barcode = rownames(obj@meta.data), Cell_Type_L1 = obj$Cell_Type_L1)
rm(obj); gc()
cat("Reading finished, elapsed:", format(Sys.time() - t0), "\n")

compute_entropy <- function(embedding, label_vec, k = 30) {
  nn <- Seurat:::NNHelper(data = embedding, k = k + 1, method = "annoy")
  idx <- nn@nn.idx
  entropies <- vapply(seq_len(nrow(idx)), function(i) {
    neighbor_labels <- label_vec[idx[i, ]]
    p <- table(neighbor_labels) / length(neighbor_labels)
    -sum(p * log(p))
  }, numeric(1))
  entropies
}

theta_candidates <- c(0, 1, 2, 3, 4, 5)
emb_dir <- file.path(PROJECT_ROOT, "rerun/01_theta_grid/results")

results <- list()

# raw PCA baseline (30 dims)
cat("\n=== Baseline: raw PCA (30 dims) cLISI ===\n")
t1 <- Sys.time()
raw_obj <- readRDS(file.path(PROJECT_ROOT, "20250106harmony_decompressed.rds"))
raw_pca_emb <- Embeddings(raw_obj, "pca")[, 1:30]
rm(raw_obj); gc()

label_vec <- celltype_meta$Cell_Type_L1[match(rownames(raw_pca_emb), celltype_meta$barcode)]
ent_raw <- compute_entropy(raw_pca_emb, label_vec, k = 30)
cat("raw PCA cLISI (cell-type entropy) mean=", mean(ent_raw), " sd=", sd(ent_raw), " elapsed:", format(Sys.time() - t1), "\n")
results[["raw_pca"]] <- data.frame(theta = NA, label = "raw_pca_30dims",
                                     mean_cLISI_entropy = mean(ent_raw), sd_cLISI_entropy = sd(ent_raw),
                                     median_cLISI_entropy = median(ent_raw))

for (theta in theta_candidates) {
  cat("\n=== theta =", theta, " cLISI ===\n")
  t1 <- Sys.time()
  emb <- readRDS(file.path(emb_dir, paste0("embedding_theta", theta, "_dims30.rds")))
  label_vec <- celltype_meta$Cell_Type_L1[match(rownames(emb), celltype_meta$barcode)]
  cat("Cells matched to a label:", sum(!is.na(label_vec)), "/", length(label_vec), "\n")
  ent <- compute_entropy(emb, label_vec, k = 30)
  cat("theta=", theta, " cLISI (cell-type entropy) mean=", mean(ent), " sd=", sd(ent), " elapsed:", format(Sys.time() - t1), "\n")
  results[[paste0("theta", theta)]] <- data.frame(theta = theta, label = paste0("theta", theta, "_30dims"),
                                                     mean_cLISI_entropy = mean(ent), sd_cLISI_entropy = sd(ent),
                                                     median_cLISI_entropy = median(ent))
}

summary_df <- do.call(rbind, results)
rownames(summary_df) <- NULL
write.csv(summary_df, file.path(PROJECT_ROOT, "rerun/02_clisi_theta_select/results/cLISI_formal_summary.csv"), row.names = FALSE)

cat("\n=== cLISI (cell-type entropy; lower is better, meaning the cell-type structure is not over-mixed) summary ===\n")
print(summary_df)

# Read the existing iLISI (batch-mixing entropy, Stage 1 result, higher is better) for pairing
ilisi <- read.csv(file.path(PROJECT_ROOT, "rerun/01_theta_grid/results/theta_grid_summary_dims30.csv"))
cat("\n=== Existing iLISI (batch-mixing entropy) results, for paired reference ===\n")
print(ilisi)

cat("\nAll done, total elapsed:", format(Sys.time() - t0), "\n")
