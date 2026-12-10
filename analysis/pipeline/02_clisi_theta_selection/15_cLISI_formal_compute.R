# 阶段1.5补做：正式cLISI计算(2026-08-20，专家意见指出Harmony theta=0选择依据缺cLISI，
# 之前决定跳过，现予以补齐)。
#
# 用当前最终Cell_Type_L1(9大类，v4，已含cDC/TEMRA修正)作为细胞类型参考标签，对
# theta=0,1,2,3,4,5(以及未校正raw PCA基线)的30维embedding分别计算细胞类型熵
# (跟阶段1批次混合熵用同一套方法，只是把batch换成Cell_Type_L1；熵越低越好，
# 说明近邻细胞类型越纯，聚类结构没有被过度校正混掉)，k=30(与阶段1批次熵计算一致，
# 便于配对比较)。

# 数据根目录（原始工作区，含 rds 与 results/）由环境变量 AGENCRNA_ROOT 指定，见 configs/paths.example.env
PROJECT_ROOT <- Sys.getenv("AGENCRNA_ROOT")
if (!nzchar(PROJECT_ROOT)) stop("请先设置环境变量 AGENCRNA_ROOT")

library(Seurat)
library(dplyr)

options(future.globals.maxSize = 4 * 1024^3)

t0 <- Sys.time()

cat("读取当前最终注释对象(v4) meta.data，取Cell_Type_L1...\n")
obj <- readRDS(file.path(PROJECT_ROOT, "rerun/08_reassembly/results/final_annotated_obj.rds"))
celltype_meta <- data.frame(barcode = rownames(obj@meta.data), Cell_Type_L1 = obj$Cell_Type_L1)
rm(obj); gc()
cat("读取完成，用时:", format(Sys.time() - t0), "\n")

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

# raw PCA基线(30维)
cat("\n=== 基线: raw PCA(30维) cLISI ===\n")
t1 <- Sys.time()
raw_obj <- readRDS(file.path(PROJECT_ROOT, "20250106harmony_decompressed.rds"))
raw_pca_emb <- Embeddings(raw_obj, "pca")[, 1:30]
rm(raw_obj); gc()

label_vec <- celltype_meta$Cell_Type_L1[match(rownames(raw_pca_emb), celltype_meta$barcode)]
ent_raw <- compute_entropy(raw_pca_emb, label_vec, k = 30)
cat("raw PCA cLISI(细胞类型熵) mean=", mean(ent_raw), " sd=", sd(ent_raw), " 用时:", format(Sys.time() - t1), "\n")
results[["raw_pca"]] <- data.frame(theta = NA, label = "raw_pca_30dims",
                                     mean_cLISI_entropy = mean(ent_raw), sd_cLISI_entropy = sd(ent_raw),
                                     median_cLISI_entropy = median(ent_raw))

for (theta in theta_candidates) {
  cat("\n=== theta =", theta, " cLISI ===\n")
  t1 <- Sys.time()
  emb <- readRDS(file.path(emb_dir, paste0("embedding_theta", theta, "_dims30.rds")))
  label_vec <- celltype_meta$Cell_Type_L1[match(rownames(emb), celltype_meta$barcode)]
  cat("匹配到标签的细胞数:", sum(!is.na(label_vec)), "/", length(label_vec), "\n")
  ent <- compute_entropy(emb, label_vec, k = 30)
  cat("theta=", theta, " cLISI(细胞类型熵) mean=", mean(ent), " sd=", sd(ent), " 用时:", format(Sys.time() - t1), "\n")
  results[[paste0("theta", theta)]] <- data.frame(theta = theta, label = paste0("theta", theta, "_30dims"),
                                                     mean_cLISI_entropy = mean(ent), sd_cLISI_entropy = sd(ent),
                                                     median_cLISI_entropy = median(ent))
}

summary_df <- do.call(rbind, results)
rownames(summary_df) <- NULL
write.csv(summary_df, file.path(PROJECT_ROOT, "rerun/02_clisi_theta_select/results/cLISI_formal_summary.csv"), row.names = FALSE)

cat("\n=== cLISI(细胞类型熵，越低越好，说明细胞类型结构未被过度混合)汇总 ===\n")
print(summary_df)

# 配对读取已有iLISI(批次混合熵，阶段1结果，越高越好)
ilisi <- read.csv(file.path(PROJECT_ROOT, "rerun/01_theta_grid/results/theta_grid_summary_dims30.csv"))
cat("\n=== 已有iLISI(批次混合熵)结果，供配对参考 ===\n")
print(ilisi)

cat("\n全部完成，总用时:", format(Sys.time() - t0), "\n")
