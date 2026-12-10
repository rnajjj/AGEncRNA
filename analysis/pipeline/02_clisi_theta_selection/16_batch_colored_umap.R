# 专家意见补充：按batch上色的UMAP，theta=0(重新跑的) vs 默认theta(起点文件里已有的"harmony"
# reduction，跟随原始预处理保留，具体theta值未知但代表"默认设置")对比，供审稿人直观核查是否
# 存在明显批次分离。直接用uwot::umap在30维embedding矩阵上跑，不用重建完整Seurat对象(省时间)。

# 数据根目录（原始工作区，含 rds 与 results/）由环境变量 AGENCRNA_ROOT 指定，见 configs/paths.example.env
PROJECT_ROOT <- Sys.getenv("AGENCRNA_ROOT")
if (!nzchar(PROJECT_ROOT)) stop("请先设置环境变量 AGENCRNA_ROOT")

library(uwot)
library(ggplot2)
library(dplyr)

t0 <- Sys.time()
set.seed(42)

out_dir <- file.path(PROJECT_ROOT, "rerun/02_clisi_theta_select/results")

cat("读取meta(batch/Cell_Type_L1)...\n")
obj_meta_src <- readRDS(file.path(PROJECT_ROOT, "rerun/08_reassembly/results/final_annotated_obj.rds"))
meta_all <- data.frame(barcode = rownames(obj_meta_src@meta.data),
                        batch = obj_meta_src$batch,
                        Cell_Type_L1 = obj_meta_src$Cell_Type_L1)
rm(obj_meta_src); gc()
cat("用时:", format(Sys.time() - t0), "\n")

## ---- theta=0 UMAP ----
cat("\n=== theta=0 embedding UMAP ===\n")
t1 <- Sys.time()
emb0 <- readRDS(file.path(PROJECT_ROOT, "rerun/01_theta_grid/results/embedding_theta0_dims30.rds"))
umap0 <- umap(emb0, n_neighbors = 30, min_dist = 0.3, metric = "cosine", n_threads = 4, verbose = TRUE)
rownames(umap0) <- rownames(emb0)
cat("theta=0 UMAP完成，用时:", format(Sys.time() - t1), "\n")

df0 <- data.frame(barcode = rownames(umap0), UMAP1 = umap0[,1], UMAP2 = umap0[,2])
df0 <- merge(df0, meta_all, by = "barcode")
write.csv(df0, file.path(out_dir, "umap_theta0_with_meta.csv"), row.names = FALSE)
rm(emb0, umap0); gc()

## ---- 默认theta(原始预处理"harmony" reduction) UMAP ----
cat("\n=== 默认theta(起点文件内置harmony reduction) UMAP ===\n")
t1 <- Sys.time()
baseline_obj <- readRDS(file.path(PROJECT_ROOT, "rerun/02_clisi_theta_select/results/baseline_theta0_coarse_candidates.rds"))
default_emb <- Seurat::Embeddings(baseline_obj, "harmony")[, 1:30]
rm(baseline_obj); gc()
cat("提取默认theta embedding完成，用时:", format(Sys.time() - t1), "\n")

umap_default <- umap(default_emb, n_neighbors = 30, min_dist = 0.3, metric = "cosine", n_threads = 4, verbose = TRUE)
rownames(umap_default) <- rownames(default_emb)
cat("默认theta UMAP完成，用时:", format(Sys.time() - t1), "\n")

df_default <- data.frame(barcode = rownames(umap_default), UMAP1 = umap_default[,1], UMAP2 = umap_default[,2])
df_default <- merge(df_default, meta_all, by = "barcode")
write.csv(df_default, file.path(out_dir, "umap_default_theta_with_meta.csv"), row.names = FALSE)

## ---- 画图：按batch上色(抽样20万细胞避免图过重) ----
cat("\n画图...\n")
set.seed(42)
plot_sample <- function(df, n = 200000) {
  if (nrow(df) > n) df[sample(nrow(df), n), ] else df
}

p0_batch <- ggplot(plot_sample(df0), aes(x = UMAP1, y = UMAP2, color = factor(batch))) +
  geom_point(size = 0.2, alpha = 0.4) + theme_minimal() +
  theme(legend.position = "none") + ggtitle("theta=0, colored by batch (21 batches, legend omitted)")
ggsave(file.path(out_dir, "umap_theta0_by_batch.png"), p0_batch, width = 8, height = 7, dpi = 150)

pd_batch <- ggplot(plot_sample(df_default), aes(x = UMAP1, y = UMAP2, color = factor(batch))) +
  geom_point(size = 0.2, alpha = 0.4) + theme_minimal() +
  theme(legend.position = "none") + ggtitle("default theta, colored by batch (21 batches, legend omitted)")
ggsave(file.path(out_dir, "umap_default_theta_by_batch.png"), pd_batch, width = 8, height = 7, dpi = 150)

p0_ct <- ggplot(plot_sample(df0), aes(x = UMAP1, y = UMAP2, color = Cell_Type_L1)) +
  geom_point(size = 0.2, alpha = 0.4) + theme_minimal() + ggtitle("theta=0, colored by Cell_Type_L1")
ggsave(file.path(out_dir, "umap_theta0_by_celltype.png"), p0_ct, width = 9, height = 7, dpi = 150)

cat("\n全部完成，总用时:", format(Sys.time() - t0), "\n")
