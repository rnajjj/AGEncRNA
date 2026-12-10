# 目的：直接检查合并后表达矩阵里，线粒体基因到底是(a)行不存在，(b)行存在但命名成了
# Ensembl ID而不是"MT-"symbol导致pattern匹配不上，还是(c)行存在命名也对、但计数真的是0。
# 用13个线粒体蛋白编码基因的标准Ensembl ID直接查rownames，并核对原始counts(不是
# 依赖percent.mt这个可能过时的meta.data列)。

# 数据根目录（原始工作区，含 rds 与 results/）由环境变量 AGENCRNA_ROOT 指定，见 configs/paths.example.env
PROJECT_ROOT <- Sys.getenv("AGENCRNA_ROOT")
if (!nzchar(PROJECT_ROOT)) stop("请先设置环境变量 AGENCRNA_ROOT")

library(Seurat)
library(dplyr)

in_path <- file.path(PROJECT_ROOT, "test/01_reproduce_original_clustering/results/reproduced_clustered_obj.rds")
out_dir <- file.path(PROJECT_ROOT, "test/05_sample_level_qc_audit/results")

t0 <- Sys.time()
cat("开始读取:", format(t0), "\n")
seurat_obj <- readRDS(in_path)
cat("读取完成，用时:", format(Sys.time() - t0), "\n")

all_genes <- rownames(seurat_obj[["RNA"]])
cat("总基因数:", length(all_genes), "\n")

## 1. 现在能匹配上 ^MT- 的基因有哪些
mt_symbol_genes <- grep("^MT-", all_genes, value = TRUE)
cat("\n匹配 ^MT- 的基因数:", length(mt_symbol_genes), "\n")
print(mt_symbol_genes)

## 2. 13个线粒体蛋白编码基因的标准Ensembl ID，直接查是否以ID形式存在
mt_ensembl_ids <- c(
  "MT-ND1" = "ENSG00000198888", "MT-ND2" = "ENSG00000198763",
  "MT-CO1" = "ENSG00000198804", "MT-CO2" = "ENSG00000198712",
  "MT-ATP8" = "ENSG00000228253", "MT-ATP6" = "ENSG00000198899",
  "MT-CO3" = "ENSG00000198938", "MT-ND3" = "ENSG00000198840",
  "MT-ND4L" = "ENSG00000212907", "MT-ND4" = "ENSG00000198886",
  "MT-ND5" = "ENSG00000198786", "MT-ND6" = "ENSG00000198695",
  "MT-CYB" = "ENSG00000198727"
)

found_as_id <- mt_ensembl_ids[mt_ensembl_ids %in% all_genes]
cat("\n以Ensembl ID形式存在于rownames的线粒体基因:\n")
print(found_as_id)

## 3. 同时查一下有没有"MT-ND1.1"这种因为重名被make.unique加后缀的版本
mt_related <- all_genes[grepl("MT-|ENSG00000198888|ENSG00000198763|ENSG00000198804|ENSG00000198712|ENSG00000228253|ENSG00000198899|ENSG00000198938|ENSG00000198840|ENSG00000212907|ENSG00000198886|ENSG00000198786|ENSG00000198695|ENSG00000198727", all_genes, ignore.case = FALSE)]
cat("\n所有跟线粒体基因(symbol或ID)相关的行名:\n")
print(mt_related)

## 4. 定义"异常样本"和"正常样本"分组(来自05阶段结果)
md <- seurat_obj@meta.data
bad_samples <- c("SRR21728214","SRR21728292","SRR21728294",  # batch 109
                 "SRR23698258","SRR23698262","SRR23698263","SRR23698267","SRR23698269",
                 "SRR23698279","SRR23698280","SRR23698281","SRR23698346","SRR23698347",
                 "SRR23698348","SRR23698349","SRR23698350","SRR23698351","SRR23698358",
                 "SRR23698359","SRR23698360","SRR23698361","SRR23698362","SRR23698363",
                 "SRR23698452","SRR23698453")  # batch 110 (22个)
good_pair_sample <- "SRR23698260"  # 跟SRR23698258同一个人(110_260)，作为最干净的对照

## 5. 核对原始counts：不管meta.data里percent.mt写的是什么，直接从counts矩阵里
##    取出目前已知的MT-基因(mt_symbol_genes)，看这些基因在"异常样本"和"对照样本"细胞里的原始UMI计数
counts <- GetAssayData(seurat_obj, assay = "RNA", layer = "counts")

check_cells <- function(sample_id) {
  cell_ids <- rownames(md)[md$sample_names == sample_id]
  if (length(cell_ids) == 0) return(NULL)
  sub_counts <- counts[mt_symbol_genes, cell_ids, drop = FALSE]
  data.frame(
    sample = sample_id,
    n_cells = length(cell_ids),
    total_UMI_all_genes = sum(counts[, cell_ids]),
    total_UMI_MT_genes = sum(sub_counts),
    n_cells_with_any_MT_count = sum(colSums(sub_counts) > 0)
  )
}

cat("\n=== 核对原始counts矩阵(不依赖meta.data的percent.mt列) ===\n")
result_list <- list()
for (s in c(bad_samples[1:3], good_pair_sample, "SRR23698258")) {  # batch109三个 + 对照好样本 + 对照坏样本
  r <- check_cells(s)
  if (!is.null(r)) result_list[[s]] <- r
}
result_df <- do.call(rbind, result_list)
print(result_df)
write.csv(result_df, file.path(out_dir, "mt_gene_raw_counts_check.csv"), row.names = FALSE)

## 6. 额外确认：这些异常样本的细胞在“所有基因”里，总UMI是不是也偏低(佐证是否整体检出率问题还是仅MT基因问题)
cat("\n全部完成，总用时:", format(Sys.time() - t0), "\n")
