# 阶段8 ncRNA专项分析第1步：给数据里全部基因做biotype注释，筛出ncRNA子集。
# 用EnsDb.Hsapiens.v86(本地注释库，不依赖实时联网查询biomaRt，更稳定)。
# 我们的基因行名混用HGNC symbol(有命名的基因)和Ensembl ID(无命名的基因，如ENSG00000238009)，
# 分别按symbol和ENSG两种方式查询biotype，取并集结果。

# 数据根目录（原始工作区，含 rds 与 results/）由环境变量 AGENCRNA_ROOT 指定，见 configs/paths.example.env
PROJECT_ROOT <- Sys.getenv("AGENCRNA_ROOT")
if (!nzchar(PROJECT_ROOT)) stop("请先设置环境变量 AGENCRNA_ROOT")

suppressPackageStartupMessages({
  library(EnsDb.Hsapiens.v86)
  library(dplyr)
})

edb <- EnsDb.Hsapiens.v86

# 从批次固定效应模型的结果文件里拿我们数据实际用到的全部基因名(用最大的Whole_PBMC结果文件)
genes_used <- read.csv(file.path(PROJECT_ROOT, "rerun/09_aging_ncRNA/results/DE_fixedeffect_batch/Whole_PBMC_Age_results.csv"))$gene
cat("数据里实际测试过的基因数(以Whole_PBMC为准):", length(genes_used), "\n")

is_ensg <- grepl("^ENSG", genes_used)
cat("其中ENSG ID形式(无HGNC命名):", sum(is_ensg), " HGNC symbol形式:", sum(!is_ensg), "\n\n")

all_genes_db <- genes(edb, columns = c("gene_id", "gene_name", "gene_biotype"))
all_genes_df <- as.data.frame(all_genes_db)

# 按symbol匹配
match_symbol <- all_genes_df[all_genes_df$gene_name %in% genes_used[!is_ensg],
                               c("gene_name", "gene_id", "gene_biotype")]
colnames(match_symbol)[1] <- "query_gene"

# 按ENSG匹配(EnsDb的gene_id自带版本号? 一般不带，直接匹配)
match_ensg <- all_genes_df[all_genes_df$gene_id %in% genes_used[is_ensg],
                             c("gene_id", "gene_id", "gene_biotype")]
colnames(match_ensg) <- c("query_gene", "gene_id", "gene_biotype")

annot <- unique(rbind(match_symbol, match_ensg))

cat("成功匹配到biotype注释的基因数:", nrow(annot), "/", length(genes_used),
    sprintf("(%.1f%%)\n", 100*nrow(annot)/length(genes_used)))

unmatched <- setdiff(genes_used, annot$query_gene)
cat("未匹配到注释的基因数:", length(unmatched), "\n\n")

cat("=== biotype分布(前30) ===\n")
print(head(sort(table(annot$gene_biotype), decreasing = TRUE), 30))

# ncRNA相关biotype清单：沿用项目早期(Rscript/筛选非编码RNA...R)使用的类别，
# 补充antisense/lincRNA/processed_transcript等EnsDb v86命名下的常见ncRNA类型
NCRNA_BIOTYPES <- c("lincRNA", "antisense", "processed_transcript", "sense_intronic",
                     "sense_overlapping", "3prime_overlapping_ncRNA", "bidirectional_promoter_lncRNA",
                     "macro_lncRNA", "non_coding",
                     "miRNA", "misc_RNA", "snRNA", "snoRNA", "rRNA", "scaRNA", "scRNA",
                     "Mt_tRNA", "Mt_rRNA", "ribozyme", "sRNA", "vault_RNA")

annot$is_ncRNA <- annot$gene_biotype %in% NCRNA_BIOTYPES
ncrna_annot <- annot[annot$is_ncRNA, ]

cat("\n=== 判定为ncRNA的基因数:", nrow(ncrna_annot), "===\n")
print(sort(table(ncrna_annot$gene_biotype), decreasing = TRUE))

out_dir <- file.path(PROJECT_ROOT, "rerun/09_aging_ncRNA/results/ncRNA_annotation")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
write.csv(annot, file.path(out_dir, "gene_biotype_annotation_full.csv"), row.names = FALSE)
write.csv(ncrna_annot, file.path(out_dir, "ncRNA_gene_list.csv"), row.names = FALSE)
writeLines(unmatched, file.path(out_dir, "unmatched_genes.txt"))

cat("\n已保存到:", out_dir, "\n完成。\n")
