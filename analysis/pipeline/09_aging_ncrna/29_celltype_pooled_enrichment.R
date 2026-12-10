# 阶段8 ncRNA专项分析第3步(c)：以细胞类型为单位的合并富集分析(用户要求，作为28号脚本
# "逐个ncRNA单独富集"的补充视角，而非替代)。
# 做法：每个细胞类型内，把FDR<0.05(高置信候选)的全部ncRNA各自的Top200伙伴mRNA取并集
# (去重)，再对这个合并基因集做一次GO(BP)/KEGG富集。背景基因池、ID映射、报告阈值(FDR<0.25)
# 均与28号脚本保持一致，方便两种视角(逐ncRNA vs 按细胞类型合并)直接对比。
# 注意(需向用户说明的方法论限制)：如果同一细胞类型里多个高置信ncRNA的伙伴基因高度重叠
# (共享同一批共表达基因)，"合并"实际上并不代表多条独立证据线，而是同一个共表达模块被
# 重复计入——脚本会输出合并前后的基因数对比，供判断重叠程度。

# 数据根目录（原始工作区，含 rds 与 results/）由环境变量 AGENCRNA_ROOT 指定，见 configs/paths.example.env
PROJECT_ROOT <- Sys.getenv("AGENCRNA_ROOT")
if (!nzchar(PROJECT_ROOT)) stop("请先设置环境变量 AGENCRNA_ROOT")

suppressPackageStartupMessages({
  library(edgeR)
  library(clusterProfiler)
  library(org.Hs.eg.db)
  library(dplyr)
})

FDR_CUTOFF_REPORT <- 0.25
MIN_CELLS_PER_DONOR <- 20

partners_dir <- file.path(PROJECT_ROOT, "rerun/09_aging_ncRNA/results/ncRNA_mRNA_partners")
out_dir <- file.path(PROJECT_ROOT, "rerun/09_aging_ncRNA/results/ncRNA_partner_enrichment/celltype_level")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

annot <- read.csv(file.path(PROJECT_ROOT, "rerun/09_aging_ncRNA/results/ncRNA_annotation/gene_biotype_annotation_full.csv"))
protein_coding_genes <- unique(annot$query_gene[annot$gene_biotype == "protein_coding"])

is_ensg_pc <- grepl("^ENSG", protein_coding_genes)
map_symbol <- suppressMessages(bitr(protein_coding_genes[!is_ensg_pc], fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Hs.eg.db))
colnames(map_symbol)[1] <- "query_gene"
map_ensg <- suppressMessages(bitr(protein_coding_genes[is_ensg_pc], fromType = "ENSEMBL", toType = "ENTREZID", OrgDb = org.Hs.eg.db))
colnames(map_ensg)[1] <- "query_gene"
gene_entrez_map <- unique(rbind(map_symbol, map_ensg))

raw <- readRDS(file.path(PROJECT_ROOT, "rerun/09_aging_ncRNA/results/pseudobulk/pseudobulk_all.rds"))
pseudobulk_list <- raw$pseudobulk
donor_meta_list <- raw$donor_meta

partner_files <- list.files(partners_dir, pattern = "_partners_top200\\.csv$", full.names = TRUE)

master_rows <- list()

for (f in partner_files) {
  ptbl <- read.csv(f)
  u <- ptbl$analysis_unit[1]
  unit_tag <- gsub("[^A-Za-z0-9]+", "_", u)

  hc <- ptbl[ptbl$tier == "high_confidence", ]
  n_hc_ncrna <- length(unique(hc$ncRNA_gene))
  if (n_hc_ncrna == 0) {
    cat(sprintf("[跳过] %s: 无FDR<0.05高置信候选ncRNA\n", u))
    next
  }

  n_before_dedup <- nrow(hc)
  pooled_genes <- unique(hc$mRNA_gene)
  n_after_dedup <- length(pooled_genes)

  pb <- pseudobulk_list[[u]]
  dm <- donor_meta_list[[u]]
  keep <- dm$gender %in% c("F", "M") & dm$n_cells >= MIN_CELLS_PER_DONOR
  dm2 <- dm[keep, ]
  dm2$Sex <- factor(dm2$gender, levels = c("F", "M"))
  dm2$age_c <- dm2$age - mean(dm2$age)
  dm2$exp_names <- factor(dm2$exp_names)
  pb2 <- pb[, dm2$personid, drop = FALSE]
  y <- DGEList(counts = pb2, samples = dm2)
  design <- model.matrix(~ age_c + Sex + exp_names, data = dm2)
  keep_genes <- filterByExpr(y, design = design)
  y <- y[keep_genes, , keep.lib.sizes = FALSE]
  bg_genes <- intersect(rownames(y), protein_coding_genes)
  bg_entrez <- unique(gene_entrez_map$ENTREZID[gene_entrez_map$query_gene %in% bg_genes])

  pooled_entrez <- unique(gene_entrez_map$ENTREZID[gene_entrez_map$query_gene %in% pooled_genes])

  ego <- tryCatch(enrichGO(gene = pooled_entrez, universe = bg_entrez, OrgDb = org.Hs.eg.db,
                            ont = "BP", keyType = "ENTREZID", pAdjustMethod = "BH",
                            pvalueCutoff = 1, qvalueCutoff = 1), error = function(e) NULL)
  ekegg <- tryCatch(enrichKEGG(gene = pooled_entrez, universe = bg_entrez, organism = "hsa",
                                pAdjustMethod = "BH", pvalueCutoff = 1, qvalueCutoff = 1), error = function(e) NULL)

  n_go_sig <- if (!is.null(ego)) sum(ego@result$p.adjust < FDR_CUTOFF_REPORT) else NA
  n_kegg_sig <- if (!is.null(ekegg)) sum(ekegg@result$p.adjust < FDR_CUTOFF_REPORT) else NA

  if (!is.null(ego)) {
    write.csv(ego@result, file.path(out_dir, paste0(unit_tag, "_celltype_pooled_GO_full.csv")), row.names = FALSE)
  }
  if (!is.null(ekegg)) {
    write.csv(ekegg@result, file.path(out_dir, paste0(unit_tag, "_celltype_pooled_KEGG_full.csv")), row.names = FALSE)
  }

  cat(sprintf("[完成] %s: 高置信候选ncRNA=%d个, 合并前伙伴基因条目=%d, 去重后基因数=%d(重叠率%.1f%%), GO命中(FDR<0.25)=%s, KEGG命中=%s\n",
              u, n_hc_ncrna, n_before_dedup, n_after_dedup,
              100 * (1 - n_after_dedup / n_before_dedup),
              ifelse(is.na(n_go_sig), "NA", n_go_sig), ifelse(is.na(n_kegg_sig), "NA", n_kegg_sig)))

  master_rows[[u]] <- data.frame(analysis_unit = u, n_high_confidence_ncRNA = n_hc_ncrna,
                                  n_partner_entries_before_dedup = n_before_dedup,
                                  n_pooled_mRNA_after_dedup = n_after_dedup,
                                  overlap_rate_pct = round(100 * (1 - n_after_dedup / n_before_dedup), 1),
                                  n_GO_BP_sig_fdr025 = n_go_sig, n_KEGG_sig_fdr025 = n_kegg_sig)
}

master_tbl <- do.call(rbind, master_rows)
write.csv(master_tbl, file.path(out_dir, "celltype_pooled_enrichment_summary.csv"), row.names = FALSE)

cat("\n=== 按细胞类型合并(FDR<0.05高置信候选)富集汇总 ===\n")
print(master_tbl, row.names = FALSE)
cat("\n完成。\n")
