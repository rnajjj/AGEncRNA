# 给final_ncRNA_candidate_summary/FDR0.05_GO_KEGG_enrichment/下全部文件补充"ncRNA_biotype"列，
# 标注每条记录对应的ncRNA具体种类(lincRNA/antisense/miRNA/snoRNA等)。
# biotype来源：25号脚本产出的gene_biotype_annotation_full.csv(EnsDb.Hsapiens.v86注释)。
# 逐候选的_GO_BP_full.csv/_KEGG_full.csv文件本身不含基因名列(每个文件本来就只对应一个
# 候选ncRNA)，从文件名解析出细胞类型+基因名，再查表补一列(整列同一个值)；
# 3个汇总文件(本身有ncRNA_gene列)按基因名直接匹配补列。

# 数据根目录（原始工作区，含 rds 与 results/）由环境变量 AGENCRNA_ROOT 指定，见 configs/paths.example.env
PROJECT_ROOT <- Sys.getenv("AGENCRNA_ROOT")
if (!nzchar(PROJECT_ROOT)) stop("请先设置环境变量 AGENCRNA_ROOT")

annot <- read.csv(file.path(PROJECT_ROOT, "rerun/09_aging_ncRNA/results/ncRNA_annotation/gene_biotype_annotation_full.csv"))
biotype_map <- setNames(annot$gene_biotype, annot$query_gene)

enrich_dir <- file.path(PROJECT_ROOT, "rerun/09_aging_ncRNA/results/final_ncRNA_candidate_summary/FDR0.05_GO_KEGG_enrichment")

cand005 <- read.csv(file.path(PROJECT_ROOT, "rerun/09_aging_ncRNA/results/final_ncRNA_candidate_summary/FDR0.05_ncRNA基因清单.csv"),
                     check.names = FALSE, fileEncoding = "UTF-8")
ncrna_genes <- unique(cand005[["ncRNA基因"]])

# 用文件名(unit_tag + 基因名)反查该文件对应的ncRNA基因名：按ncrna_genes里最长匹配的基因名
# 从文件名尾部识别(避免基因名本身含下划线时误切)
all_files <- list.files(enrich_dir, pattern = "_(GO_BP|KEGG)_full\\.csv$", full.names = TRUE)

n_updated <- 0
for (f in all_files) {
  base <- basename(f)
  stub <- sub("_(GO_BP|KEGG)_full\\.csv$", "", base)
  # 在候选基因名里找哪个是这个文件名的后缀
  matched_gene <- ncrna_genes[sapply(ncrna_genes, function(g) {
    gtag <- gsub("[^A-Za-z0-9.-]+", "_", g)
    endsWith(stub, gtag)
  })]
  if (length(matched_gene) == 0) {
    cat("[警告，未匹配到基因名]", base, "\n")
    next
  }
  matched_gene <- matched_gene[which.max(nchar(matched_gene))]  # 多个匹配时取最长的(更精确)

  df <- read.csv(f, check.names = FALSE)
  df$ncRNA_biotype <- ifelse(matched_gene %in% names(biotype_map), biotype_map[[matched_gene]], NA)
  write.csv(df, f, row.names = FALSE)
  n_updated <- n_updated + 1
}
cat("逐候选文件已更新:", n_updated, "/", length(all_files), "\n\n")

# 3个汇总文件
summary_files <- c("FDR0.05_GO_KEGG_enrichment_summary.csv", "FDR0.05_GO_BP_hits_fdr025.csv", "FDR0.05_KEGG_hits_fdr025.csv")
for (fn in summary_files) {
  path <- file.path(enrich_dir, fn)
  if (!file.exists(path)) next
  df <- read.csv(path, check.names = FALSE)
  df$ncRNA_biotype <- biotype_map[df$ncRNA_gene]
  write.csv(df, path, row.names = FALSE)
  cat("已更新:", fn, "\n")
}

cat("\n=== 19个候选ncRNA的biotype分布 ===\n")
print(table(biotype_map[ncrna_genes]))
cat("\n完成。\n")
