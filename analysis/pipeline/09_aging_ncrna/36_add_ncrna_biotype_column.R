# Add an "ncRNA_biotype" column to all files under final_ncRNA_candidate_summary/FDR0.05_GO_KEGG_enrichment/,
# annotating the specific type of ncRNA for each record (lincRNA/antisense/miRNA/snoRNA, etc.).
# biotype source: gene_biotype_annotation_full.csv produced by script 25 (EnsDb.Hsapiens.v86 annotation).
# The per-candidate _GO_BP_full.csv/_KEGG_full.csv files themselves contain no gene name column (each file corresponds to exactly one
# candidate ncRNA); the cell type + gene name are parsed from the file name, then a column is added by lookup (the whole column has the same value);
# the 3 summary files (which have an ncRNA_gene column themselves) are matched directly by gene name to add the column.

# Data root (original workspace with the rds files and results/) is set by the AGENCRNA_ROOT environment variable; see configs/paths.example.env
PROJECT_ROOT <- Sys.getenv("AGENCRNA_ROOT")
if (!nzchar(PROJECT_ROOT)) stop("Please set the AGENCRNA_ROOT environment variable first")

annot <- read.csv(file.path(PROJECT_ROOT, "rerun/09_aging_ncRNA/results/ncRNA_annotation/gene_biotype_annotation_full.csv"))
biotype_map <- setNames(annot$gene_biotype, annot$query_gene)

enrich_dir <- file.path(PROJECT_ROOT, "rerun/09_aging_ncRNA/results/final_ncRNA_candidate_summary/FDR0.05_GO_KEGG_enrichment")

cand005 <- read.csv(file.path(PROJECT_ROOT, "rerun/09_aging_ncRNA/results/final_ncRNA_candidate_summary/FDR0.05_ncRNA\u57fa\u56e0\u6e05\u5355.csv"),
                     check.names = FALSE, fileEncoding = "UTF-8")
ncrna_genes <- unique(cand005[["ncRNA\u57fa\u56e0"]])

# Look up the ncRNA gene name for a file from its file name (unit_tag + gene name): by the longest matching gene name in ncrna_genes,
# identified from the end of the file name (to avoid mis-cutting when the gene name itself contains an underscore)
all_files <- list.files(enrich_dir, pattern = "_(GO_BP|KEGG)_full\\.csv$", full.names = TRUE)

n_updated <- 0
for (f in all_files) {
  base <- basename(f)
  stub <- sub("_(GO_BP|KEGG)_full\\.csv$", "", base)
  # Among the candidate gene names, find the one that is the suffix of this file name
  matched_gene <- ncrna_genes[sapply(ncrna_genes, function(g) {
    gtag <- gsub("[^A-Za-z0-9.-]+", "_", g)
    endsWith(stub, gtag)
  })]
  if (length(matched_gene) == 0) {
    cat("[warning, gene name not matched]", base, "\n")
    next
  }
  matched_gene <- matched_gene[which.max(nchar(matched_gene))]  # when several match, take the longest (more precise)

  df <- read.csv(f, check.names = FALSE)
  df$ncRNA_biotype <- ifelse(matched_gene %in% names(biotype_map), biotype_map[[matched_gene]], NA)
  write.csv(df, f, row.names = FALSE)
  n_updated <- n_updated + 1
}
cat("Per-candidate files updated:", n_updated, "/", length(all_files), "\n\n")

# The 3 summary files
summary_files <- c("FDR0.05_GO_KEGG_enrichment_summary.csv", "FDR0.05_GO_BP_hits_fdr025.csv", "FDR0.05_KEGG_hits_fdr025.csv")
for (fn in summary_files) {
  path <- file.path(enrich_dir, fn)
  if (!file.exists(path)) next
  df <- read.csv(path, check.names = FALSE)
  df$ncRNA_biotype <- biotype_map[df$ncRNA_gene]
  write.csv(df, path, row.names = FALSE)
  cat("Updated:", fn, "\n")
}

cat("\n=== biotype distribution of the 19 candidate ncRNAs ===\n")
print(table(biotype_map[ncrna_genes]))
cat("\nDone.\n")
