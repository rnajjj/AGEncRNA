# Stage 8 ncRNA-specific analysis step 1: annotate biotype for all genes in the data and select the ncRNA subset.
# Use EnsDb.Hsapiens.v86 (local annotation database; no live biomaRt queries, more stable).
# Our gene row names mix HGNC symbols (named genes) and Ensembl IDs (unnamed genes, e.g. ENSG00000238009),
# query biotype by symbol and by ENSG separately and take the union.

# Data root (original workspace with the rds files and results/) is set by the AGENCRNA_ROOT environment variable; see configs/paths.example.env
PROJECT_ROOT <- Sys.getenv("AGENCRNA_ROOT")
if (!nzchar(PROJECT_ROOT)) stop("Please set the AGENCRNA_ROOT environment variable first")

suppressPackageStartupMessages({
  library(EnsDb.Hsapiens.v86)
  library(dplyr)
})

edb <- EnsDb.Hsapiens.v86

# Get all gene names actually used in our data from the batch fixed-effect model result files (using the largest one, the Whole_PBMC result file)
genes_used <- read.csv(file.path(PROJECT_ROOT, "rerun/09_aging_ncRNA/results/DE_fixedeffect_batch/Whole_PBMC_Age_results.csv"))$gene
cat("Number of genes actually tested in the data (based on Whole_PBMC):", length(genes_used), "\n")

is_ensg <- grepl("^ENSG", genes_used)
cat("Of which ENSG ID form (no HGNC name):", sum(is_ensg), " HGNC symbol form:", sum(!is_ensg), "\n\n")

all_genes_db <- genes(edb, columns = c("gene_id", "gene_name", "gene_biotype"))
all_genes_df <- as.data.frame(all_genes_db)

# Match by symbol
match_symbol <- all_genes_df[all_genes_df$gene_name %in% genes_used[!is_ensg],
                               c("gene_name", "gene_id", "gene_biotype")]
colnames(match_symbol)[1] <- "query_gene"

# Match by ENSG (does the EnsDb gene_id carry a version suffix? Normally not, match directly)
match_ensg <- all_genes_df[all_genes_df$gene_id %in% genes_used[is_ensg],
                             c("gene_id", "gene_id", "gene_biotype")]
colnames(match_ensg) <- c("query_gene", "gene_id", "gene_biotype")

annot <- unique(rbind(match_symbol, match_ensg))

cat("Number of genes successfully matched to biotype annotation:", nrow(annot), "/", length(genes_used),
    sprintf("(%.1f%%)\n", 100*nrow(annot)/length(genes_used)))

unmatched <- setdiff(genes_used, annot$query_gene)
cat("Number of genes without a matched annotation:", length(unmatched), "\n\n")

cat("=== biotype distribution (top 30) ===\n")
print(head(sort(table(annot$gene_biotype), decreasing = TRUE), 30))

# ncRNA-related biotype list: reuses the categories used in the early project (early script now at analysis/legacy/coexpression_network/select_ncrna_coexpressed_genes.R),
# plus common ncRNA types under EnsDb v86 naming such as antisense/lincRNA/processed_transcript
NCRNA_BIOTYPES <- c("lincRNA", "antisense", "processed_transcript", "sense_intronic",
                     "sense_overlapping", "3prime_overlapping_ncRNA", "bidirectional_promoter_lncRNA",
                     "macro_lncRNA", "non_coding",
                     "miRNA", "misc_RNA", "snRNA", "snoRNA", "rRNA", "scaRNA", "scRNA",
                     "Mt_tRNA", "Mt_rRNA", "ribozyme", "sRNA", "vault_RNA")

annot$is_ncRNA <- annot$gene_biotype %in% NCRNA_BIOTYPES
ncrna_annot <- annot[annot$is_ncRNA, ]

cat("\n=== Number of genes classified as ncRNA:", nrow(ncrna_annot), "===\n")
print(sort(table(ncrna_annot$gene_biotype), decreasing = TRUE))

out_dir <- file.path(PROJECT_ROOT, "rerun/09_aging_ncRNA/results/ncRNA_annotation")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
write.csv(annot, file.path(out_dir, "gene_biotype_annotation_full.csv"), row.names = FALSE)
write.csv(ncrna_annot, file.path(out_dir, "ncRNA_gene_list.csv"), row.names = FALSE)
writeLines(unmatched, file.path(out_dir, "unmatched_genes.txt"))

cat("\nSaved to:", out_dir, "\nDone.\n")
