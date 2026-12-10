# Stage 8 ncRNA-focused analysis, step 3(b): GO/KEGG enrichment analysis (ORA) of candidate ncRNA partner mRNA gene sets.
# For the Top200 partner mRNA gene set of each candidate ncRNA produced by script 27, run a hypergeometric test (ORA) with clusterProfiler::enrichGO(BP)
# and enrichKEGG. Background genes (universe) = genes retained in that analysis unit after edgeR filterByExpr,
# of type protein_coding (same way as script 27 computes the mRNA background pool, not the default whole-genome background).
# Reporting threshold FDR<0.25, an exploratory threshold kept consistent with script 24 (camera/Hallmark).
# Gene IDs are uniformly mapped to ENTREZID (clusterProfiler::bitr, org.Hs.eg.db); genes that cannot be mapped are dropped following
# bitr default behavior (common, not an error).

# Data root (original workspace with the rds files and results/) is set by the AGENCRNA_ROOT environment variable; see configs/paths.example.env
PROJECT_ROOT <- Sys.getenv("AGENCRNA_ROOT")
if (!nzchar(PROJECT_ROOT)) stop("Please set the AGENCRNA_ROOT environment variable first")

suppressPackageStartupMessages({
  library(edgeR)
  library(clusterProfiler)
  library(org.Hs.eg.db)
  library(dplyr)
})

FDR_CUTOFF_REPORT <- 0.25
MIN_CELLS_PER_DONOR <- 20
MIN_PARTNER_ENTREZ <- 5

partners_dir <- file.path(PROJECT_ROOT, "rerun/09_aging_ncRNA/results/ncRNA_mRNA_partners")
out_dir <- file.path(PROJECT_ROOT, "rerun/09_aging_ncRNA/results/ncRNA_partner_enrichment")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

annot <- read.csv(file.path(PROJECT_ROOT, "rerun/09_aging_ncRNA/results/ncRNA_annotation/gene_biotype_annotation_full.csv"))
protein_coding_genes <- unique(annot$query_gene[annot$gene_biotype == "protein_coding"])

is_ensg_pc <- grepl("^ENSG", protein_coding_genes)
map_symbol <- suppressMessages(bitr(protein_coding_genes[!is_ensg_pc], fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Hs.eg.db))
colnames(map_symbol)[1] <- "query_gene"
map_ensg <- suppressMessages(bitr(protein_coding_genes[is_ensg_pc], fromType = "ENSEMBL", toType = "ENTREZID", OrgDb = org.Hs.eg.db))
colnames(map_ensg)[1] <- "query_gene"
gene_entrez_map <- unique(rbind(map_symbol, map_ensg))
cat("protein_coding genes successfully mapped to ENTREZID:", nrow(gene_entrez_map), "/", length(protein_coding_genes), "\n\n")

raw <- readRDS(file.path(PROJECT_ROOT, "rerun/09_aging_ncRNA/results/pseudobulk/pseudobulk_all.rds"))
pseudobulk_list <- raw$pseudobulk
donor_meta_list <- raw$donor_meta

partner_files <- list.files(partners_dir, pattern = "_partners_top200\\.csv$", full.names = TRUE)

all_go_hits <- list()
all_kegg_hits <- list()
master_rows <- list()

for (f in partner_files) {
  ptbl <- read.csv(f)
  u <- ptbl$analysis_unit[1]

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

  for (g in unique(ptbl$ncRNA_gene)) {
    sub <- ptbl[ptbl$ncRNA_gene == g, ]
    tier <- sub$tier[1]
    fdr_val <- sub$FDR_ncRNA_subset[1]
    partner_entrez <- unique(gene_entrez_map$ENTREZID[gene_entrez_map$query_gene %in% sub$mRNA_gene])

    if (length(partner_entrez) < MIN_PARTNER_ENTREZ) {
      master_rows[[paste(u, g)]] <- data.frame(analysis_unit = u, ncRNA_gene = g, tier = tier, FDR_ncRNA_subset = fdr_val,
                                                 n_partner_mRNA = nrow(sub), n_partner_entrez_mapped = length(partner_entrez),
                                                 n_GO_BP_sig_fdr025 = NA, n_KEGG_sig_fdr025 = NA)
      next
    }

    ego <- tryCatch(enrichGO(gene = partner_entrez, universe = bg_entrez, OrgDb = org.Hs.eg.db,
                              ont = "BP", keyType = "ENTREZID", pAdjustMethod = "BH",
                              pvalueCutoff = 1, qvalueCutoff = 1), error = function(e) NULL)
    ekegg <- tryCatch(enrichKEGG(gene = partner_entrez, universe = bg_entrez, organism = "hsa",
                                  pAdjustMethod = "BH", pvalueCutoff = 1, qvalueCutoff = 1), error = function(e) NULL)

    n_go_sig <- if (!is.null(ego)) sum(ego@result$p.adjust < FDR_CUTOFF_REPORT) else NA
    n_kegg_sig <- if (!is.null(ekegg)) sum(ekegg@result$p.adjust < FDR_CUTOFF_REPORT) else NA

    if (!is.null(ego) && !is.na(n_go_sig) && n_go_sig > 0) {
      hits <- ego@result[ego@result$p.adjust < FDR_CUTOFF_REPORT, c("ID", "Description", "GeneRatio", "BgRatio", "pvalue", "p.adjust", "Count")]
      hits$analysis_unit <- u; hits$ncRNA_gene <- g; hits$tier <- tier
      all_go_hits[[paste(u, g)]] <- hits
    }
    if (!is.null(ekegg) && !is.na(n_kegg_sig) && n_kegg_sig > 0) {
      khits <- ekegg@result[ekegg@result$p.adjust < FDR_CUTOFF_REPORT, c("ID", "Description", "GeneRatio", "BgRatio", "pvalue", "p.adjust", "Count")]
      khits$analysis_unit <- u; khits$ncRNA_gene <- g; khits$tier <- tier
      all_kegg_hits[[paste(u, g, "kegg")]] <- khits
    }

    master_rows[[paste(u, g)]] <- data.frame(analysis_unit = u, ncRNA_gene = g, tier = tier, FDR_ncRNA_subset = fdr_val,
                                               n_partner_mRNA = nrow(sub), n_partner_entrez_mapped = length(partner_entrez),
                                               n_GO_BP_sig_fdr025 = n_go_sig, n_KEGG_sig_fdr025 = n_kegg_sig)
  }
  cat(sprintf("[done] %s: GO/KEGG enrichment finished for all candidate ncRNAs of this subtype (%d background genes)\n", u, length(bg_entrez)))
}

master_tbl <- do.call(rbind, master_rows)
master_tbl <- master_tbl[order(-master_tbl$n_GO_BP_sig_fdr025), ]
write.csv(master_tbl, file.path(out_dir, "ncRNA_partner_enrichment_summary.csv"), row.names = FALSE)

if (length(all_go_hits) > 0) {
  go_tbl <- do.call(rbind, all_go_hits)
  write.csv(go_tbl, file.path(out_dir, "GO_BP_hits_fdr025.csv"), row.names = FALSE)
}
if (length(all_kegg_hits) > 0) {
  kegg_tbl <- do.call(rbind, all_kegg_hits)
  write.csv(kegg_tbl, file.path(out_dir, "KEGG_hits_fdr025.csv"), row.names = FALSE)
}

cat("\n=== Summary of GO/KEGG enrichment of candidate ncRNA partner genes (sorted by number of significant GO terms, top 20) ===\n")
print(head(master_tbl, 20), row.names = FALSE)
cat("\nGO BP FDR<0.25 hit candidate ncRNA count:", length(all_go_hits), "/", nrow(master_tbl), "\n")
cat("KEGG FDR<0.25 hit candidate ncRNA count:", length(all_kegg_hits), "/", nrow(master_tbl), "\n")
cat("\nDone.\n")
