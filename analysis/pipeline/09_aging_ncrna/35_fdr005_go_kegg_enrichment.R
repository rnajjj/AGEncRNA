# For the 19 (candidate ncRNA x cell type) records with FDR<0.05, run GO(BP)+KEGG enrichment (ORA) with clusterProfiler.
# Partner genes: the Top200 computed by the final version of script 27 (after 3 rounds of fixes) (as confirmed by the user, keep the fixed Top200,
# the visual inspection of histograms in script 34 failed to find a universal fixed correlation threshold, so changing the threshold was abandoned).
# Background genes (universe): the protein_coding genes actually retained after edgeR filterByExpr for this cell type and used in the batch fixed-effect model
# testing (consistent with scripts 27/28, not the whole genome, to avoid the background inflation bias common in ORA).
# The method is consistent with script 28, the differences being: (1) scope narrowed to these 19 records with FDR<0.05, organized and archived specially;
# (2) outputs are all saved under final_ncRNA_candidate_summary/, with a file structure consistent with earlier archives.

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

out_dir <- file.path(PROJECT_ROOT, "rerun/09_aging_ncRNA/results/final_ncRNA_candidate_summary")
enrich_dir <- file.path(out_dir, "FDR0.05_GO_KEGG_enrichment")
dir.create(enrich_dir, recursive = TRUE, showWarnings = FALSE)

partners_dir <- file.path(PROJECT_ROOT, "rerun/09_aging_ncRNA/results/ncRNA_mRNA_partners")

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

cand005_master <- read.csv(file.path(out_dir, "FDR0.05_ncRNA\u57fa\u56e0\u6e05\u5355.csv"), check.names = FALSE, fileEncoding = "UTF-8")
units <- unique(cand005_master[["\u7ec6\u80de\u7c7b\u578b"]])

all_go_hits <- list()
all_kegg_hits <- list()
master_rows <- list()

for (u in units) {
  unit_tag <- gsub("[^A-Za-z0-9]+", "_", u)
  ptbl <- read.csv(file.path(partners_dir, paste0(unit_tag, "_partners_top200.csv")))
  ptbl <- ptbl[ptbl$tier == "high_confidence", ]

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
    fdr_val <- sub$FDR_ncRNA_subset[1]
    partner_entrez <- unique(gene_entrez_map$ENTREZID[gene_entrez_map$query_gene %in% sub$mRNA_gene])

    ego <- tryCatch(enrichGO(gene = partner_entrez, universe = bg_entrez, OrgDb = org.Hs.eg.db,
                              ont = "BP", keyType = "ENTREZID", pAdjustMethod = "BH",
                              pvalueCutoff = 1, qvalueCutoff = 1), error = function(e) NULL)
    ekegg <- tryCatch(enrichKEGG(gene = partner_entrez, universe = bg_entrez, organism = "hsa",
                                  pAdjustMethod = "BH", pvalueCutoff = 1, qvalueCutoff = 1), error = function(e) NULL)

    n_go_sig <- if (!is.null(ego)) sum(ego@result$p.adjust < FDR_CUTOFF_REPORT) else NA
    n_kegg_sig <- if (!is.null(ekegg)) sum(ekegg@result$p.adjust < FDR_CUTOFF_REPORT) else NA

    fname_tag <- paste0(unit_tag, "_", gsub("[^A-Za-z0-9.-]+", "_", g))
    if (!is.null(ego)) write.csv(ego@result, file.path(enrich_dir, paste0(fname_tag, "_GO_BP_full.csv")), row.names = FALSE)
    if (!is.null(ekegg)) write.csv(ekegg@result, file.path(enrich_dir, paste0(fname_tag, "_KEGG_full.csv")), row.names = FALSE)

    if (!is.null(ego) && !is.na(n_go_sig) && n_go_sig > 0) {
      hits <- ego@result[ego@result$p.adjust < FDR_CUTOFF_REPORT, c("ID", "Description", "GeneRatio", "BgRatio", "pvalue", "p.adjust", "Count")]
      hits$analysis_unit <- u; hits$ncRNA_gene <- g
      all_go_hits[[paste(u, g)]] <- hits
    }
    if (!is.null(ekegg) && !is.na(n_kegg_sig) && n_kegg_sig > 0) {
      khits <- ekegg@result[ekegg@result$p.adjust < FDR_CUTOFF_REPORT, c("ID", "Description", "GeneRatio", "BgRatio", "pvalue", "p.adjust", "Count")]
      khits$analysis_unit <- u; khits$ncRNA_gene <- g
      all_kegg_hits[[paste(u, g, "kegg")]] <- khits
    }

    master_rows[[paste(u, g)]] <- data.frame(analysis_unit = u, ncRNA_gene = g, FDR_ncRNA_subset = fdr_val,
                                               n_partner_mRNA = nrow(sub), n_partner_entrez_mapped = length(partner_entrez),
                                               n_background_genes = length(bg_entrez),
                                               n_GO_BP_sig_fdr025 = n_go_sig, n_KEGG_sig_fdr025 = n_kegg_sig)
  }
  cat(sprintf("[done] %s: GO/KEGG enrichment of FDR<0.05 candidate ncRNAs of this subtype finished (%d background genes)\n", u, length(bg_entrez)))
}

master_tbl <- do.call(rbind, master_rows)
master_tbl <- master_tbl[order(-master_tbl$n_GO_BP_sig_fdr025), ]
write.csv(master_tbl, file.path(enrich_dir, "FDR0.05_GO_KEGG_enrichment_summary.csv"), row.names = FALSE)

if (length(all_go_hits) > 0) write.csv(do.call(rbind, all_go_hits), file.path(enrich_dir, "FDR0.05_GO_BP_hits_fdr025.csv"), row.names = FALSE)
if (length(all_kegg_hits) > 0) write.csv(do.call(rbind, all_kegg_hits), file.path(enrich_dir, "FDR0.05_KEGG_hits_fdr025.csv"), row.names = FALSE)

cat("\n=== FDR<0.05 candidate ncRNA partner gene GO/KEGG enrichment summary ===\n")
print(master_tbl, row.names = FALSE)
cat("\nGO BP FDR<0.25 hit candidate count:", length(all_go_hits), "/", nrow(master_tbl), "\n")
cat("KEGG FDR<0.25 hit candidate count:", length(all_kegg_hits), "/", nrow(master_tbl), "\n")
cat("\nDone.\n")
