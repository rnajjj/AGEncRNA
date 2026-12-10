# Stage 8: Option A/B barely overlap at the gene level (Jaccard≈0); check consistency at the pathway/functional level instead.
# For each subtype, run GO (BP) enrichment separately on Option A significant genes and Option B (threshold 10) significant genes,
# using all genes actually tested by that option as background (not the default whole genome), and compare the overlap of significant pathways.

# Data root (original workspace with the rds files and results/) is set by the AGENCRNA_ROOT environment variable; see configs/paths.example.env
PROJECT_ROOT <- Sys.getenv("AGENCRNA_ROOT")
if (!nzchar(PROJECT_ROOT)) stop("Please set the AGENCRNA_ROOT environment variable first")

suppressPackageStartupMessages({
  library(clusterProfiler)
  library(org.Hs.eg.db)
  library(dplyr)
})

FDR_CUTOFF <- 0.05          # Significance threshold for DE results
MIN_GENES_FOR_ENRICH <- 5   # No enrichment below this number (statistically meaningless)
ENRICH_PVALUE_CUTOFF <- 0.1 # p-value threshold for the enrichment test (relaxed because the input gene sets are small; a stricter cutoff would detect nothing)
OPTIONB_THRESHOLD <- 10

dirA <- file.path(PROJECT_ROOT, "rerun/09_aging_ncRNA/results/DE_optionA_dream")
dirB <- file.path(file.path(PROJECT_ROOT, "rerun/09_aging_ncRNA/results/DE_optionB_subset"),
                   paste0("threshold_", OPTIONB_THRESHOLD))
out_dir <- file.path(PROJECT_ROOT, "rerun/09_aging_ncRNA/results/AB_pathway_agreement")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# Gene identifiers mix HGNC symbols and Ensembl IDs (genes without a symbol use ENSG as row names),
# convert to Entrez IDs separately with the SYMBOL and ENSEMBL keytypes and take the union of the results.
resolve_entrez <- function(genes) {
  genes <- unique(genes)
  is_ensg <- grepl("^ENSG", genes)
  out <- data.frame(gene = character(0), ENTREZID = character(0))
  if (any(!is_ensg)) {
    m1 <- tryCatch(bitr(genes[!is_ensg], fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Hs.eg.db),
                    error = function(e) NULL)
    if (!is.null(m1)) out <- rbind(out, data.frame(gene = m1$SYMBOL, ENTREZID = m1$ENTREZID))
  }
  if (any(is_ensg)) {
    m2 <- tryCatch(bitr(genes[is_ensg], fromType = "ENSEMBL", toType = "ENTREZID", OrgDb = org.Hs.eg.db),
                    error = function(e) NULL)
    if (!is.null(m2)) out <- rbind(out, data.frame(gene = m2$ENSEMBL, ENTREZID = m2$ENTREZID))
  }
  unique(out)
}

run_go <- function(sig_genes, universe_genes) {
  if (length(sig_genes) < MIN_GENES_FOR_ENRICH) return(NULL)
  sig_map <- resolve_entrez(sig_genes)
  uni_map <- resolve_entrez(universe_genes)
  if (nrow(sig_map) < MIN_GENES_FOR_ENRICH) return(NULL)
  ego <- tryCatch(
    enrichGO(gene = unique(sig_map$ENTREZID), universe = unique(uni_map$ENTREZID),
             OrgDb = org.Hs.eg.db, ont = "BP", pAdjustMethod = "BH",
             pvalueCutoff = ENRICH_PVALUE_CUTOFF, qvalueCutoff = 1, readable = TRUE),
    error = function(e) { cat("  enrichGO error:", conditionMessage(e), "\n"); NULL }
  )
  if (is.null(ego) || nrow(ego@result) == 0) return(NULL)
  ego@result
}

units_tag <- gsub("_Age_results\\.csv$", "", basename(list.files(dirA, pattern = "_Age_results\\.csv$")))

rows <- list()
for (tag in units_tag) {
  pathA <- file.path(dirA, paste0(tag, "_Age_results.csv"))
  pathB <- file.path(dirB, paste0(tag, "_Age_results.csv"))
  if (!file.exists(pathA) || !file.exists(pathB)) next

  resA <- read.csv(pathA); resB <- read.csv(pathB)
  sigA <- resA$gene[!is.na(resA$adj.P.Val) & resA$adj.P.Val < FDR_CUTOFF]
  sigB <- resB$gene[!is.na(resB$FDR) & resB$FDR < FDR_CUTOFF]

  cat(sprintf("\n[%s] Option A significant genes=%d, Option B significant genes=%d\n", tag, length(sigA), length(sigB)))
  if (length(sigA) < MIN_GENES_FOR_ENRICH || length(sigB) < MIN_GENES_FOR_ENRICH) {
    cat("  Too few genes, skipping enrichment analysis\n")
    rows[[tag]] <- data.frame(analysis_unit = tag, n_sig_A = length(sigA), n_sig_B = length(sigB),
                               n_GOterm_A = NA, n_GOterm_B = NA, n_GOterm_overlap = NA, jaccard_pathway = NA,
                               reason = "Too few genes (<5)")
    next
  }

  egoA <- run_go(sigA, resA$gene)
  egoB <- run_go(sigB, resB$gene)

  termsA <- if (!is.null(egoA)) egoA$ID[egoA$p.adjust < ENRICH_PVALUE_CUTOFF] else character(0)
  termsB <- if (!is.null(egoB)) egoB$ID[egoB$p.adjust < ENRICH_PVALUE_CUTOFF] else character(0)
  overlap_terms <- intersect(termsA, termsB)
  union_n <- length(union(termsA, termsB))
  jac <- if (union_n > 0) length(overlap_terms) / union_n else NA

  cat(sprintf("  Option A significant GO terms=%d, Option B significant GO terms=%d, overlap=%d, Jaccard=%.3f\n",
              length(termsA), length(termsB), length(overlap_terms), jac))

  if (!is.null(egoA)) write.csv(egoA, file.path(out_dir, paste0(tag, "_GO_A.csv")), row.names = FALSE)
  if (!is.null(egoB)) write.csv(egoB, file.path(out_dir, paste0(tag, "_GO_B.csv")), row.names = FALSE)

  rows[[tag]] <- data.frame(analysis_unit = tag, n_sig_A = length(sigA), n_sig_B = length(sigB),
                             n_GOterm_A = length(termsA), n_GOterm_B = length(termsB),
                             n_GOterm_overlap = length(overlap_terms), jaccard_pathway = round(jac, 3),
                             overlap_term_names = if (length(overlap_terms) > 0)
                               paste(egoA$Description[match(overlap_terms, egoA$ID)], collapse = ";") else "",
                             reason = NA)
}

summary_tbl <- do.call(rbind, rows)
write.csv(summary_tbl, file.path(out_dir, "AB_pathway_agreement_summary.csv"), row.names = FALSE)
cat("\n=== Pathway-level agreement summary ===\n")
print(summary_tbl[, c("analysis_unit","n_sig_A","n_sig_B","n_GOterm_A","n_GOterm_B","n_GOterm_overlap","jaccard_pathway")], row.names = FALSE)
cat("\nSaved to:", out_dir, "\nDone.\n")
