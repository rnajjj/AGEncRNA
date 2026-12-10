# Purpose: directly check, in the merged expression matrix, whether the mitochondrial genes are (a) absent as rows, (b) present but named by
# Ensembl ID rather than a "MT-" symbol so the pattern does not match, or (c) present and correctly named but with truly zero counts.
# Use the standard Ensembl IDs of the 13 mitochondrial protein-coding genes to query rownames directly, and verify the raw counts (rather than
# relying on the percent.mt meta.data column, which may be outdated).

# Data root (original workspace with the rds files and results/) is set by the AGENCRNA_ROOT environment variable; see configs/paths.example.env
PROJECT_ROOT <- Sys.getenv("AGENCRNA_ROOT")
if (!nzchar(PROJECT_ROOT)) stop("Please set the AGENCRNA_ROOT environment variable first")

library(Seurat)
library(dplyr)

in_path <- file.path(PROJECT_ROOT, "test/01_reproduce_original_clustering/results/reproduced_clustered_obj.rds")
out_dir <- file.path(PROJECT_ROOT, "test/05_sample_level_qc_audit/results")

t0 <- Sys.time()
cat("Start reading:", format(t0), "\n")
seurat_obj <- readRDS(in_path)
cat("Read complete, elapsed:", format(Sys.time() - t0), "\n")

all_genes <- rownames(seurat_obj[["RNA"]])
cat("Total number of genes:", length(all_genes), "\n")

## 1. Which genes currently match ^MT-
mt_symbol_genes <- grep("^MT-", all_genes, value = TRUE)
cat("\nNumber of genes matching ^MT-:", length(mt_symbol_genes), "\n")
print(mt_symbol_genes)

## 2. Standard Ensembl IDs of the 13 mitochondrial protein-coding genes; query directly whether they exist in ID form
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
cat("\nMitochondrial genes present in rownames in Ensembl ID form:\n")
print(found_as_id)

## 3. Also check for versions such as "MT-ND1.1" that got a suffix from make.unique because of duplicate names
mt_related <- all_genes[grepl("MT-|ENSG00000198888|ENSG00000198763|ENSG00000198804|ENSG00000198712|ENSG00000228253|ENSG00000198899|ENSG00000198938|ENSG00000198840|ENSG00000212907|ENSG00000198886|ENSG00000198786|ENSG00000198695|ENSG00000198727", all_genes, ignore.case = FALSE)]
cat("\nAll row names related to mitochondrial genes (symbol or ID):\n")
print(mt_related)

## 4. Define "anomalous sample" and "normal sample" groups (from the stage 05 results)
md <- seurat_obj@meta.data
bad_samples <- c("SRR21728214","SRR21728292","SRR21728294",  # batch 109
                 "SRR23698258","SRR23698262","SRR23698263","SRR23698267","SRR23698269",
                 "SRR23698279","SRR23698280","SRR23698281","SRR23698346","SRR23698347",
                 "SRR23698348","SRR23698349","SRR23698350","SRR23698351","SRR23698358",
                 "SRR23698359","SRR23698360","SRR23698361","SRR23698362","SRR23698363",
                 "SRR23698452","SRR23698453")  # batch 110 (22 samples)
good_pair_sample <- "SRR23698260"  # same person as SRR23698258 (110_260), used as the cleanest control

## 5. Verify the raw counts: regardless of what percent.mt in meta.data says, directly from the counts matrix
##    take the currently known MT- genes (mt_symbol_genes) and look at the raw UMI counts of these genes in cells of the "anomalous samples" and "control samples"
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

cat("\n=== Verifying the raw counts matrix (not relying on the percent.mt column of meta.data) ===\n")
result_list <- list()
for (s in c(bad_samples[1:3], good_pair_sample, "SRR23698258")) {  # three from batch109 + good control sample + bad control sample
  r <- check_cells(s)
  if (!is.null(r)) result_list[[s]] <- r
}
result_df <- do.call(rbind, result_list)
print(result_df)
write.csv(result_df, file.path(out_dir, "mt_gene_raw_counts_check.csv"), row.names = FALSE)

## 6. Extra check: whether the total UMI of cells in these anomalous samples across "all genes" is also low (to tell an overall detection-rate problem from an MT-gene-only problem)
cat("\nAll done, total elapsed:", format(Sys.time() - t0), "\n")
