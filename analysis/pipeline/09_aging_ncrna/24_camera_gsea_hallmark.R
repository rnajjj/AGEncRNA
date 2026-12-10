# Exploratory pathway enrichment (the user explicitly asked to skip the null diagnostics and look at the signal first).
# The main analysis uses limma::camera (explicitly corrects for inter-gene correlation; more conservative than the competitive test of fgsea),
# fgsea is used only for ranked visualization plots, not as a basis for judgment.
# The ranking statistic is the t value of the Age coefficient from the batch fixed-effect model (script 19) (approximated as logFC/sqrt(1/F), using the direction of edgeR's F statistic directly).
# Gene sets: MSigDB Hallmark (50 sets; small testing burden, higher pathway specificity than GO BP).
# Nature of results: exploratory, not validated by null/permutation tests; must be clearly labeled in the report.

# Data root (original workspace with the rds files and results/) is set by the AGENCRNA_ROOT environment variable; see configs/paths.example.env
PROJECT_ROOT <- Sys.getenv("AGENCRNA_ROOT")
if (!nzchar(PROJECT_ROOT)) stop("Please set the AGENCRNA_ROOT environment variable first")

suppressPackageStartupMessages({
  library(limma)
  library(msigdbr)
  library(edgeR)
  library(dplyr)
})

dir_path <- file.path(PROJECT_ROOT, "rerun/09_aging_ncRNA/results/DE_fixedeffect_batch")
out_dir <- file.path(PROJECT_ROOT, "rerun/09_aging_ncRNA/results/camera_hallmark")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

FOCUS_UNITS <- c("Whole_PBMC", "CD14_monocyte", "Naive_CD4_T_cell", "Naive_B_cell")

# Hallmark gene sets (human, symbol)
hallmark <- msigdbr(species = "Homo sapiens", category = "H")
hallmark_list <- split(hallmark$gene_symbol, hallmark$gs_name)
cat("Number of Hallmark gene sets:", length(hallmark_list), "\n\n")

# camera needs a gene expression matrix (logCPM) + design matrix + contrast column, not a list of t values directly;
# rebuild a voom-style logCPM from edgeR's y$counts and run the camera test with the original design.
raw <- readRDS(file.path(PROJECT_ROOT, "rerun/09_aging_ncRNA/results/pseudobulk/pseudobulk_all.rds"))
pseudobulk_list <- raw$pseudobulk
donor_meta_list <- raw$donor_meta
MIN_CELLS_PER_DONOR <- 20

unit_name_map <- c("CD14_monocyte"="CD14 monocyte", "Naive_CD4_T_cell"="Naive CD4 T cell",
                    "Naive_B_cell"="Naive B cell", "Whole_PBMC"="Whole_PBMC")

all_camera <- list()
for (tag in FOCUS_UNITS) {
  u <- unit_name_map[[tag]]
  pb <- pseudobulk_list[[u]]
  dm <- donor_meta_list[[u]]
  dm2 <- dm[dm$gender %in% c("F","M") & dm$n_cells >= MIN_CELLS_PER_DONOR, ]
  dm2$Sex <- factor(dm2$gender, levels = c("F","M"))
  dm2$age_c <- dm2$age - mean(dm2$age)
  dm2$exp_names <- factor(dm2$exp_names)
  pb2 <- pb[, dm2$personid, drop = FALSE]

  y <- DGEList(counts = pb2, samples = dm2)
  design <- model.matrix(~ age_c + Sex + exp_names, data = dm2)
  keep_genes <- filterByExpr(y, design = design)
  y <- y[keep_genes, , keep.lib.sizes = FALSE]
  y <- calcNormFactors(y, method = "TMM")
  logcpm <- cpm(y, log = TRUE)

  # Gene ID mapping: row names mix symbols and ENSG; camera matches gene sets by symbol, so ENSG-style rows naturally fail to match (ignored)
  idx <- ids2indices(hallmark_list, rownames(logcpm))
  idx <- idx[sapply(idx, length) >= 5]  # Skip gene sets with too few genes actually measured

  age_col <- grep("^age_c$", colnames(design), value = TRUE)
  cam <- camera(logcpm, idx, design, contrast = age_col)
  cam$pathway <- rownames(cam)
  cam$analysis_unit <- u

  write.csv(cam, file.path(out_dir, paste0(tag, "_camera_hallmark.csv")), row.names = FALSE)
  all_camera[[tag]] <- cam[, c("analysis_unit","pathway","NGenes","Direction","PValue","FDR")]

  cat(sprintf("[%s] Tested %d Hallmark pathways, number of pathways with FDR<0.25=%d\n", u, nrow(cam), sum(cam$FDR < 0.25)))
}

combined <- do.call(rbind, all_camera)
combined <- combined[order(combined$analysis_unit, combined$PValue), ]
write.csv(combined, file.path(out_dir, "camera_hallmark_all_units.csv"), row.names = FALSE)

cat("\n=== Hallmark pathways with FDR<0.25 per subtype (exploratory threshold) ===\n")
print(combined[combined$FDR < 0.25, ], row.names = FALSE)

cat("\n=== Top 5 ranked pathways per subtype (regardless of significance) ===\n")
for (u in unique(combined$analysis_unit)) {
  cat("\n--", u, "--\n")
  print(head(combined[combined$analysis_unit == u, ], 5), row.names = FALSE)
}

cat("\nDone.\n")
