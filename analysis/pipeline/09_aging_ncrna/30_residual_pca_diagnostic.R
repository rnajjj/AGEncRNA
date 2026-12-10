# Stage 8 ncRNA-focused analysis - diagnostic for expert review comments: verify whether omitting the design argument in removeBatchEffect()
# regressed out the age signal as a batch effect.
# For each cell type with candidate ncRNAs, build 3 versions of the expression matrix:
#   (1) raw: raw logCPM (after TMM normalization, no confounder removal), used as the reference baseline
#   (2) no_design: removeBatchEffect(batch=exp_names, batch2=Sex) as currently used in script 27, without design (buggy version)
#   (3) with_design: fixed removeBatchEffect(..., design=model.matrix(~age_c)), protecting the age signal
# Run PCA on each version (donor x gene matrix, prcomp, no gene-level standardization to keep comparability),
# take the first 5 PCs and run a univariate linear regression of each PC on age_c/exp_names/Sex, recording R².
# Criterion: if (2) vs (1) shows a large drop in age_c R² (especially for PCs where age_c was originally strongly explanatory),
# and (3) vs (2) shows clear recovery, the diagnosis that "omitting design lets batch absorb the age signal" is confirmed.

# Data root (original workspace with the rds files and results/) is set by the AGENCRNA_ROOT environment variable; see configs/paths.example.env
PROJECT_ROOT <- Sys.getenv("AGENCRNA_ROOT")
if (!nzchar(PROJECT_ROOT)) stop("Please set the AGENCRNA_ROOT environment variable first")

suppressPackageStartupMessages({
  library(edgeR)
  library(limma)
})

MIN_CELLS_PER_DONOR <- 20
N_PC_CHECK <- 5

raw <- readRDS(file.path(PROJECT_ROOT, "rerun/09_aging_ncRNA/results/pseudobulk/pseudobulk_all.rds"))
pseudobulk_list <- raw$pseudobulk
donor_meta_list <- raw$donor_meta

subset_dir <- file.path(PROJECT_ROOT, "rerun/09_aging_ncRNA/results/ncRNA_subset_DE")
out_dir <- file.path(PROJECT_ROOT, "rerun/09_aging_ncRNA/results/residual_diagnostic")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

units <- names(pseudobulk_list)
all_rows <- list()

for (u in units) {
  unit_tag <- gsub("[^A-Za-z0-9]+", "_", u)
  subset_f <- file.path(subset_dir, paste0(unit_tag, "_ncRNA_subset_results.csv"))
  if (!file.exists(subset_f)) next
  cand <- read.csv(subset_f)
  if (sum(cand$FDR_ncRNA_subset < 0.25) == 0) next

  pb <- pseudobulk_list[[u]]
  dm <- donor_meta_list[[u]]
  keep <- dm$gender %in% c("F", "M") & dm$n_cells >= MIN_CELLS_PER_DONOR
  dm2 <- dm[keep, ]
  dm2$Sex <- factor(dm2$gender, levels = c("F", "M"))
  dm2$age_c <- dm2$age - mean(dm2$age)
  dm2$exp_names <- factor(dm2$exp_names)
  pb2 <- pb[, dm2$personid, drop = FALSE]

  n_batches <- length(unique(dm2$exp_names))
  min_batch_size <- min(table(dm2$exp_names))

  y <- DGEList(counts = pb2, samples = dm2)
  design_full <- model.matrix(~ age_c + Sex + exp_names, data = dm2)
  keep_genes <- filterByExpr(y, design = design_full)
  y <- y[keep_genes, , keep.lib.sizes = FALSE]
  y <- calcNormFactors(y, method = "TMM")
  logcpm_raw <- cpm(y, log = TRUE)

  logcpm_nodesign <- removeBatchEffect(logcpm_raw, batch = dm2$exp_names, batch2 = dm2$Sex)

  design_age <- model.matrix(~ age_c, data = dm2)
  logcpm_withdesign <- removeBatchEffect(logcpm_raw, batch = dm2$exp_names, batch2 = dm2$Sex, design = design_age)

  versions <- list(raw = logcpm_raw, no_design = logcpm_nodesign, with_design = logcpm_withdesign)

  for (vname in names(versions)) {
    mat <- versions[[vname]]
    pca <- prcomp(t(mat), scale. = FALSE)
    var_explained <- (pca$sdev^2 / sum(pca$sdev^2))[1:N_PC_CHECK]
    for (pc_i in seq_len(N_PC_CHECK)) {
      pc_vec <- pca$x[, pc_i]
      r2_age <- summary(lm(pc_vec ~ dm2$age_c))$r.squared
      r2_batch <- summary(lm(pc_vec ~ dm2$exp_names))$r.squared
      r2_sex <- summary(lm(pc_vec ~ dm2$Sex))$r.squared
      all_rows[[paste(u, vname, pc_i)]] <- data.frame(
        analysis_unit = u, n_donors = nrow(dm2), n_batches = n_batches, min_batch_size = min_batch_size,
        version = vname, PC = pc_i, pct_var_explained = round(100 * var_explained[pc_i], 1),
        R2_age_c = round(r2_age, 4), R2_exp_names = round(r2_batch, 4), R2_sex = round(r2_sex, 4)
      )
    }
  }
  cat(sprintf("[done] %s: raw/no_design/with_design PCA diagnostics for all three versions finished\n", u))
}

result_tbl <- do.call(rbind, all_rows)
write.csv(result_tbl, file.path(out_dir, "residual_pca_diagnostic.csv"), row.names = FALSE)

cat("\n=== age_c R² of PC1 for each cell type, comparison of the three versions (core diagnostic result) ===\n")
pc1 <- result_tbl[result_tbl$PC == 1, ]
print(pc1[order(pc1$analysis_unit, pc1$version), c("analysis_unit","version","pct_var_explained","R2_age_c","R2_exp_names","R2_sex")], row.names = FALSE)

cat("\n=== Sum of age_c R² over the first 5 PCs for each cell type (rough measure of overall retained age signal) ===\n")
agg <- aggregate(R2_age_c ~ analysis_unit + version, data = result_tbl, FUN = sum)
agg <- agg[order(agg$analysis_unit, agg$version), ]
print(agg, row.names = FALSE)

cat("\nDone.\n")
