# Step 16: the negative control of script 15 (random mRNA genes) itself has a median R² of 0.048, with 31.8% above 0.3, indicating that this
# data contains some shared donor-level structure spanning almost all genes. What this structure is (technical or
# real biological signal) directly affects how to tell this story to the supervisor; check whether candidate covariates can explain it.
#
# Method: for each unit, recompute the PCA of the pathway score matrix (same construction as script 15, K=min(10,
# floor(n_donors/4)) principal components), and regress the PC1 and PC2 with the largest explained variance each on candidate covariates with a simple
# linear regression, reporting R²:
#   - age, gender/Sex, exp_names (batch) -- script 02 already checked once at the level of "PCs of the mRNA residual matrix itself"
#     (result approx. 0); this time we check a different transformation, the "pathway-score-matrix PCA",
#     re-verifying, and the old conclusion cannot be copied directly
#   - total UMI count, number of detected genes (library complexity) -- script 09 checked once on a different phenomenon, "single-pathway correlation"
#     (result: unchanged after control); this time we take the opportunity to test again on the new phenomenon (PCA-reconstructed negative control)
#   - n_cells (number of cells contributed by that donor)
# If none can explain it, record it honestly as "unexplained residual structure" and do not force an attribution.

# Data root (original workspace with the rds files and results/) is set by the AGENCRNA_ROOT environment variable; see configs/paths.example.env
PROJECT_ROOT <- Sys.getenv("AGENCRNA_ROOT")
if (!nzchar(PROJECT_ROOT)) stop("Please set the AGENCRNA_ROOT environment variable first")

suppressPackageStartupMessages({
  library(msigdbr)
  library(edgeR)
  library(dplyr)
})

MIN_PATHWAY_GENES <- 5
MAX_PC <- 10

PROGRESS_FILE <- file.path(PROJECT_ROOT, "corre_test/logs/16_progress.txt")
write_progress <- function(msg) {
  cat(sprintf("[%s] %s\n", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), msg),
      file = PROGRESS_FILE, append = TRUE)
}
cat("", file = PROGRESS_FILE)
write_progress("Script started")

score_pathways <- function(resid_mat, mrna_genes, pathway_list) {
  z <- t(scale(t(resid_mat[mrna_genes, , drop = FALSE])))
  scores <- list(); kept_pathways <- character(0)
  for (pname in names(pathway_list)) {
    genes_in_bg <- intersect(pathway_list[[pname]], mrna_genes)
    if (length(genes_in_bg) < MIN_PATHWAY_GENES) next
    scores[[pname]] <- colMeans(z[genes_in_bg, , drop = FALSE], na.rm = TRUE)
    kept_pathways <- c(kept_pathways, pname)
  }
  score_mat <- do.call(rbind, scores); rownames(score_mat) <- kept_pathways
  score_mat
}

hallmark <- msigdbr(species = "Homo sapiens", collection = "H")
pathway_list <- split(hallmark$gene_symbol, hallmark$gs_name)

res_dir <- file.path(PROJECT_ROOT, "corre_test/results/clean_residuals")
out_dir <- file.path(PROJECT_ROOT, "corre_test/results/baseline_prediction")
units_summary <- read.csv(file.path(PROJECT_ROOT, "corre_test/results/clean_residuals_summary.csv"))
units <- units_summary$analysis_unit
raw <- readRDS(file.path(PROJECT_ROOT, "rerun/09_aging_ncRNA/results/pseudobulk/pseudobulk_all.rds"))

all_rows <- list()
for (u_i in seq_along(units)) {
  u <- units[u_i]
  unit_tag <- gsub("[^A-Za-z0-9]+", "_", u)
  gl <- readRDS(file.path(res_dir, paste0(unit_tag, "_gene_lists.rds")))
  resid_mat <- readRDS(file.path(res_dir, paste0(unit_tag, "_residuals.rds")))
  mrna_genes <- gl$mrna_genes
  dm2 <- gl$donor_meta

  score_mat <- score_pathways(resid_mat, mrna_genes, pathway_list)
  n_donors <- ncol(score_mat)
  k <- max(2, min(MAX_PC, floor(n_donors / 4)))
  pr <- prcomp(t(score_mat), center = TRUE, scale. = TRUE)
  k <- min(k, ncol(pr$x))
  X_pc <- pr$x[, seq_len(k), drop = FALSE]
  var_explained <- (pr$sdev^2 / sum(pr$sdev^2))[seq_len(k)]

  pb_raw <- raw$pseudobulk[[u]][, dm2$personid, drop = FALSE]
  total_umi <- colSums(pb_raw)[rownames(X_pc)]
  n_genes_detected <- colSums(pb_raw > 0)[rownames(X_pc)]

  dm_aligned <- dm2[match(rownames(X_pc), dm2$personid), ]
  covar_df <- data.frame(
    age = dm_aligned$age,
    gender = as.factor(dm_aligned$gender),
    exp_names = as.factor(dm_aligned$exp_names),
    n_cells = dm_aligned$n_cells,
    log_umi = log2(total_umi),
    n_genes_detected = n_genes_detected
  )

  for (pc_i in 1:min(2, k)) {
    pc_vec <- X_pc[, pc_i]
    for (cv in c("age", "gender", "exp_names", "n_cells", "log_umi", "n_genes_detected")) {
      fit <- tryCatch(lm(pc_vec ~ covar_df[[cv]]), error = function(e) NULL)
      if (is.null(fit)) next
      r2 <- summary(fit)$r.squared
      f <- summary(fit)$fstatistic
      p_val <- if (!is.null(f)) pf(f[1], f[2], f[3], lower.tail = FALSE) else NA
      all_rows[[length(all_rows) + 1]] <- data.frame(
        analysis_unit = u, PC = paste0("PC", pc_i), pct_var_explained_by_PC = round(100*var_explained[pc_i],1),
        covariate = cv, r2 = r2, p_value = p_val
      )
    }
  }
  write_progress(sprintf("Finished unit %d/%d: %s (K=%d principal components, PC1 explains %.1f%% of variance)",
                          u_i, length(units), u, k, 100*var_explained[1]))
}

result_tbl <- do.call(rbind, all_rows)
write.csv(result_tbl, file.path(out_dir, "shared_structure_identity_check.csv"), row.names = FALSE)
write_progress("All done")

summary_txt <- file.path(out_dir, "shared_structure_identity_check_summary.txt")
sink(summary_txt, split = TRUE)
cat("=== R² of pathway PCA principal components (PC1/PC2) vs candidate covariates ===\n\n")
pc1_tbl <- result_tbl[result_tbl$PC == "PC1", ]
cat("--- PC1 vs each covariate (expanded by unit and covariate) ---\n")
print(pc1_tbl[order(pc1_tbl$analysis_unit, -pc1_tbl$r2), c("analysis_unit","pct_var_explained_by_PC","covariate","r2","p_value")], row.names = FALSE)
cat("\n--- Mean R² (PC1) of each covariate across the 11 units ---\n")
print(pc1_tbl %>% group_by(covariate) %>% summarise(mean_r2=mean(r2), max_r2=max(r2), n_sig_p05=sum(p_value<0.05,na.rm=TRUE), .groups="drop") %>% arrange(desc(mean_r2)), n=Inf)
cat("\n--- Mean R² (PC2) of each covariate across the 11 units ---\n")
pc2_tbl <- result_tbl[result_tbl$PC == "PC2", ]
print(pc2_tbl %>% group_by(covariate) %>% summarise(mean_r2=mean(r2), max_r2=max(r2), n_sig_p05=sum(p_value<0.05,na.rm=TRUE), .groups="drop") %>% arrange(desc(mean_r2)), n=Inf)
cat("\nDone.\n")
sink()
