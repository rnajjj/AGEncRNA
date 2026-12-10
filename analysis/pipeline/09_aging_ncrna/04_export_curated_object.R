# Stage 8 data handoff: export a lean, clean analysis object to data/raw/pbmc_67donor/
# - Keep raw counts(for TMM re-normalization) + normalized data layer(for single-cell-level co-expression analysis)
# - Drop scale.data (used only for clustering, not needed downstream, large)
# - Drop the DoubletFinder debugging columns (pANN_*/DF.classifications_*) and intermediate annotation columns from the 239 meta.data columns
# - Remove Unclassified_technical (23,900 technical/doublet cells, confirmed in Stage 7 as unsuitable for downstream analysis)

# Data root (original workspace with the rds files and results/) is set by the AGENCRNA_ROOT environment variable; see configs/paths.example.env
PROJECT_ROOT <- Sys.getenv("AGENCRNA_ROOT")
if (!nzchar(PROJECT_ROOT)) stop("Please set the AGENCRNA_ROOT environment variable first")

library(Seurat)

obj <- readRDS(file.path(PROJECT_ROOT, "rerun/08_reassembly/results/final_annotated_obj.rds"))
cat("Original cell count:", ncol(obj), " gene count:", nrow(obj), "\n")

# Remove technical cells
obj <- subset(obj, subset = Cell_Type_L1 != "Unclassified_technical")
cat("Cell count after removing Unclassified_technical:", ncol(obj), "\n")

# Slim down meta.data: keep only the columns required downstream
keep_cols <- c("personid", "age", "gender", "batch",
               "orig.ident", "sample_names", "exp_names",
               "nCount_RNA", "nFeature_RNA", "percent.mt",
               "Cell_Type_L1", "Sub_cell_type")
md <- obj@meta.data[, keep_cols]
md$age <- as.numeric(md$age)
obj@meta.data <- md

# Drop the scale.data layer (intermediate product for clustering; not needed by downstream pseudobulk/co-expression analysis)
obj[["RNA"]]$scale.data <- NULL

cat("\n=== meta.data columns after slimming ===\n")
print(colnames(obj@meta.data))

cat("\n=== Layers kept ===\n")
print(Layers(obj[["RNA"]]))

out_dir <- file.path(PROJECT_ROOT, "data/raw/pbmc_67donor")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

saveRDS(obj, file.path(out_dir, "pbmc_annotated_rawcounts.rds"))
write.csv(obj@meta.data, file.path(out_dir, "pbmc_metadata.csv"), row.names = TRUE)

cat("\nSaved to:", out_dir, "\n")
cat("Final cell count:", ncol(obj), " gene count:", nrow(obj), "\n")
