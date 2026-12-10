# Diagnostics Working Directory Notes

Diagnostic analysis for reviewer comment 5 (Fig4b cell composition changes sharply with age; suspected Harmony over-correction or unclean QC, with young-group-only clusters).

For the background discussion, see the conversation record with Claude (not archived here; only conclusions and actions are recorded).

## Starting Data
`<AGENCRNA_ROOT>\20250106harmony.rds.gz`
(after QC filtering + DoubletFinder doublet removal + merge + NormalizeData/ScaleData/PCA + RunHarmony(group.by.vars="batch", default theta), before clustering)

## Diagnostic Order

### 01_reproduce_original_clustering
Reproduce the clustering once on this object, exactly with the parameters used in the paper:
`FindNeighbors(reduction="harmony", dims=1:10, k.param=50)` + `FindClusters(resolution=1)`
Purpose: obtain a clustering result that corresponds as closely as possible to the "young-only clusters" in Fig4b, as the baseline for later diagnostics.
Note: the final published object went through later manual removal of clusters and merging of cell types, so the cluster IDs/boundaries reproduced here will not fully match the published version.

### 02_diagnose_young_cluster
Run three diagnostics on the candidate "young-only clusters" obtained in 01:
1. Batch/study-source composition (whether concentrated in 1-2 study/exp_names, to judge whether it is a residual batch signal or "batch-age confounding")
2. Comparison of QC metric distributions (nFeature_RNA / nCount_RNA / percent.mt, compared with the remaining young cells)
3. Marker genes (FindMarkers), to judge whether the cluster is dominated by stress/mitochondrial/ribosomal genes (technical) or has clear biological meaning

### 03_theta_resolution_grid
On the same object (using the retained `pca` reduction, rerun RunHarmony with different theta values; and FindClusters with different resolutions),
test whether the cluster remains stable under parameter changes, as robustness support for the 02 diagnostic conclusion.

## Directory Structure
Under each stage folder:
- `scripts/`: R scripts
- `results/`: output tables, figures, intermediate rds
- `logs/`: run logs (stdout/stderr, run-time records)

## Environment
Conda environment name: see `00_env/`; creation and installation records will be written to `change.log` in the root directory.
