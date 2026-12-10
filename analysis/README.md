# Analysis pipeline

All scripts read the data root from the `AGENCRNA_ROOT` environment variable. Inputs and outputs live under `$AGENCRNA_ROOT`, using the same layout as the original workspace (for example `rerun/09_aging_ncRNA/results/`).

The starting object is `20250106harmony_decompressed.rds`: QC filtering, DoubletFinder doublet removal, merging, NormalizeData/ScaleData/PCA and RunHarmony are done; clustering is not.

## pipeline/: main pipeline

| Stage | Folder | Content |
|---|---|---|
| 1 | `01_harmony_theta_grid` | test a grid of Harmony theta values on a fixed PCA and pick theta by batch mixing |
| 2 | `02_clisi_theta_selection` | formal cLISI evaluation of theta; scripts 01–17 are a full trial run on the chosen theta (coarse clustering, SingleR, lineage split, fine clustering, technical-cluster checks) |
| 3 | `03_coarse_clustering` | cluster-level majority vote of per-cell CellTypist L1 predictions |
| 4 | `04_coarse_annotation` | final coarse annotation |
| 5 | `05_lineage_subsetting` | split the object by lineage |
| 6 | `06_fine_clustering` | fine clustering within each lineage |
| 7 | `07_fine_annotation` | CellTypist L3 vote; checks of NKT, cDC, TEMRA and other ambiguous clusters; AddModuleScore validation |
| 8 | `08_reassembly` | reassignment, removal of technical clusters and doublets, final annotation and three-level confidence table |
| 9 | `09_aging_ncrna` | see below |

### Main steps in 09_aging_ncrna

| Scripts | Content |
|---|---|
| 01–07 | donor coverage, cohort overview, checks of raw counts and batch fields |
| 08 | pseudobulk aggregation by cell subtype × donor |
| 09 | TMM normalization + edgeR QL model: expression ~ Age + Sex (age as a continuous variable) |
| 10–14 | batch–age confounding diagnostics; option A (dream mixed model) vs option B (batch subsets) |
| 15–23 | pathway-level agreement, sex negative control, batch fixed-effect model, immunosenescence positive control, summary tables |
| 24 | camera GSEA (Hallmark) |
| 25–26 | gene biotype annotation; FDR recomputed within the ncRNA subset |
| 27–29 | mRNA co-expression partners of candidate ncRNAs, GO/KEGG enrichment |
| 30–34 | residual PCA, permutation calibration, global confounding check, correlation histograms, age-trend plots |
| 31a | export of the final candidate ncRNA list and partner genes |
| 35–36 | enrichment of FDR < 0.05 candidates; ncRNA biotype column |

`check_*.R` are one-off field checks.

## Other folders

- `celltypist/`: export counts from R (01), predict with CellTypist L1/L2/L3 models (02), analyze L2/L3 results (03). Used by stages 3 and 7.
- `correlation_validation/`: robustness checks of lncRNA–mRNA correlations: collinearity diagnostics, clean residuals, cis positive control, SVA, pathway-level correlation, cross-cell-type replication, abundance confounding and baseline prediction experiments (01–17 in order).
- `diagnostics/`: diagnostics for reviewer comment 5 (a cluster unique to the young group); see the README in that folder.
- `legacy/`: early scripts, renamed to English and grouped by purpose (see `MIGRATION.md` in the repository root). Some files mix shell commands and notes into the code and cannot be run directly; they are kept for reference only.
