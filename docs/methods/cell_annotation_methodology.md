# PBMC Cell Annotation Methodology (for Expert Review)

Version: 2026-08-20
Purpose: a complete methodological description of cell annotation (stages 0-7) in this project, for experts to review whether the workflow is rigorous and the conclusions reliable.
Companion documents: plan.log (stage-by-stage execution plan and status), change.log (operation-by-operation record), reference_Gong2025_ImmuneHealthAtlas.md (methodological reference).

---

## 1. Background and Data

- Dataset: 630,979 PBMC single cells from 77 individuals in 21 processing batches (batch), with an age range covering the population needed for aging research
- Starting point: `20250106harmony_decompressed.rds`, with QC filtering + doublet removal + multi-sample merge + normalization + PCA + Harmony (default theta) done; not yet clustered/annotated
- Goal: annotate the 630,000 cells hierarchically into major classes (Cell_Type_L1) + fine subtypes (Sub_cell_type), for later age-related ncRNA/cell composition analyses
- Trigger: responding to reviewer comments such as "Harmony over-correction" and "whether the young-group-only clusters are technical artifacts or real biology", so this plan specifically emphasizes in its design that **every step must be supported by independent evidence, avoiding circular reasoning**

---

## 2. Overall Workflow (7 Stages)

| Stage | Content | Status |
|---|---|---|
| 0 | Starting data confirmation | Ready |
| 1 | Harmony theta gradient test (0-5), batch mixing entropy (iLISI) | Done: entropy values for theta 0-5 are nearly tied; the batch effect itself is weak |
| 1.5 | Originally planned to compute cLISI formally; later decided to use theta=0 directly | Closed (see Section 3 for rationale) |
| 2 | Global coarse clustering (18 clusters, resolution=0.05) | Done (reuses the stage 1.5 dry-run clustering, same parameters) |
| 3 | Coarse annotation (Cell_Type_L1, 8 major classes) | Done |
| 4 | Split into subsets by major class | Done |
| 5 | Fine clustering within each major class | Done (four major classes: T/Monocyte/NK/B) |
| 6 | Fine annotation (CellTypist L2 majority vote + marker validation) | In progress; a methodological flaw was found and corrected (see Section 5) |
| 7 | Merge back into the master table + reassign | In progress |

---

## 3. Key Decision 1: Choice of Harmony theta (theta=0, no formal cLISI)

**Approach**: on the raw PCA of the starting data, run Harmony with theta=0,1,2,3,4,5, and compare the neighbor batch-mixing entropy of cells (simplified iLISI) at each theta.

**Result**: entropy values for theta=0 to 5 are nearly tied (about 2.22-2.27, natural log), almost identical to the uncorrected raw PCA (2.2229).

**Check for metric failure/saturation**: the theoretical entropy upper bound was computed from the actual size distribution of the 21 batches (largest 156,281 cells, smallest 5,789 cells) (about 2.56 under perfect mixing); the observed values (2.22-2.27) leave about 13% of room below the upper bound, and this gap does not change with correction strength between theta=0 and 5 -- if the metric were saturated, the gap should shrink as theta increases; if the data itself has a weak batch effect, the gap should stay unchanged. The latter was observed.

**Final decision**: use theta=0 directly, without the originally planned formal cLISI (preservation of cell-type structure) computation, for these reasons:
1. theta itself is not a check explicitly requested by reviewers
2. The iLISI evidence already supports "the batch effect itself is weak"
3. The later independent CellTypist cross-validation shows good clustering quality at theta=0 (see Section 4), indirectly supporting that there is no over-correction/structure destruction problem

**Limitations (for experts to assess whether supplementation is needed)**: this theoretical entropy upper bound is an estimate calculated by hand from part of the batch data, not a strict complete calculation; a UMAP colored by batch for intuitive display has also not been added. If reviewers press further on the strength of the Harmony correction, it is recommended to add these two items.

---

## 4. Key Decision 2: Annotation Tool -- CellTypist as Primary, SingleR as Secondary

**Background**: the project originally planned to use SingleR+celldex as the main annotation tool. During the literature survey, this project found that Gong et al. 2025 (Nature, PBMC + age immune study, highly relevant in methodology) publicly released their trained CellTypist models (three levels AIFI_L1/L2/L3, trained on a larger-scale PBMC reference atlas).

**Compatibility validation** (rerun/celltypist_test/): the model was applied directly to this project's data (630,000 cells), and a confusion matrix was made against the original marker+SingleR calls:
- Five major classes B cell/Monocyte/Platelet/RBC/pDC: 79%-99% agreement, with no systematic platform difference in gene panel/sequencing depth
- This shows the model can be transferred directly to this project's data without retraining

**Final division of tools**:
- **CellTypist (per-cell prediction)**: the main decision tool; the label of each cluster is set by majority vote
- **SingleR (cluster-mode)**: auxiliary cross-validation, used only when the CellTypist majority share is insufficient or the result is doubtful
- **Marker gene expression (sorted by pct.1)**: third-party arbitration evidence

**L2 vs L3 granularity choice**: CellTypist has three levels of labels, L1 (9 classes)/L2 (29 classes)/L3 (71 classes). After discussion with the user against the reviewer comment ("whether the young-group-only clusters are technical artifacts"), it was decided that:
- **The final published/database annotation uniformly uses L2 (29 classes)**, because the L3 granularity is finer than that of the fine clusters themselves, which creates the artifact of a structurally low majority share; and L3 labels such as ISG+/IL1B+ reflect cell activation/exposure states rather than stable identities, so they are statistically less solid than L2 for comparisons between age groups
- **L3 is retained as a diagnostic tool**, used specifically where additional evidence is needed (e.g. judging whether a cluster is specifically Progenitor or Basophil/Mast; if a young-only cluster shows ISG+ features at L3, this can serve as key evidence for distinguishing "real immune activation state vs technical artifact")

---

## 5. Key Methodological Lessons (Two, Both Triggered by User Challenges, Recorded Proactively for Review)

### Lesson 1: Systematic bias in the default ordering of FindAllMarkers

When using FindAllMarkers for fine annotation, top markers were taken by descending avg_log2FC by default, which at one point led to the wrong conclusion that "48% of T cells / 22.5% of Monocytes are technical noise dominated by pseudogenes". Investigation showed that the global baseline expression of pseudogenes/novel ENSG genes is near 0, so even weak expression within a cluster is amplified by the log2FC ratio, masking the truly highly expressed marker genes. **Correction**: switch to sorting/filtering by marker detection fraction (pct.1), without relying on avg_log2FC alone. This wrong conclusion has been explicitly retracted in change.log.

### Lesson 2: When CellTypist majority voting judged cross-lineage contamination, the biological overlap of NK/cytotoxic T/NKT was not excluded (this time, 2026-08-20)

**Problem**: when judging "which fine clusters are cross-lineage contamination and need reassign", the initial rule was "the lineage of the cluster's CellTypist L2 majority label != the major-class bucket the cluster is in"; if more than 50% matched, it was judged contamination and the whole cluster was reassigned. This rule has two loopholes:

1. **Risk of circular reasoning**: the coarse annotation stage and the fine annotation stage use the same CellTypist model, only at different resolutions. Agreement between the two results only shows that "the model is consistent with itself" and cannot independently prove that "these cells really are of a certain type" -- if the model has a systematic bias for this project's sample types, the two passes will show the same directional bias, appearing to corroborate each other while actually double-counting the same error.

2. **The marker overlap of NK/cytotoxic T/NKT cells was not excluded**: the classic NK markers (GNLY/NKG7/GZMB/KLRD1) overlap heavily with highly cytotoxic CD8 T cells, gdT cells, and NKT cells. CellTypist easily misclassifies cytotoxic T cells as NK. The majority-vote rule also did not treat "close to a 55%/45% split" and "clearly skewed 90%/10%" equally, masking the different biological meanings behind them (the former is more likely a mixed/intermediate-state population, and only the latter is a true misclassification).

**Validation method**: for the 9 clusters judged to be contamination, directly check the joint expression fractions (pct.exp) of the gold-standard T cell identity markers (CD3D/CD3E/CD3G/TRBC1/TRBC2, not expressed by NK cells) and NK/cytotoxic markers (NCAM1/KLRD1/NKG7/GNLY/GZMB), and also report the full distribution of CellTypist L2 labels (not compressed into a binary threshold).

**Validation results**:
| Cluster | CD3D/E/G expression fraction | TRBC1/2 | NK/cytotoxic markers | Conclusion |
|---|---|---|---|---|
| T-bucket cluster 1 (60,848 cells) | Moderate (27%-54%) | TRBC1 reaches 26.2% | Very high (NKG7 92.5%,GNLY 83%,GZMB 60%) | **Real mixed/intermediate state; reassign revoked** |
| T-bucket clusters 8/11/12 (14,786 cells in total) | 0% | 0% | 0% | Clean monocyte contamination; reassign stands |
| T-bucket cluster 10 (7,279 cells) | ~0% | 0% | ~0% | Essentially clean; reassign stands |
| NK-bucket clusters 0/3/5 (36,453 cells in total) | High (73%-92%) | Low (<2%) | Low-moderate | Markers independently confirm T cells; reassign stands |
| NK-bucket cluster 6 (1,867 cells) | Very high (96-98%) | 4-8% | Moderately high | **Also a mixed signal; reassign revoked** |

**Final handling**: revoke the whole-cluster reassign of T-bucket cluster 1 (60,848 cells) and NK-bucket cluster 6 (1,867 cells), keeping them in their original major-class buckets, with Sub_cell_type labeled "Ambiguous_NKT_pending_subcluster", to be sub-clustered at higher resolution with marker-based subdivision later (to distinguish three possibilities: true NK, cytotoxic CD8 T/gdT, and true NKT), without forcing a binary choice. The reassign of the other 7 clusters is supported by independent marker validation (not circular reasoning) and is retained and executed.

---

## 6. Current Final State (Cell_Type_L1, 8 Major Classes, v2, Including Pending Cells)

| Major class | Cell count (v2) | Of which "pending NKT" cell count |
|---|---|---|
| T cell | 373,788 | 60,848 (T-bucket cluster 1, pending sub-clustering) |
| Monocyte | 168,992 | 0 |
| NK cell | 36,836 | 1,867 (NK-bucket cluster 6, pending sub-clustering) |
| B cell | 44,499 | 0 |
| pDC | 2,804 | 0 |
| Platelet | 1,988 | 0 |
| Progenitor cell | 1,173 | 0 |
| RBC/Erythroid | 899 | 0 |

The total is 630,979, consistent with the starting cell count. Pending cells are temporarily kept in their original major-class buckets, with Sub_cell_type labeled "Ambiguous_NKT_pending_subcluster"; they are not counted in the formal fine annotation and await separate handling later.

Output file: `rerun/08_reassembly/results/final_annotated_obj.rds`

---

## 7. Questions for Expert Confirmation/Attention

1. **Final handling of T-bucket cluster 1 (60,848 cells) and NK-bucket cluster 6 (1,867 cells)**: should they be kept as a separate "NKT/cytotoxic T" category, or is finer sub-clustering needed to split them? Is there a more authoritative recommended marker combination for identifying NKT cells?
2. **Whether the basis for choosing Harmony theta=0** (Section 3) is rigorous enough, or whether it is recommended to add the complete theoretical entropy upper bound calculation + a UMAP colored by batch?
3. **Applicability boundary of the CellTypist model**: the model was trained on the Allen Institute's AIFI healthy-population atlas; whether this project's samples have a systematic deviation caused by age/disease state needs to be judged by experts using domain knowledge
4. **Whether L2 is appropriate as the final publication granularity**, or whether some points that reviewers care about (such as young-only clusters) require L3 or even finer custom marker validation

---

## 8. References

Gong Q, Sharma M, Kuan EL, Glass MC, Chander A, Singh M, et al. Longitudinal Multi-omic Immune Profiling Reveals Age-Related Immune Cell Dynamics in Healthy Adults. Nature. 2025. doi:10.1038/s41586-025-09686-5
