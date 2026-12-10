# AGEncRNA Revised Diagnostic Report -- Analysis Related to Reviewer Comment 5
(for external expert review, 2026-08-10)

## 1. Background

**Manuscript**: AGEncRNA: a database of age-associated non-coding RNAs (journal DATABASE, manuscript number DATABASE-2025-0142); comments from one reviewer were received on 2026-07-03, recommending acceptance after major revision.

**Reviewer comment that triggered this diagnosis (comment 5, original text)**:

> In Figure 4b, the cell type compositions vary substantially across the Ageing groups, it's unclear whether this is caused by over-correction from Harmony or incorrect cell type annotation, more evidence are needed to validate the cell type annotation accuracy as well as low-quality cells are correctly removed during data quality control. For example, the young group has unique clusters, and it's unclear whether these represent genuine biological populations or residual low-quality cells that should have been filtered.

Related comment 2: the existing cell annotation has only 6 major classes, which is too coarse and may confound age-related expression differences with changes in subpopulation proportions.

**Purpose of this diagnosis**: before deciding whether the entire QC/Harmony/clustering pipeline needs to be rerun, first run quantitative diagnostics on the existing intermediate result (the Harmony-integrated object before clustering) to determine whether the "young-group-only clusters" in Fig4b are: (a) real biology, (b) Harmony over-correction/under-correction, (c) batch-age confounding, or (d) low-quality cells not filtered out by QC. These cases require entirely different revision plans.

## 2. Data and Methods

**Starting data**: `20250106harmony.rds` (after QC filtering + DoubletFinder doublet removal + merge + NormalizeData/ScaleData/PCA + `RunHarmony(group.by.vars="batch")` (default theta), before clustering).

- 630,979 cells from 121 samples, merged from 19 different external public GEO/SRA studies (the datasets span multiple research groups and upload times)
- Confirmed that the object retains both the `pca` (before Harmony correction) and `harmony` (after correction) reductions, meaning that later theta gradient tests do not need to go back to the earlier QC/DoubletFinder steps

**Clustering reproduction**: reproduce the clustering once exactly with the parameters used in the paper, as the diagnostic baseline:
```
FindNeighbors(reduction = "harmony", dims = 1:10, k.param = 50)
FindClusters(resolution = 1)
RunUMAP(reduction = "harmony", dims = 1:10)
```
This yields 42 clusters; the cluster ID range is consistent with the annotation table used in the published version.

**Criteria for flagging candidate suspicious clusters**: for each cluster, compute the age distribution (mean/median/standard deviation), number of contributing samples, number of contributing batches, and the fraction of cells from a single sample. Any cluster meeting "age standard deviation < 5" or "single-sample fraction > 50%" is flagged as a candidate suspicious cluster. 9 of the 42 clusters were flagged.

## 3. Results Overview

| Cluster | Cells | Samples | Batches | Mean age | Age SD | Dominant sample fraction |
|---|---|---|---|---|---|---|
| 23 | 6,676 | 12 | 3 | 6.22 | 6.61 | ~97% (single sample) |
| 40 | 646 | 9 | 2 | 6.89 | 8.02 | — |
| 15 | 16,595 | 5 | 2 | 11.0 | **0.21** | mainly 2 samples |
| 35 | 2,291 | 15 | 7 | 11.8 | 6.02 | — |
| 21 | 8,511 | 42 | 13 | 16.8 | 20.9 | — |
| **39** | 929 | 3 | **1** | **50** | **0** | 100% (same 3 samples) |
| **31** | 3,120 | 3 | **1** | **50** | **0** | 100% (same 3 samples) |
| **22** | 7,388 | 3 | **1** | **50** | **0** | 100% (same 3 samples) |
| 41 | 211 | 30 | 12 | 59.9 | 15.2 | — |

QC metric comparison (median):

| Group | n | nCount_RNA | nFeature_RNA | percent.mt |
|---|---|---|---|---|
| 15 | 16,595 | 2,611 | 949 | 4.34% |
| 21 | 8,511 | 3,817 | 1,632 | 6.55% |
| **22** | 7,388 | 815 | 275 | **0%** |
| 23 | 6,676 | 706 | 474 | 0.147% |
| **31** | 3,120 | 1,076 | 361 | **0%** |
| 35 | 2,291 | 3,975 | 1,592 | 4.23% |
| **39** | 929 | 725 | 266 | **0%** |
| 40 | 646 | 838 | 558 | 0.165% |
| 41 | 211 | 7,709 | 232 | 0.248% |
| **All other cells** | 584,612 | 2,058 | 970 | **6.02%** |

## 4. Interpretation by Type

### 4.1 Type A -- Clusters 22/31/39: dominated by a single study, with a clear technical anomaly

The cells of all three clusters come **100%** from the same 3 SRA samples of the same batch (batch 109): `SRR21728214`, `SRR21728292`, `SRR21728294`. Verification shows these 3 samples come from a PBMC scRNA-seq study of ME/CFS (chronic fatigue syndrome) patients (30 patients + 28 controls, two time points before and after exercise, 10x Genomics platform, **confirmed to be standard scRNA-seq, not single-nucleus sequencing**).

Anomalies:
1. **Age metadata are all exactly 50** -- 3 different people (3 different SRR/personid) have exactly the same age, which most likely is not the real age but a placeholder used when the specific age could not be obtained at the time; the authors need to check the original records.
2. **percent.mt is exactly 0** -- the fraction of mitochondrial gene expression in thousands of cells is exactly 0 (the control group is 6.02%), which is extremely unlikely biologically at this scale and strongly suggests a technical/annotation-level problem rather than real biological difference.
3. **Highly overlapping marker genes**: the strongest marker genes of the three originally unrelated clusters are almost the same batch of high-numbered Ensembl IDs (the `ENSG00000293xxx` range, mostly recently added predicted genes without official gene symbols); they are expressed in 95-100% of cells in these clusters and almost not expressed (~1-5%) in the other cells.

**Hypothesis excluded**: loss of mitochondrial reads due to single-nucleus sequencing (snRNA-seq) -- the SRA original records confirm that the study is standard whole-cell scRNA-seq, so this is excluded.

**Verified (decisive evidence, added 2026-08-11)**: the raw data of `SRR21728214` was downloaded directly from NCBI SRA (the full .sra file was fetched with prefetch, then the first 3 million reads were extracted with fastq-dump), and the cDNA reads (R2, 55bp) were aligned to the human mitochondrial reference genome chrM with minimap2. Result: **153,861 / 3,000,000 reads (5.13%) aligned successfully to chrM**, within the normal range for PBMC scRNA-seq (typically 2%-15%).

This directly proves that **the mitochondrial signal is present normally in the raw sequencing data, and percent.mt=0 is not an inherent feature of the raw data of these 3 samples**. The authors report that these samples were reprocessed uniformly from the raw FASTQ with the same GTF, so the problem lies in the team's own processing pipeline -- whether CellRanger used a different reference/configuration for these 3 samples, or something went wrong when later code merged these samples, has not yet been determined; the authors need to trace back the actual operation records of processing these 3 samples at the time (run logs, reference version, processing time, etc.).

Combining three lines of evidence -- (1) percent.mt=0 although the raw data confirm a mitochondrial signal, (2) age metadata all =50, suspected placeholder, (3) marker genes highly overlapping with a batch of high-numbered Ensembl novel genes -- it can be confirmed that these 3 samples of batch 109 differ systematically in processing pipeline from the other 118 samples, and this difference is not limited to mitochondrial genes and very likely affects the overall gene quantification accuracy of these cells.

### 4.2 Type B -- Cluster 15: highly concentrated age, but normal QC

16,595 cells, mainly from 2 samples `SRR24714866`/`SRR24714871` (batch 42, age=11), plus a few from same-batch samples `SRR24714867`/`SRR24714870` and a different-batch sample `SRR30150126` (batch 78, age=8).

- QC metrics (nCount 2,611 / nFeature 949 / percent.mt 4.34%) are similar to or even better than the overall means (2,058 / 970 / 6.02%), **not supporting the "low-quality cells" hypothesis**
- On the UMAP it is a visually isolated small island; when colored continuously by age it is almost entirely in "young" colors, closely matching the "young-group-only cluster" phenomenon described by the reviewer
- Marker genes are mainly ribosomal protein pseudogenes (RPL41P2.1, RPS2P46, RPS15P4, EEF1A1P5, RPL41P1, RPS2, RPL22), mixed with a few coding genes (EEF1G, JUND, RGCC)
- Nature not yet determined: it could be a real age-related biological signal, or "batch-age confounding" (samples of this age range are themselves concentrated in very few studies), or related to how the source dataset was processed

### 4.3 Type C -- Cluster 23: suspected low-quality cells

97% of the cells come from a single sample `SRR23696975` (batch 36, age=5).

- QC metrics are clearly lower than overall: nCount 706 vs 2,058, nFeature 474 vs 970 (about 1/3 of the mean)
- Marker genes are mixed with multiple lncRNAs/antisense RNAs/novel transcripts, consistent with low-complexity/low-quality cells
- Compared with cluster 15, this fits better with the reviewer's hypothesis of "residual low-quality cells not filtered out"

## 4.5 Sample-Level Audit of the Whole Dataset (added 2026-08-11, major finding)

No longer relying on indirect inference from clustering results, the percent.mt/nCount_RNA/nFeature_RNA distributions were tabulated directly, one by one, for each of the 109 samples (sample_names). Result: **28 samples (about 1/4) have abnormally low percent.mt**, in two patterns:

**Pattern A -- exactly 0 (25 samples, most severe)**: all 3 samples of batch 109 + 22 samples of batch 110 (27 samples in that batch, the vast majority abnormal). In these samples, **percent.mt of every cell is exactly 0** (median, mean, max all 0), suggesting that the expression matrices of these samples most likely contain no gene rows starting with "MT-" at all, rather than "low expression".

**Pattern B -- low but non-zero (3 samples, milder)**: 1 sample of batch 36 (0.15%), 2 samples of batch 105 (around 0.38%; the other 8 samples of the same batch gradually recover to 0.5%-1% with increasing age, a continuous gradual change rather than an abrupt drop to zero, so the nature may differ from Pattern A).

**Key localization evidence**: in batch 110 the same individual (personid `110_260`) corresponds to samples with two different SRR numbers: `SRR23698258` (percent.mt=0, abnormal) vs `SRR23698260` (percent.mt=3.69%, normal). The same person cannot biologically have mitochondrial content dropping to zero, which indicates that the anomaly is **precisely localized to the processing of specific SRR run files**, unrelated to the batch as a whole or to the individual (excluding the hypothesis that "the whole batch 110 used a wrong reference genome"). From this it is inferred that these 28 samples (or some of them) were most likely processed separately with a different CellRanger command/reference/time point from the other samples.

## 4.6 Direct Verification at the Matrix Level (added 2026-08-11, decisive evidence)

No longer relying on the `percent.mt` meta.data column (which may have a computation timeliness issue), directly check the rownames and raw counts of the merged expression matrix:

- All 37 standard mitochondrial genes (13 protein-coding genes MT-ND1/CO1/ATP6, etc. + 24 tRNA/rRNA genes) **are present normally in the matrix, with correct standard naming**; no duplicate/shadow rows in Ensembl ID form were found -- excluding the two hypotheses of "missing gene rows" and "inconsistent gene naming causing pattern matching to fail".
- Directly verifying the raw counts matrix (rather than cached meta.data values):

| Sample | n_cells | Total UMI (all genes) | Total UMI of 37 MT genes | Cells with MT counts |
|---|---|---|---|---|
| SRR21728214 (abnormal) | 3,741 | 3,105,306 | 0 | 0 |
| SRR21728292 (abnormal) | 3,891 | 4,033,689 | 0 | 0 |
| SRR21728294 (abnormal) | 3,832 | 3,670,355 | 0 | 0 |
| SRR23698258 (abnormal, 109_260) | 98 | 56,816 | 0 | 0 |
| SRR23698260 (normal, same person 109_260) | 6,334 | 15,370,337 | 601,417 | 6,318 |

Total UMI across all genes is of a normal order of magnitude (millions), while the total UMI of the 37 MT genes is exactly 0 across thousands of cells -- statistically impossible to be a coincidence.

**Conclusion**: combined with the raw FASTQ alignment results in Section 4.4 (about 5% of reads align to chrM, showing the sequencing data themselves are normal), it can now be confirmed that the reference annotation used by these anomalous samples at the CellRanger quantification stage itself has a problem (reads from the mitochondrial chromosome were not correctly counted into gene-level UMI counts), and not a problem of matrix merging, gene name matching, or the raw sequencing data. Since the `--transcriptome` parameter path is the same across all samples (see the command example below), it is inferred that the reference files under that path may have been modified/rebuilt during the project period, and the anomalous samples correspond to the version before the modification.

**CellRanger command example provided by the user** (reflecting the actual processing workflow):
```
nohup cellranger count --id=SRR30150126 \
    --transcriptome=/root/database2/PBMCdatabase2/newref/GRCh38_p14 \
    --fastqs=/root/database2/PBMCdatabase2/78new/ \
    --sample=SRR30150126 --create-bam=true \
    --localcores=12 --localmem=100 > cellranger_count.log 2>&1 &
```
All samples use the same self-built reference path `/root/database2/PBMCdatabase2/newref/GRCh38_p14` (not the official 10x default reference), and parameters such as `--chemistry`/`--r1-length` are adjusted manually for different samples; the processing was a manual sample-by-sample operation, not a fully automatic uniform batch process.

## 5. Summary of Excluded/To-Be-Confirmed Hypotheses

| Hypothesis | Status |
|---|---|
| snRNA-seq vs scRNA-seq difference causing percent.mt=0 in clusters 22/31/39 | Excluded (SRA records confirm standard scRNA-seq) |
| percent.mt=0 reflects an actual lack of mitochondrial signal in the raw sequencing data (real biology/library preparation characteristic) | **Excluded** (raw FASTQ alignment to chrM gives a 5.13% alignment rate, within the normal range) |
| The processing pipeline of clusters 22/31/39 differs systematically from the other samples | **Confirmed** (the raw data have a mitochondrial signal but the final matrix does not, which can only be a processing pipeline problem) |
| Missing gene rows or inconsistent naming (Ensembl ID vs symbol) causing percent.mt calculation to fail | **Excluded** (all 37 MT gene rows are present in the matrix with correct symbols) |
| The reference annotation used at the CellRanger quantification stage for these samples itself has a problem (mitochondrial genes not correctly counted) | **Currently the leading hypothesis, supported by direct matrix evidence**; whether the reference files were rebuilt/replaced, and which version, is pending the user's check of file modification records of the server-side `newref/GRCh38_p14` directory and confirmation from the corresponding CellRanger run logs |
| Cluster 15 is low-quality cells | Not supported (QC metrics normal) |
| Cluster 23 is low-quality cells | Supported (QC metrics clearly low) |

## 6. Checks Not Yet Completed

1. **Systematic screening of the whole dataset**: the localization of batch 109 so far was found through the indirect screening criterion of "age standard deviation <5 or single-sample fraction >50%" (because it formed independent clusters). If other batches also have similar processing pipeline differences but their cells did not form separate clusters (mixed with other cells by Harmony), the current method would miss them. It is recommended to check the percent.mt distribution of all 121 samples one by one, and whether similar "high-specificity novel gene marker" signals exist in some batches, rather than relying only on inference from clustering results.
2. **Trace back the processing records of batch 109**: confirm which CellRanger reference version/command/processing time these 3 samples (`SRR21728214`/`SRR21728292`/`SRR21728294`) used, compare with the processing records of the other 118 samples, and find which step caused the loss of mitochondrial gene counts.
3. **Theta gradient test (stage 03, not yet started)**: on the basis of the retained `pca` reduction, recompute the integration results with different Harmony theta values, and observe whether isolated clusters such as cluster 15 disappear/merge as theta changes, as robustness evidence for "over-correction/under-correction".
4. **Resolution gradient test**: test whether these candidate clusters are over-segmentation artifacts caused by too high a resolution.
5. **Trace the age=50 placeholder of clusters 22/31/39 to its source**, confirming whether it is a default value caused by missing metadata.

## 7. Questions for Expert Review

1. The 3 samples corresponding to clusters 22/31/39 have been confirmed to have a processing pipeline anomaly (raw data have a mitochondrial signal, the final matrix does not). Before it is determined which step went wrong and whether it can be fixed in a targeted way, should we (a) first systematically screen all 121 samples for the same problem, (b) work out exactly which step went wrong for batch 109 and fix it if possible, or (c) directly exclude these 3 samples (55 people→52 people)?
2. Is cluster 15 (highly concentrated age but entirely normal QC) better interpreted as a real biological signal or batch-age confounding? Is there a further, more convincing testing method?
3. Is the existing QC evidence for cluster 23 sufficient to support the conclusion of "low-quality cells not filtered out"? Are additional metrics such as doublet score needed before writing it into the reply letter?
4. Overall, are these findings sufficient to respond specifically to reviewer comment 5, or does the entire pipeline of unified QC thresholds, Harmony theta, and clustering resolution need to be reprocessed more systematically?

## Appendix: Technical Execution Details (for Reproduction Reference)

- Analysis environment: local conda environment `agencrna_diag`, R 4.4, Seurat 5.3.0, harmony 2.0.5
- Source data: `20250106harmony.rds` (the original file is double-gzip-compressed, decompressed into a plain .rds file for analysis), 630,979 cells, 121 samples, merged from 19 external GEO/SRA studies
- All diagnostic scripts, logs, and intermediate results are saved under the project directory `test/` (`01_reproduce_original_clustering/`, `02_diagnose_young_cluster/`); the complete operation record is in `change.log` in the root directory
