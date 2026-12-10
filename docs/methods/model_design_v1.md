# mRNA-lncRNA Relationship Prediction Model — Design Plan v1

Based on the validation results of the corre_test/ subproject (see change_test.log): population/pathway-level mRNA-lncRNA associations genuinely exist, and the ridge regression baseline (PCA dimensionality reduction + negative control comparison) has been validated as effective (median R² 0.22-0.25, significantly outperforming the random-gene negative control, robust to control of technical covariates). This plan designs an extensible formal model on that basis.

## 1. Prediction Objectives

- **Relationship discovery, not one-way prediction**: the goal is to learn a representation of the mutual relationship between mRNA↔lncRNA, supporting bidirectional prediction (mRNA→lncRNA, lncRNA→mRNA), rather than only one-way regression.
- **Separate models by cell type**: baseline expression differs greatly between cell types, and mixed training would introduce new heterogeneity confounding (echoing this project's investigation experience with pseudobulk/cell-type confounding). Cell type serves as a model selection/conditioning variable; training data are not pooled across types.
- **Scope of target genes**: the first stage focuses on the candidate set with validated signal (selected by best single-pair strength, **not n_pathways_robust** -- this metric has been shown to be structurally contaminated by n_units_tested; see change_test.log 2026-09-03), and coverage is expanded after validation passes.

## 2. Data Strategy: Pretraining + Fine-tuning

| Stage | Data | Role |
|---|---|---|
| Pretraining | Public scRNA-seq data (large-scale aggregation across studies and platforms) | Learn general gene expression/relationship representations |
| Fine-tuning | This project's validated PBMC cohort (16-58 donors/cell type) | Calibrate to the target task, evaluated with the established negative control + donor-level CV framework |

**Two hard constraints on pretraining data that must be checked in advance, otherwise problems will only be discovered at the data collection stage**:
1. **lncRNA annotation is not standard**: many public datasets (especially processed count matrices accompanying papers) were filtered to protein_coding genes only before publication, so the lncRNA signal is lost at the data source. Before bulk download, the reference genome/GTF version must be screened to confirm that the lncRNA biotype was retained; otherwise the number of effective samples in a "download everything" approach will shrink substantially.
2. **Usage license**: some datasets have restrictions on redistribution/derivative use; the license terms of each data source must be checked before bulk aggregation.

## 3. Modality Fusion: Sequence + Expression

The two modalities play different roles and cannot be concatenated on equal terms:

- **Expression** (donor/cell specific): responsible for capturing inter-individual differences, i.e. "why the same gene differs across people/cells" -- this is currently the only validated source of signal.
- **Sequence** (constant across samples): provides a static gene-level prior (this gene is inherently inclined toward high/low expression); its core value is supporting zero-shot prediction for new lncRNAs not seen in training, and it cannot explain inter-individual differences.
- **ATAC (optional)**: if data paired with RNA expression (same batch of donors/cells) can be obtained, it can supply the information "is this locus open in this individual right now" that the sequence modality cannot give. It must be strictly paired, otherwise it only introduces a new misaligned data source.

## 4. Model Architecture: Graph-Transformer Hybrid

| Component | Choice | Rationale |
|---|---|---|
| Representation learning in pretraining | Transformer/attention (e.g. Geneformer/scGPT-style rank-value encoding) | Can learn general representations on large-scale data, compensating for degrees of freedom unusable at small sample sizes |
| Relationship modeling in fine-tuning | Graph structure (nodes = mRNA+lncRNA genes, edges = validated relationship priors) | Uses validated biological structure (cis proximity, shared pathway membership, empirical associations replicated across cell types in this project) as an inductive bias, with sample efficiency far higher than letting the model learn the structure from 16-58 samples |
| Sequence information injection | As node features/embeddings | A static prior, consistent with the role defined in Section 3 |

**The current small-sample stage (fine-tuning/validation) still uses regularized linear methods such as ridge regression/PCA dimensionality reduction** -- this is the part validated as effective and will not be skipped just because a larger architecture has been designed; Transformer/graph models are the upgrade path once pretraining-scale data is in place, not something to run now on 16-58 samples.

## 5. Batch Effect Handling (Correction to the Original Proposal)

**Goal accepted**: cross-platform/cross-batch generalization is the right goal.

**Mechanism corrected**: not handling batch effects ≠ gaining cross-batch generalization; the two are not the same thing, and this project has its own direct counter-evidence:
- Early in this project it was diagnosed that the unhandled batch effect dominated PC1 (51.8% of variance), making real signal and noise completely indistinguishable (in single-gene analysis the real FDR<0.05 fraction=92%-100%, almost the same as the negative control); the signal could only be measured after removing batch. This is a batch effect **within a single cohort**; batch effects across studies and platforms are usually more severe than this (different labs/chemistry reagents/reference genomes). If pretraining does not handle them at all, the same "signal drowned out" problem will most likely recur, only at a larger scale and harder to diagnose.
- If models of the GET kind indeed do no explicit batch correction, the premise is most likely that the pretraining scale (usually hundreds of thousands to millions of samples) is large enough for the noise of any single batch to be diluted -- this premise does not hold at this project's existing resource scale, and the conclusion cannot be copied directly.

**Actual plan**: batch/data source is fed to the model explicitly as a **conditioning input** (e.g. a source embedding), letting the model learn to explicitly distinguish "source-specific technical signal" from "biological signal", rather than forcibly removing it at the preprocessing stage or letting the model absorb it implicitly. Cross-platform generalization should be verified directly at the evaluation stage -- test on held-out studies/platforms never seen in training, rather than arguing for generalization from the mere fact of "no batch correction".

## 6. Training and Evaluation Discipline (Non-Negotiable Items)

This project stepped into a real pitfall at the baseline stage (50 highly intercorrelated pathway features let even random genes reach R²=0.99 at small sample sizes); the following are mandatory requirements distilled from that lesson:

1. **Any prediction result must be accompanied by a random-gene negative control run through the same pipeline**; reporting R²/correlation coefficients alone is meaningless.
2. **Split cross-validation by donor/individual**, and splitting by cell is forbidden (pseudoreplication).
3. Target gene selection must not use count metrics such as `n_pathways_robust` that are not corrected for `n_units_tested`.
4. Every time model complexity goes up a level (more features, switching to non-linear methods, moving to Transformer/graph models), the real-target vs negative-control comparison must be rerun, not just once at the final acceptance.
5. Verify cross-platform generalization directly by performance on held-out studies/platforms, not by substituting "no batch correction" for proof.

## 7. Phased Roadmap

1. **Currently completed**: single-cohort baseline validation (ridge regression + PCA + negative control), showing that the signal exists and its magnitude is credible.
2. **Next step**: determine the target gene set (50→larger), and build a multi-task/shared-encoder version (still using regularized linear methods, architecturally reserving an interface for upgrading to graph/Transformer).
3. **Data expansion**: screen + aggregate external public scRNA-seq data (first check lncRNA annotation completeness), and design the source conditioning variable.
4. **Pretraining**: train the Graph-Transformer representation on the expanded data.
5. **Fine-tuning + cross-platform evaluation**: return to this cohort for fine-tuning, verify generalization with held-out platforms/studies, applying the evaluation discipline of Section 6 throughout.

## 8. Open Questions (to Be Decided Later)

- How many target genes to lock in the first stage and which cell types to cover
- The specific list of candidate external data sources for aggregation (each must be checked for lncRNA annotation + license)
- How to define graph edges: use only this project's validated cis/pathway relationships, or also incorporate priors from external databases (e.g. lncRNA target gene databases)
- Whether paired data sources for the ATAC modality are realistically available; if not, this modality is deferred
