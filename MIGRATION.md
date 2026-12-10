# Migration map

This repository was assembled from the original project workspace. The original workspace is unchanged; large data and results stay there and are referenced through the `AGENCRNA_ROOT` environment variable.

## Directory map

| Original path | New path | Action | Note |
|---|---|---|---|
| `rerun/01_theta_grid/scripts/` | `analysis/pipeline/01_harmony_theta_grid/` | copied | scripts only; results/ and logs/ not included |
| `rerun/02_clisi_theta_select/scripts/` | `analysis/pipeline/02_clisi_theta_selection/` | copied | scripts only; results/ and logs/ not included |
| `rerun/03_coarse_clustering/scripts/` | `analysis/pipeline/03_coarse_clustering/` | copied | scripts only; results/ and logs/ not included |
| `rerun/04_coarse_annotation/scripts/` | `analysis/pipeline/04_coarse_annotation/` | copied | scripts only; results/ and logs/ not included |
| `rerun/05_lineage_subsetting/scripts/` | `analysis/pipeline/05_lineage_subsetting/` | copied | scripts only; results/ and logs/ not included |
| `rerun/06_fine_clustering/scripts/` | `analysis/pipeline/06_fine_clustering/` | copied | scripts only; results/ and logs/ not included |
| `rerun/07_fine_annotation/scripts/` | `analysis/pipeline/07_fine_annotation/` | copied | scripts only; results/ and logs/ not included |
| `rerun/08_reassembly/scripts/` | `analysis/pipeline/08_reassembly/` | copied | scripts only; results/ and logs/ not included |
| `rerun/09_aging_ncRNA/scripts/` | `analysis/pipeline/09_aging_ncrna/` | copied | scripts only; results/ and logs/ not included |
| `rerun/celltypist_test/scripts/` | `analysis/celltypist/` | copied | CellTypist reference annotation |
| `corre_test/scripts/` | `analysis/correlation_validation/` | copied | lncRNA-mRNA correlation validation |
| `test/01_reproduce_original_clustering/scripts/` | `analysis/diagnostics/01_reproduce_original_clustering/` | copied | diagnostics for reviewer comments |
| `test/02_diagnose_young_cluster/scripts/` | `analysis/diagnostics/02_diagnose_young_cluster/` | copied | diagnostics for reviewer comments |
| `test/05_sample_level_qc_audit/scripts/` | `analysis/diagnostics/05_sample_level_qc_audit/` | copied | diagnostics for reviewer comments |
| `test/README.md` | `analysis/diagnostics/README.md` | copied |  |
| `Rscript/` | `analysis/legacy/` | copied + renamed | early scripts; renamed to English and grouped by purpose |
| `ncRNAdatabase/` | `website/` | copied | Django website; venv, staticfiles, .env, .idea, __pycache__ and the 354 MB expression matrix TSV removed |
| `scripts/release_sqlite/` | `release/sqlite/` | copied | build and verify the offline SQLite release; wheelhouse not included |
| `scripts/website/` | `release/data_package/` | copied | export and validate the website data package |
| `scripts/manuscript/` | `manuscript/` | copied | manuscript revision scripts; manuscript text and response letter not included |
| `local_env/*.py, *.md` | `tools/local_env/` | copied | local MySQL preview environment; .venv, R-library, runtime and reports not included |
| `deployment/linux-container/` | `deployment/linux_container/` | copied | deployment notes; `reference/` (contains login details) and the docx template not included; server addresses replaced with `<SERVER_IP>` |
| `test/00_env/environment.yml` | `configs/environment.yml` | copied | conda environment |
| `cell_annotation_methodology_for_expert_review.md` | `docs/methods/cell_annotation_methodology.md` | copied |  |
| `model_design_v1.md` | `docs/methods/model_design_v1.md` | copied |  |
| `test/DIAGNOSTIC_REPORT_for_expert_review.md` | `docs/methods/young_cluster_diagnostic_report.md` | copied |  |
| `move_to_docker.md` | — | not included | personal migration notes containing login details |
| `releases/README.md` | `docs/releases/README.md` | copied |  |
| `releases/agencrna-sqlite-v1.1.0/README.md` | `docs/releases/v1.1.0.md` | copied |  |

## Renamed scripts

Scripts whose step number was used twice received `a`/`b` suffixes:

| Original file | New file |
|---|---|
| `rerun/07_fine_annotation/scripts/14_small_lineage_cluster_sizes.R` | `analysis/pipeline/07_fine_annotation/14a_small_lineage_cluster_sizes.R` |
| `rerun/07_fine_annotation/scripts/14_small_lineage_summary.R` | `analysis/pipeline/07_fine_annotation/14b_small_lineage_summary.R` |
| `rerun/09_aging_ncRNA/scripts/31_final_candidate_export.R` | `analysis/pipeline/09_aging_ncrna/31a_final_candidate_export.R` |
| `rerun/09_aging_ncRNA/scripts/31_lncRNA_mRNA_correlation_percelltype.R` | `analysis/pipeline/09_aging_ncrna/31b_lncRNA_mRNA_correlation_percelltype.R` |
| `rerun/09_aging_ncRNA/scripts/32_add_age_trend.R` | `analysis/pipeline/09_aging_ncrna/32a_add_age_trend.R` |
| `rerun/09_aging_ncRNA/scripts/32_mRNA_mRNA_negative_control.R` | `analysis/pipeline/09_aging_ncrna/32b_mRNA_mRNA_negative_control.R` |
| `rerun/09_aging_ncRNA/scripts/33_fix_encoding_and_age_plots.R` | `analysis/pipeline/09_aging_ncrna/33a_fix_encoding_and_age_plots.R` |
| `rerun/09_aging_ncRNA/scripts/33_permutation_calibration_diagnostic.R` | `analysis/pipeline/09_aging_ncrna/33b_permutation_calibration_diagnostic.R` |
| `rerun/09_aging_ncRNA/scripts/34_correlation_histograms.R` | `analysis/pipeline/09_aging_ncrna/34a_correlation_histograms.R` |
| `rerun/09_aging_ncRNA/scripts/34_global_confound_pca_check.R` | `analysis/pipeline/09_aging_ncrna/34b_global_confound_pca_check.R` |

The 26 early scripts in `Rscript/` had Chinese file names. They were renamed to English and grouped by purpose under `analysis/legacy/`:

- `preprocessing_integration/`: `seurat_preprocessing.R`, `qc_filter_harmony_integration.R`, `integration_batches_1to4.R`, `integration_batches_4_5.R`, `integration_batch5_cca.R`, `integration_cca_rpca.R`, `integration_sctransform_trial.R`, `integration_scvi.py`, `split_object.R`, `log_transform_annotate_genes.R`
- `differential_expression/`: `de_findmarkers.R`, `de_enrichment_unclustered_old.R`, `de_across_age_groups.R`, `gene_age_association_test.R`, `enrichment_multi_method.R`, `analysis_misc.R`
- `coexpression_network/`: `coexpression_spearman.R`, `coexpression_network.R`, `gene_regulatory_network.R`, `select_ncrna_coexpressed_genes.R`, `compare_celltype_correlated_mrna.R`
- `export/`: `export_to_database.R`, `export_website_expression.R`, `export_background_genes.R`
- `plotting/`: `extract_fit_results_for_plots.R`, `plotting_publication.R`

## Path rewrites

Hard-coded absolute paths in the analysis scripts were replaced with `file.path(PROJECT_ROOT, ...)` (R) or `os.path.join(PROJECT_ROOT, ...)` (Python). In Python scripts under `release/`, `manuscript/` and `tools/local_env/`, `Path(__file__).resolve().parents[2]` now reads `AGENCRNA_ROOT`.

| File | Rewrites |
|---|---|
| `analysis/celltypist/01_export_for_celltypist.R` | 3 |
| `analysis/celltypist/02_run_celltypist.py` | 3 |
| `analysis/celltypist/03_analyze_L2_L3.py` | 1 |
| `analysis/correlation_validation/01_step0_collinearity_diagnostic.R` | 2 |
| `analysis/correlation_validation/02_verify_simple_batch_removal_no_age_protect.R` | 3 |
| `analysis/correlation_validation/03_build_clean_residuals_all_units.R` | 4 |
| `analysis/correlation_validation/04_single_mRNA_correlation.R` | 4 |
| `analysis/correlation_validation/05_sva_diagnostic.R` | 5 |
| `analysis/correlation_validation/06_cis_positive_control.R` | 5 |
| `analysis/correlation_validation/07_pathway_level_correlation.R` | 4 |
| `analysis/correlation_validation/08_aggregate_crosscell_replication.R` | 1 |
| `analysis/correlation_validation/09_broad_lncRNA_covariate_check.R` | 5 |
| `analysis/correlation_validation/10_translation_dependency_pathway_check.R` | 3 |
| `analysis/correlation_validation/11_translation_activity_celltype_check.R` | 6 |
| `analysis/correlation_validation/12_abundance_confound_check.R` | 5 |
| `analysis/correlation_validation/13_baseline_prediction_experiment.R` | 5 |
| `analysis/correlation_validation/14_baseline_sanity_negctrl.R` | 3 |
| `analysis/correlation_validation/15_baseline_prediction_fixed.R` | 4 |
| `analysis/correlation_validation/16_shared_structure_identity_check.R` | 5 |
| `analysis/correlation_validation/17_baseline_prediction_umi_controlled.R` | 5 |
| `analysis/diagnostics/01_reproduce_original_clustering/01_load_and_cluster.R` | 3 |
| `analysis/diagnostics/02_diagnose_young_cluster/02_diagnose_clusters.R` | 2 |
| `analysis/diagnostics/05_sample_level_qc_audit/05_sample_qc_audit.R` | 2 |
| `analysis/diagnostics/05_sample_level_qc_audit/06_check_mt_gene_identity.R` | 2 |
| `analysis/pipeline/01_harmony_theta_grid/01_theta_grid_test.R` | 2 |
| `analysis/pipeline/01_harmony_theta_grid/02_theta_grid_test_dims30.R` | 2 |
| `analysis/pipeline/02_clisi_theta_selection/01_baseline_coarse_clustering.R` | 3 |
| `analysis/pipeline/02_clisi_theta_selection/02_baseline_coarse_clustering_lowres.R` | 2 |
| `analysis/pipeline/02_clisi_theta_selection/03_coarse_marker_dotplot.R` | 2 |
| `analysis/pipeline/02_clisi_theta_selection/04_ambiguous_cluster_markers.R` | 2 |
| `analysis/pipeline/02_clisi_theta_selection/05_ambiguous_removal_estimate.R` | 2 |
| `analysis/pipeline/02_clisi_theta_selection/06_singler_coarse_annotation.R` | 2 |
| `analysis/pipeline/02_clisi_theta_selection/07_split_by_lineage.R` | 2 |
| `analysis/pipeline/02_clisi_theta_selection/08_fine_clustering_Tcell.R` | 2 |
| `analysis/pipeline/02_clisi_theta_selection/09_fine_clustering_generic.R` | 2 |
| `analysis/pipeline/02_clisi_theta_selection/10_fine_clustering_lowres_generic.R` | 2 |
| `analysis/pipeline/02_clisi_theta_selection/11_fine_annotation_generic.R` | 2 |
| `analysis/pipeline/02_clisi_theta_selection/12_verify_technical_clusters.R` | 1 |
| `analysis/pipeline/02_clisi_theta_selection/13_check_qc_of_tech_clusters.R` | 1 |
| `analysis/pipeline/02_clisi_theta_selection/14_expanded_marker_recheck.R` | 2 |
| `analysis/pipeline/02_clisi_theta_selection/15_cLISI_formal_compute.R` | 5 |
| `analysis/pipeline/02_clisi_theta_selection/16_batch_colored_umap.R` | 4 |
| `analysis/pipeline/02_clisi_theta_selection/17_replot_celltype_umap.R` | 2 |
| `analysis/pipeline/03_coarse_clustering/01_celltypist_cluster_majority_vote.R` | 4 |
| `analysis/pipeline/03_coarse_clustering/02_cluster16_L2L3_check.R` | 4 |
| `analysis/pipeline/04_coarse_annotation/01_finalize_coarse_annotation.R` | 3 |
| `analysis/pipeline/05_lineage_subsetting/01_split_by_lineage.R` | 2 |
| `analysis/pipeline/06_fine_clustering/01_fine_clustering_generic.R` | 2 |
| `analysis/pipeline/07_fine_annotation/01_celltypist_L3_majority_vote.R` | 6 |
| `analysis/pipeline/07_fine_annotation/02_finalize_L2_primary.R` | 2 |
| `analysis/pipeline/07_fine_annotation/03_verify_NKT_ambiguity.R` | 4 |
| `analysis/pipeline/07_fine_annotation/04_cDC_investigation.R` | 2 |
| `analysis/pipeline/07_fine_annotation/05_cDC_marker_verification.R` | 3 |
| `analysis/pipeline/07_fine_annotation/06_TEMRA_subcluster_verification.R` | 3 |
| `analysis/pipeline/07_fine_annotation/07_cDC_underestimate_check.R` | 3 |
| `analysis/pipeline/07_fine_annotation/08_cDC2_borderline_resolve.R` | 3 |
| `analysis/pipeline/07_fine_annotation/09_addmodulescore_validation.R` | 6 |
| `analysis/pipeline/07_fine_annotation/10_small_lineage_heterogeneity_check.R` | 5 |
| `analysis/pipeline/07_fine_annotation/11_T_cluster_DC_resolve.R` | 3 |
| `analysis/pipeline/07_fine_annotation/12_QC_check_T_cluster_8_10_11_12.R` | 2 |
| `analysis/pipeline/07_fine_annotation/13_batch_composition_check.R` | 1 |
| `analysis/pipeline/07_fine_annotation/14a_small_lineage_cluster_sizes.R` | 5 |
| `analysis/pipeline/07_fine_annotation/14b_small_lineage_summary.R` | 1 |
| `analysis/pipeline/07_fine_annotation/15_T_cluster7_13_quick_check.R` | 1 |
| `analysis/pipeline/08_reassembly/01_reassign_and_finalize.R` | 9 |
| `analysis/pipeline/08_reassembly/02_reassign_v2_exclude_NKT_ambiguous.R` | 9 |
| `analysis/pipeline/08_reassembly/03_extract_cDC_v3.R` | 4 |
| `analysis/pipeline/08_reassembly/04_apply_TEMRA_reassign_v4.R` | 6 |
| `analysis/pipeline/08_reassembly/05_relabel_T_cluster_technical_v5.R` | 4 |
| `analysis/pipeline/08_reassembly/06_flag_small_lineage_doublets_v6.R` | 7 |
| `analysis/pipeline/08_reassembly/07_compile_final_confidence_table.R` | 3 |
| `analysis/pipeline/08_reassembly/check_colnames.R` | 2 |
| `analysis/pipeline/09_aging_ncrna/01_subtype_donor_coverage.R` | 3 |
| `analysis/pipeline/09_aging_ncrna/02_cohort_overview.R` | 2 |
| `analysis/pipeline/09_aging_ncrna/03_check_raw_counts.R` | 1 |
| `analysis/pipeline/09_aging_ncrna/04_export_curated_object.R` | 2 |
| `analysis/pipeline/09_aging_ncrna/05_check_batch_col.R` | 1 |
| `analysis/pipeline/09_aging_ncrna/06_verify_batch_single_donor.R` | 1 |
| `analysis/pipeline/09_aging_ncrna/07_verify_expnames_batch.R` | 1 |
| `analysis/pipeline/09_aging_ncrna/08_pseudobulk_aggregation.R` | 2 |
| `analysis/pipeline/09_aging_ncrna/09_pseudobulk_DE_age_sex.R` | 2 |
| `analysis/pipeline/09_aging_ncrna/10_batch_age_detail.R` | 3 |
| `analysis/pipeline/09_aging_ncrna/11_optionB_batch_subset_thresholds.R` | 3 |
| `analysis/pipeline/09_aging_ncrna/12_permutation_null_check.R` | 2 |
| `analysis/pipeline/09_aging_ncrna/13_optionA_dream_mixed_model.R` | 2 |
| `analysis/pipeline/09_aging_ncrna/14_compare_optionA_optionB_overlap.R` | 3 |
| `analysis/pipeline/09_aging_ncrna/15_pathway_level_AB_agreement.R` | 3 |
| `analysis/pipeline/09_aging_ncrna/16_check_naiveB_overlap_terms.R` | 3 |
| `analysis/pipeline/09_aging_ncrna/17_fix_pathway_summary.R` | 1 |
| `analysis/pipeline/09_aging_ncrna/18_negative_control_sex_check.R` | 4 |
| `analysis/pipeline/09_aging_ncrna/19_fixedeffect_batch_model.R` | 2 |
| `analysis/pipeline/09_aging_ncrna/20_positive_control_immunosenescence.R` | 2 |
| `analysis/pipeline/09_aging_ncrna/21_check_Tcell_positive_control.R` | 1 |
| `analysis/pipeline/09_aging_ncrna/22_raw_pvalue_counts.R` | 2 |
| `analysis/pipeline/09_aging_ncrna/23_final_summary_table.R` | 3 |
| `analysis/pipeline/09_aging_ncrna/24_camera_gsea_hallmark.R` | 3 |
| `analysis/pipeline/09_aging_ncrna/25_gene_biotype_annotation.R` | 2 |
| `analysis/pipeline/09_aging_ncrna/26_ncRNA_subset_fdr.R` | 3 |
| `analysis/pipeline/09_aging_ncrna/27_ncRNA_mRNA_partners.R` | 5 |
| `analysis/pipeline/09_aging_ncrna/28_partner_go_kegg_enrichment.R` | 4 |
| `analysis/pipeline/09_aging_ncrna/29_celltype_pooled_enrichment.R` | 4 |
| `analysis/pipeline/09_aging_ncrna/30_residual_pca_diagnostic.R` | 3 |
| `analysis/pipeline/09_aging_ncrna/31a_final_candidate_export.R` | 2 |
| `analysis/pipeline/09_aging_ncrna/31b_lncRNA_mRNA_correlation_percelltype.R` | 3 |
| `analysis/pipeline/09_aging_ncrna/32a_add_age_trend.R` | 2 |
| `analysis/pipeline/09_aging_ncrna/32b_mRNA_mRNA_negative_control.R` | 4 |
| `analysis/pipeline/09_aging_ncrna/33a_fix_encoding_and_age_plots.R` | 2 |
| `analysis/pipeline/09_aging_ncrna/33b_permutation_calibration_diagnostic.R` | 3 |
| `analysis/pipeline/09_aging_ncrna/34a_correlation_histograms.R` | 4 |
| `analysis/pipeline/09_aging_ncrna/34b_global_confound_pca_check.R` | 3 |
| `analysis/pipeline/09_aging_ncrna/35_fdr005_go_kegg_enrichment.R` | 4 |
| `analysis/pipeline/09_aging_ncrna/36_add_ncrna_biotype_column.R` | 3 |
| `analysis/pipeline/09_aging_ncrna/check_age_col.R` | 1 |
| `manuscript/analyze_major5_regions.py` | 1 |
| `manuscript/audit_actual_batch_workflow.py` | 1 |
| `manuscript/audit_response_v2.py` | 1 |
| `manuscript/build_response_materials.py` | 1 |
| `manuscript/build_revision_plan.py` | 1 |
| `manuscript/bundle_response_evidence.py` | 1 |
| `manuscript/finalize_enrichment_step10.py` | 1 |
| `manuscript/package_major5_regions.py` | 1 |
| `manuscript/package_response_evidence.py` | 1 |
| `manuscript/remove_permutation_step09.py` | 1 |
| `manuscript/render_figure5_step09.py` | 1 |
| `manuscript/render_revision_plan.py` | 1 |
| `manuscript/replace_figures_step04.py` | 1 |
| `manuscript/response_annotation_audit.py` | 1 |
| `manuscript/response_statistics.py` | 1 |
| `manuscript/revise_abstract_step01.py` | 1 |
| `manuscript/revise_age_analysis_step08.py` | 1 |
| `manuscript/revise_annotation_step07.py` | 1 |
| `manuscript/revise_enrichment_step10.py` | 1 |
| `manuscript/revise_integration_step06.py` | 1 |
| `manuscript/revise_introduction_step02.py` | 1 |
| `manuscript/revise_methods_step05.py` | 1 |
| `manuscript/run_major5_r.py` | 1 |
| `manuscript/run_response_r.py` | 1 |
| `manuscript/supplement_metadata_step03.py` | 1 |
| `manuscript/verify_abstract_word_step01.py` | 1 |
| `manuscript/verify_major5_regions.py` | 1 |
| `manuscript/verify_response_inputs.py` | 1 |
| `manuscript/verify_revision_word.py` | 1 |
| `release/data_package/finalize_data_package.py` | 1 |
| `release/data_package/finalize_final25_markers.py` | 1 |
| `release/data_package/prepare_data_package.py` | 1 |
| `release/data_package/render_atlas_overview.py` | 1 |
| `release/data_package/validate_data_package.py` | 1 |
| `release/sqlite/apply_english_figures.py` | 1 |
| `release/sqlite/browser_compare.py` | 1 |
| `release/sqlite/build_database.py` | 1 |
| `release/sqlite/build_django52_patch.py` | 1 |
| `release/sqlite/build_expression_release.py` | 1 |
| `release/sqlite/build_release.py` | 1 |
| `release/sqlite/check_django52_linux.py` | 1 |
| `release/sqlite/check_english_browser.py` | 1 |
| `release/sqlite/check_expression_browser.py` | 1 |
| `release/sqlite/check_linux_expression_values.py` | 1 |
| `release/sqlite/compare_backends.py` | 1 |
| `release/sqlite/finalize_django52_patch.py` | 1 |
| `release/sqlite/finalize_expression_delivery.py` | 1 |
| `release/sqlite/finish_linux_relocation.py` | 1 |
| `release/sqlite/refresh_archive_metadata.py` | 1 |
| `release/sqlite/run_app_tests.py` | 1 |
| `release/sqlite/run_expression_regressions.py` | 1 |
| `release/sqlite/runtime/app/config/settings.py` | 1 |
| `release/sqlite/split_transfer.py` | 1 |
| `release/sqlite/test_database.py` | 1 |
| `release/sqlite/test_expression_api.py` | 1 |
| `release/sqlite/test_relocation.py` | 1 |
| `release/sqlite/test_transfer_merge.py` | 1 |
| `release/sqlite/verify_expression_release.py` | 1 |

## Not included

- Large data: `20250106harmony*.rds*`, `data/`, `rerun/*/results`, `test/*/results`, `corre_test/results`, `releases/*.zip`, and the website file `static/tsv/integrated_expression_matrix.tsv`
- Runtime environments: `venv/`, `local_env/.venv`, `local_env/R-library`, `local_env/runtime`, `scripts/release_sqlite/wheelhouse`
- Secrets: `ncRNAdatabase/.env` (replaced by `website/.env.example`); the database password and old SECRET_KEY hard-coded in `settings.py` now come from environment variables
- Manuscript text, reviewer responses, third-party paper PDFs, expert consultation and progress notes, and process logs (`*.log`)
