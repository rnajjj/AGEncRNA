# 迁移对照表

本仓库由原工作区整理而来。原工作区保持不变，大体积数据与结果仍留在原处，通过环境变量 `AGENCRNA_ROOT` 引用。

## 目录对照

| 原路径 | 新路径 | 操作 | 说明 |
|---|---|---|---|
| `rerun/01_theta_grid/scripts/` | `analysis/pipeline/01_harmony_theta_grid/` | 复制 | 仅脚本；results/、logs/ 不上传 |
| `rerun/02_clisi_theta_select/scripts/` | `analysis/pipeline/02_clisi_theta_selection/` | 复制 | 仅脚本；results/、logs/ 不上传 |
| `rerun/03_coarse_clustering/scripts/` | `analysis/pipeline/03_coarse_clustering/` | 复制 | 仅脚本；results/、logs/ 不上传 |
| `rerun/04_coarse_annotation/scripts/` | `analysis/pipeline/04_coarse_annotation/` | 复制 | 仅脚本；results/、logs/ 不上传 |
| `rerun/05_lineage_subsetting/scripts/` | `analysis/pipeline/05_lineage_subsetting/` | 复制 | 仅脚本；results/、logs/ 不上传 |
| `rerun/06_fine_clustering/scripts/` | `analysis/pipeline/06_fine_clustering/` | 复制 | 仅脚本；results/、logs/ 不上传 |
| `rerun/07_fine_annotation/scripts/` | `analysis/pipeline/07_fine_annotation/` | 复制 | 仅脚本；results/、logs/ 不上传 |
| `rerun/08_reassembly/scripts/` | `analysis/pipeline/08_reassembly/` | 复制 | 仅脚本；results/、logs/ 不上传 |
| `rerun/09_aging_ncRNA/scripts/` | `analysis/pipeline/09_aging_ncrna/` | 复制 | 仅脚本；results/、logs/ 不上传 |
| `rerun/celltypist_test/scripts/` | `analysis/celltypist/` | 复制 | CellTypist 参考注释 |
| `corre_test/scripts/` | `analysis/correlation_validation/` | 复制 | lncRNA-mRNA 相关性验证 |
| `test/01_reproduce_original_clustering/scripts/` | `analysis/diagnostics/01_reproduce_original_clustering/` | 复制 | 审稿意见诊断 |
| `test/02_diagnose_young_cluster/scripts/` | `analysis/diagnostics/02_diagnose_young_cluster/` | 复制 | 审稿意见诊断 |
| `test/05_sample_level_qc_audit/scripts/` | `analysis/diagnostics/05_sample_level_qc_audit/` | 复制 | 审稿意见诊断 |
| `test/README.md` | `analysis/diagnostics/README.md` | 复制 |  |
| `Rscript/` | `analysis/legacy/` | 复制+改名 | 早期脚本，中文文件名改为英文，按用途分组 |
| `ncRNAdatabase/` | `website/` | 复制 | Django 网站；去掉 venv、staticfiles、.env、.idea、__pycache__ 和 354 MB 的表达矩阵 TSV |
| `scripts/release_sqlite/` | `release/sqlite/` | 复制 | SQLite 离线发布包构建与验证；wheelhouse 不上传 |
| `scripts/website/` | `release/data_package/` | 复制 | 网站数据包导出与校验 |
| `scripts/manuscript/` | `manuscript/` | 复制 | 论文修订自动化脚本；论文正文、回复信不上传 |
| `local_env/*.py, *.md` | `tools/local_env/` | 复制 | 本地 MySQL 预览环境；.venv、R-library、runtime、reports 不上传 |
| `deployment/linux-container/` | `deployment/linux_container/` | 复制 | 部署说明；`reference/`（含登录信息）和 docx 模板不上传，服务器地址替换为 `<SERVER_IP>` |
| `test/00_env/environment.yml` | `configs/environment.yml` | 复制 | conda 环境 |
| `cell_annotation_methodology_for_expert_review.md` | `docs/methods/cell_annotation_methodology.md` | 复制 |  |
| `model_design_v1.md` | `docs/methods/model_design_v1.md` | 复制 |  |
| `test/DIAGNOSTIC_REPORT_for_expert_review.md` | `docs/methods/young_cluster_diagnostic_report.md` | 复制 |  |
| `move_to_docker.md` | — | 不上传 | 个人迁移备忘，含登录信息 |
| `releases/README.md` | `docs/releases/README.md` | 复制 |  |
| `releases/agencrna-sqlite-v1.1.0/README.md` | `docs/releases/v1.1.0.md` | 复制 |  |

## 改名的脚本

| 原文件 | 新文件 |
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
| `Rscript/2-RNA_seurat_preprocessing.R` | `analysis/legacy/preprocessing_integration/seurat_preprocessing.R` |
| `Rscript/高标准过滤数据harmony整合.R` | `analysis/legacy/preprocessing_integration/qc_filter_harmony_integration.R` |
| `Rscript/前4个批次的整合代码.R` | `analysis/legacy/preprocessing_integration/integration_batches_1to4.R` |
| `Rscript/第4第5批次一起整合.R` | `analysis/legacy/preprocessing_integration/integration_batches_4_5.R` |
| `Rscript/第5批次CCA整合.R` | `analysis/legacy/preprocessing_integration/integration_batch5_cca.R` |
| `Rscript/CCA和RPCA整合.R` | `analysis/legacy/preprocessing_integration/integration_cca_rpca.R` |
| `Rscript/SCT整合尝试.R` | `analysis/legacy/preprocessing_integration/integration_sctransform_trial.R` |
| `Rscript/scVI整合数据.py` | `analysis/legacy/preprocessing_integration/integration_scvi.py` |
| `Rscript/拆分.R` | `analysis/legacy/preprocessing_integration/split_object.R` |
| `Rscript/计算log与注释基因.R` | `analysis/legacy/preprocessing_integration/log_transform_annotate_genes.R` |
| `Rscript/findmarkers&findallmarkers差异表达分析.R` | `analysis/legacy/differential_expression/de_findmarkers.R` |
| `Rscript/差异表达分析与富集分析（旧版未分群）.R` | `analysis/legacy/differential_expression/de_enrichment_unclustered_old.R` |
| `Rscript/跨年龄段的差异表达分析.R` | `analysis/legacy/differential_expression/de_across_age_groups.R` |
| `Rscript/基因与年龄统计检验.R` | `analysis/legacy/differential_expression/gene_age_association_test.R` |
| `Rscript/多种方法的富集分析.R` | `analysis/legacy/differential_expression/enrichment_multi_method.R` |
| `Rscript/fenxiNew.R` | `analysis/legacy/differential_expression/analysis_misc.R` |
| `Rscript/spear共表达分析.R` | `analysis/legacy/coexpression_network/coexpression_spearman.R` |
| `Rscript/共表达网络分析.R` | `analysis/legacy/coexpression_network/coexpression_network.R` |
| `Rscript/基因调控网络分析.R` | `analysis/legacy/coexpression_network/gene_regulatory_network.R` |
| `Rscript/筛选非编码RNA并找出其共表达基因.R` | `analysis/legacy/coexpression_network/select_ncrna_coexpressed_genes.R` |
| `Rscript/比较不同细胞相关mRNA.R` | `analysis/legacy/coexpression_network/compare_celltype_correlated_mrna.R` |
| `Rscript/导出数据到数据库.R` | `analysis/legacy/export/export_to_database.R` |
| `Rscript/导出网站所需表达数据.R` | `analysis/legacy/export/export_website_expression.R` |
| `Rscript/导出背景基因.R` | `analysis/legacy/export/export_background_genes.R` |
| `Rscript/提取支持画图的拟合分析结果.R` | `analysis/legacy/plotting/extract_fit_results_for_plots.R` |
| `Rscript/高标准绘图.R` | `analysis/legacy/plotting/plotting_publication.R` |

## 路径改写

分析脚本中的硬编码绝对路径改为 `file.path(PROJECT_ROOT, ...)`（R）或 `os.path.join(PROJECT_ROOT, ...)`（Python）；`release/`、`manuscript/` 下 Python 脚本的 `Path(__file__).resolve().parents[2]` 改为读取 `AGENCRNA_ROOT`。

| 文件 | 改写处数 |
|---|---|
| `analysis\celltypist\01_export_for_celltypist.R` | 3 |
| `analysis\celltypist\02_run_celltypist.py` | 3 |
| `analysis\celltypist\03_analyze_L2_L3.py` | 1 |
| `analysis\correlation_validation\01_step0_collinearity_diagnostic.R` | 2 |
| `analysis\correlation_validation\02_verify_simple_batch_removal_no_age_protect.R` | 3 |
| `analysis\correlation_validation\03_build_clean_residuals_all_units.R` | 4 |
| `analysis\correlation_validation\04_single_mRNA_correlation.R` | 4 |
| `analysis\correlation_validation\05_sva_diagnostic.R` | 5 |
| `analysis\correlation_validation\06_cis_positive_control.R` | 5 |
| `analysis\correlation_validation\07_pathway_level_correlation.R` | 4 |
| `analysis\correlation_validation\08_aggregate_crosscell_replication.R` | 1 |
| `analysis\correlation_validation\09_broad_lncRNA_covariate_check.R` | 5 |
| `analysis\correlation_validation\10_translation_dependency_pathway_check.R` | 3 |
| `analysis\correlation_validation\11_translation_activity_celltype_check.R` | 6 |
| `analysis\correlation_validation\12_abundance_confound_check.R` | 5 |
| `analysis\correlation_validation\13_baseline_prediction_experiment.R` | 5 |
| `analysis\correlation_validation\14_baseline_sanity_negctrl.R` | 3 |
| `analysis\correlation_validation\15_baseline_prediction_fixed.R` | 4 |
| `analysis\correlation_validation\16_shared_structure_identity_check.R` | 5 |
| `analysis\correlation_validation\17_baseline_prediction_umi_controlled.R` | 5 |
| `analysis\diagnostics\01_reproduce_original_clustering\01_load_and_cluster.R` | 3 |
| `analysis\diagnostics\02_diagnose_young_cluster\02_diagnose_clusters.R` | 2 |
| `analysis\diagnostics\05_sample_level_qc_audit\05_sample_qc_audit.R` | 2 |
| `analysis\diagnostics\05_sample_level_qc_audit\06_check_mt_gene_identity.R` | 2 |
| `analysis\pipeline\01_harmony_theta_grid\01_theta_grid_test.R` | 2 |
| `analysis\pipeline\01_harmony_theta_grid\02_theta_grid_test_dims30.R` | 2 |
| `analysis\pipeline\02_clisi_theta_selection\01_baseline_coarse_clustering.R` | 3 |
| `analysis\pipeline\02_clisi_theta_selection\02_baseline_coarse_clustering_lowres.R` | 2 |
| `analysis\pipeline\02_clisi_theta_selection\03_coarse_marker_dotplot.R` | 2 |
| `analysis\pipeline\02_clisi_theta_selection\04_ambiguous_cluster_markers.R` | 2 |
| `analysis\pipeline\02_clisi_theta_selection\05_ambiguous_removal_estimate.R` | 2 |
| `analysis\pipeline\02_clisi_theta_selection\06_singler_coarse_annotation.R` | 2 |
| `analysis\pipeline\02_clisi_theta_selection\07_split_by_lineage.R` | 2 |
| `analysis\pipeline\02_clisi_theta_selection\08_fine_clustering_Tcell.R` | 2 |
| `analysis\pipeline\02_clisi_theta_selection\09_fine_clustering_generic.R` | 2 |
| `analysis\pipeline\02_clisi_theta_selection\10_fine_clustering_lowres_generic.R` | 2 |
| `analysis\pipeline\02_clisi_theta_selection\11_fine_annotation_generic.R` | 2 |
| `analysis\pipeline\02_clisi_theta_selection\12_verify_technical_clusters.R` | 1 |
| `analysis\pipeline\02_clisi_theta_selection\13_check_qc_of_tech_clusters.R` | 1 |
| `analysis\pipeline\02_clisi_theta_selection\14_expanded_marker_recheck.R` | 2 |
| `analysis\pipeline\02_clisi_theta_selection\15_cLISI_formal_compute.R` | 5 |
| `analysis\pipeline\02_clisi_theta_selection\16_batch_colored_umap.R` | 4 |
| `analysis\pipeline\02_clisi_theta_selection\17_replot_celltype_umap.R` | 2 |
| `analysis\pipeline\03_coarse_clustering\01_celltypist_cluster_majority_vote.R` | 4 |
| `analysis\pipeline\03_coarse_clustering\02_cluster16_L2L3_check.R` | 4 |
| `analysis\pipeline\04_coarse_annotation\01_finalize_coarse_annotation.R` | 3 |
| `analysis\pipeline\05_lineage_subsetting\01_split_by_lineage.R` | 2 |
| `analysis\pipeline\06_fine_clustering\01_fine_clustering_generic.R` | 2 |
| `analysis\pipeline\07_fine_annotation\01_celltypist_L3_majority_vote.R` | 6 |
| `analysis\pipeline\07_fine_annotation\02_finalize_L2_primary.R` | 2 |
| `analysis\pipeline\07_fine_annotation\03_verify_NKT_ambiguity.R` | 4 |
| `analysis\pipeline\07_fine_annotation\04_cDC_investigation.R` | 2 |
| `analysis\pipeline\07_fine_annotation\05_cDC_marker_verification.R` | 3 |
| `analysis\pipeline\07_fine_annotation\06_TEMRA_subcluster_verification.R` | 3 |
| `analysis\pipeline\07_fine_annotation\07_cDC_underestimate_check.R` | 3 |
| `analysis\pipeline\07_fine_annotation\08_cDC2_borderline_resolve.R` | 3 |
| `analysis\pipeline\07_fine_annotation\09_addmodulescore_validation.R` | 6 |
| `analysis\pipeline\07_fine_annotation\10_small_lineage_heterogeneity_check.R` | 5 |
| `analysis\pipeline\07_fine_annotation\11_T_cluster_DC_resolve.R` | 3 |
| `analysis\pipeline\07_fine_annotation\12_QC_check_T_cluster_8_10_11_12.R` | 2 |
| `analysis\pipeline\07_fine_annotation\13_batch_composition_check.R` | 1 |
| `analysis\pipeline\07_fine_annotation\14a_small_lineage_cluster_sizes.R` | 5 |
| `analysis\pipeline\07_fine_annotation\14b_small_lineage_summary.R` | 1 |
| `analysis\pipeline\07_fine_annotation\15_T_cluster7_13_quick_check.R` | 1 |
| `analysis\pipeline\08_reassembly\01_reassign_and_finalize.R` | 9 |
| `analysis\pipeline\08_reassembly\02_reassign_v2_exclude_NKT_ambiguous.R` | 9 |
| `analysis\pipeline\08_reassembly\03_extract_cDC_v3.R` | 4 |
| `analysis\pipeline\08_reassembly\04_apply_TEMRA_reassign_v4.R` | 6 |
| `analysis\pipeline\08_reassembly\05_relabel_T_cluster_technical_v5.R` | 4 |
| `analysis\pipeline\08_reassembly\06_flag_small_lineage_doublets_v6.R` | 7 |
| `analysis\pipeline\08_reassembly\07_compile_final_confidence_table.R` | 3 |
| `analysis\pipeline\08_reassembly\check_colnames.R` | 2 |
| `analysis\pipeline\09_aging_ncrna\01_subtype_donor_coverage.R` | 3 |
| `analysis\pipeline\09_aging_ncrna\02_cohort_overview.R` | 2 |
| `analysis\pipeline\09_aging_ncrna\03_check_raw_counts.R` | 1 |
| `analysis\pipeline\09_aging_ncrna\04_export_curated_object.R` | 2 |
| `analysis\pipeline\09_aging_ncrna\05_check_batch_col.R` | 1 |
| `analysis\pipeline\09_aging_ncrna\06_verify_batch_single_donor.R` | 1 |
| `analysis\pipeline\09_aging_ncrna\07_verify_expnames_batch.R` | 1 |
| `analysis\pipeline\09_aging_ncrna\08_pseudobulk_aggregation.R` | 2 |
| `analysis\pipeline\09_aging_ncrna\09_pseudobulk_DE_age_sex.R` | 2 |
| `analysis\pipeline\09_aging_ncrna\10_batch_age_detail.R` | 3 |
| `analysis\pipeline\09_aging_ncrna\11_optionB_batch_subset_thresholds.R` | 3 |
| `analysis\pipeline\09_aging_ncrna\12_permutation_null_check.R` | 2 |
| `analysis\pipeline\09_aging_ncrna\13_optionA_dream_mixed_model.R` | 2 |
| `analysis\pipeline\09_aging_ncrna\14_compare_optionA_optionB_overlap.R` | 3 |
| `analysis\pipeline\09_aging_ncrna\15_pathway_level_AB_agreement.R` | 3 |
| `analysis\pipeline\09_aging_ncrna\16_check_naiveB_overlap_terms.R` | 3 |
| `analysis\pipeline\09_aging_ncrna\17_fix_pathway_summary.R` | 1 |
| `analysis\pipeline\09_aging_ncrna\18_negative_control_sex_check.R` | 4 |
| `analysis\pipeline\09_aging_ncrna\19_fixedeffect_batch_model.R` | 2 |
| `analysis\pipeline\09_aging_ncrna\20_positive_control_immunosenescence.R` | 2 |
| `analysis\pipeline\09_aging_ncrna\21_check_Tcell_positive_control.R` | 1 |
| `analysis\pipeline\09_aging_ncrna\22_raw_pvalue_counts.R` | 2 |
| `analysis\pipeline\09_aging_ncrna\23_final_summary_table.R` | 3 |
| `analysis\pipeline\09_aging_ncrna\24_camera_gsea_hallmark.R` | 3 |
| `analysis\pipeline\09_aging_ncrna\25_gene_biotype_annotation.R` | 2 |
| `analysis\pipeline\09_aging_ncrna\26_ncRNA_subset_fdr.R` | 3 |
| `analysis\pipeline\09_aging_ncrna\27_ncRNA_mRNA_partners.R` | 5 |
| `analysis\pipeline\09_aging_ncrna\28_partner_go_kegg_enrichment.R` | 4 |
| `analysis\pipeline\09_aging_ncrna\29_celltype_pooled_enrichment.R` | 4 |
| `analysis\pipeline\09_aging_ncrna\30_residual_pca_diagnostic.R` | 3 |
| `analysis\pipeline\09_aging_ncrna\31a_final_candidate_export.R` | 2 |
| `analysis\pipeline\09_aging_ncrna\31b_lncRNA_mRNA_correlation_percelltype.R` | 3 |
| `analysis\pipeline\09_aging_ncrna\32a_add_age_trend.R` | 2 |
| `analysis\pipeline\09_aging_ncrna\32b_mRNA_mRNA_negative_control.R` | 4 |
| `analysis\pipeline\09_aging_ncrna\33a_fix_encoding_and_age_plots.R` | 2 |
| `analysis\pipeline\09_aging_ncrna\33b_permutation_calibration_diagnostic.R` | 3 |
| `analysis\pipeline\09_aging_ncrna\34a_correlation_histograms.R` | 4 |
| `analysis\pipeline\09_aging_ncrna\34b_global_confound_pca_check.R` | 3 |
| `analysis\pipeline\09_aging_ncrna\35_fdr005_go_kegg_enrichment.R` | 4 |
| `analysis\pipeline\09_aging_ncrna\36_add_ncrna_biotype_column.R` | 3 |
| `analysis\pipeline\09_aging_ncrna\check_age_col.R` | 1 |
| `manuscript\analyze_major5_regions.py` | 1 |
| `manuscript\audit_actual_batch_workflow.py` | 1 |
| `manuscript\audit_response_v2.py` | 1 |
| `manuscript\build_response_materials.py` | 1 |
| `manuscript\build_revision_plan.py` | 1 |
| `manuscript\bundle_response_evidence.py` | 1 |
| `manuscript\finalize_enrichment_step10.py` | 1 |
| `manuscript\package_major5_regions.py` | 1 |
| `manuscript\package_response_evidence.py` | 1 |
| `manuscript\remove_permutation_step09.py` | 1 |
| `manuscript\render_figure5_step09.py` | 1 |
| `manuscript\render_revision_plan.py` | 1 |
| `manuscript\replace_figures_step04.py` | 1 |
| `manuscript\response_annotation_audit.py` | 1 |
| `manuscript\response_statistics.py` | 1 |
| `manuscript\revise_abstract_step01.py` | 1 |
| `manuscript\revise_age_analysis_step08.py` | 1 |
| `manuscript\revise_annotation_step07.py` | 1 |
| `manuscript\revise_enrichment_step10.py` | 1 |
| `manuscript\revise_integration_step06.py` | 1 |
| `manuscript\revise_introduction_step02.py` | 1 |
| `manuscript\revise_methods_step05.py` | 1 |
| `manuscript\run_major5_r.py` | 1 |
| `manuscript\run_response_r.py` | 1 |
| `manuscript\supplement_metadata_step03.py` | 1 |
| `manuscript\verify_abstract_word_step01.py` | 1 |
| `manuscript\verify_major5_regions.py` | 1 |
| `manuscript\verify_response_inputs.py` | 1 |
| `manuscript\verify_revision_word.py` | 1 |
| `release\data_package\finalize_data_package.py` | 1 |
| `release\data_package\finalize_final25_markers.py` | 1 |
| `release\data_package\prepare_data_package.py` | 1 |
| `release\data_package\render_atlas_overview.py` | 1 |
| `release\data_package\validate_data_package.py` | 1 |
| `release\sqlite\apply_english_figures.py` | 1 |
| `release\sqlite\browser_compare.py` | 1 |
| `release\sqlite\build_database.py` | 1 |
| `release\sqlite\build_django52_patch.py` | 1 |
| `release\sqlite\build_expression_release.py` | 1 |
| `release\sqlite\build_release.py` | 1 |
| `release\sqlite\check_django52_linux.py` | 1 |
| `release\sqlite\check_english_browser.py` | 1 |
| `release\sqlite\check_expression_browser.py` | 1 |
| `release\sqlite\check_linux_expression_values.py` | 1 |
| `release\sqlite\compare_backends.py` | 1 |
| `release\sqlite\finalize_django52_patch.py` | 1 |
| `release\sqlite\finalize_expression_delivery.py` | 1 |
| `release\sqlite\finish_linux_relocation.py` | 1 |
| `release\sqlite\refresh_archive_metadata.py` | 1 |
| `release\sqlite\run_app_tests.py` | 1 |
| `release\sqlite\run_expression_regressions.py` | 1 |
| `release\sqlite\runtime\app\config\settings.py` | 1 |
| `release\sqlite\split_transfer.py` | 1 |
| `release\sqlite\test_database.py` | 1 |
| `release\sqlite\test_expression_api.py` | 1 |
| `release\sqlite\test_relocation.py` | 1 |
| `release\sqlite\test_transfer_merge.py` | 1 |
| `release\sqlite\verify_expression_release.py` | 1 |

## 未上传的内容

- 大体积数据：`20250106harmony*.rds*`、`data/`、`rerun/*/results`、`test/*/results`、`corre_test/results`、`releases/*.zip`、网站 `static/tsv/integrated_expression_matrix.tsv`
- 运行环境：`venv/`、`local_env/.venv`、`local_env/R-library`、`local_env/runtime`、`scripts/release_sqlite/wheelhouse`
- 密钥：`ncRNAdatabase/.env`（改为 `website/.env.example`）；`settings.py` 中硬编码的数据库密码与旧 SECRET_KEY 已改为读取环境变量
- 论文正文、审稿回复、第三方论文 PDF、专家咨询与汇报记录、过程日志（`*.log`）
