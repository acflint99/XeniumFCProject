# Script review — 22 October 2026

## Scope and limits

The intended continuation was resolved by reading the chat “Check raw clusters for eCN markers”: wait for BACKUP COMPLETE from the verified plot backup, then rebuild reference labels through the four review-gated phases in UPDATED_REFERENCES_TO_MERGES.md. This replaces derived RDS objects as well as plots. The backup protects plot formats only; the run ID separates ledgers/configuration snapshots, not analysis output paths.

This is a review of local files selected from the original pasted status plus newer residual dependencies. This folder has no Git repository. The exact committed Cheaha content, renv.lock diff, HPC package versions, input RDS contents and job states could not be verified. A blanket scientific sign-off is not supported. No source scripts were changed, analysis jobs submitted, or production outputs replaced by this review.

## Findings and readiness

1. **P1 — RL label approval is not bound to the fitted source.** xenium_rl_06_annotate_subclusters.R:602–646 verifies that marker-review outputs match the current input, then applies the hard-coded map approved on 2026-10-17. Regenerating review evidence on a different fit with the same integer cluster set can satisfy these checks without a new label decision. A refreshed fit must receive a fresh reviewed map and a source-bound approval guard; evidence generation alone is insufficient. Affected downstream results: RL labels/mapping, combined and corrected broad labels, both merges, processing, comparisons and figures. Preserve reviewed historical outputs for rollback; do not reuse numeric IDs across fits. Phase 4 must wait for approval. No new labels or guard values were invented here.

2. **P2 — The checked-in dependency regression test is stale.** test_workflow_dependencies.py:29 expects residual stability directly after residual QC. The current submitter inserts residual_postqc between them. Running this test fails with AssertionError. The intended assertions are QC -> post-QC (or no-removal -> post-QC), post-QC -> stability, stability -> marker review. An independent recorder exercised the actual annotation, regions, postqc/remove, postqc/none and merges branches without calling R or Slurm and confirmed this sequence. Update the test rather than removing the post-QC stage.

3. **P2 — Workflow documentation contradicts residual scientific behavior.** WORKFLOW_ALIGNMENT_20261022.md:14–15 states that residual embeddings/partitions are retained after removals. R/residual_post_qc_processing.R refits normalization/PCA/Harmony/UMAP/neighbors/clustering after removals and reuses representations only for no-removal. UPDATED_REFERENCES_TO_MERGES.md describes the new behavior correctly. The alignment guide's validation-success statements also predate the currently failing dependency test. Correct the documentation before treating it as the current scientific record.

The VZ 1,447,477-cell guard and its map in xenium_vz_06_annotate_subclusters.R, plus validate_xenium_regional_mapping.R, deliberately describe an older reviewed fit. Retain validation and replace these only after fresh source/marker review; a fresh cohort is not ready for Phase 4 merely because Phase 3 finished.

## Verification performed

- All 113 selected local R files parsed successfully. This includes some files excluded from the Git batches; see the inventory below. Parsing does not establish numerical or scientific correctness.
- All 77 selected shell/Slurm files passed bash -n; launcher directives, command targets and array/resource declarations were inspected.
- Project-wide stack-limit check passed: 172 shell files, 299 Rscript calls.
- Structural configuration validation passed: 41 biological samples, 7 multi-sample slide directories, 3 pilot samples. Manifest sample IDs are unique. The old 34-sample helpers are not the current refresh route.
- Twelve synthetic R tests passed: heatmap-marker handling; stability; resolution comparison; residual post-QC refit/reuse; VZ slimming/marker equivalence; spatial FOV merge; atlas pure checks and isolated integration; residual QC and removal/label/mapping integration; sex-marker expression; vascular labels/palettes.
- The MetaNeighbor synthetic engine test could not run because MetaNeighbor is absent locally. Earlier pasted HPC output showed that test passing there; repeat it using project-root renv activation if the HPC environment has changed. No packages were installed.
- The existing Python dependency regression test fails as described above. Separate recording of the actual submission branches passed without job submission.
- Supported path-only dry-runs were exercised for Science standardization, residual post-QC, VZ/RL/residual stability and Aldinger MetaNeighbor comparison. They reported unavailable local HPC input files; MetaNeighbor additionally reported its missing package/API. They did not load production RDS objects. Science standardization prints DRY-RUN FAIL but returns zero; the phase helper compensates by explicitly rejecting that text. Do not use exit status alone to judge that driver's standalone preflight.

## Execution boundaries

Phase 1: reference preparations -> reference validation -> transfer -> consensus -> threshold/Unknown-QC evidence. Stop for fresh threshold/Unknown decisions.

Phase 2: approved decisions -> routing -> all regional subsets/merges/integrations -> QC evidence. Stop for fresh QC choices.

Phase 3: explicit QC choices -> post-QC processing -> stability -> marker evidence. Stop for fresh labels and matching source guards.

Phase 4: approved labels -> mapping -> combine/correct broad -> nonspatial and spatial merges, with Spearman/MetaNeighbor after nonspatial merge. Existing merge validator assumptions must have been updated to the freshly approved VZ input.

Do not submit all phases together or reuse old Unknown/QC/cluster IDs. The submitter checks selected job names once, not all manual R sessions or subsequently submitted jobs. Confirm no competing writers to these output paths. The plot backup is not an RDS rollback.

Before running on Cheaha, verify that newer dependencies exist and are tracked: scripts/R/residual_post_qc_processing.R, scripts/R/regional_resolution_inputs.R, scripts/xenium_residual_05_reintegrate_post_qc.R, scripts/run_xenium_residual_05_reintegrate_post_qc.slurm, scripts/xenium_residual_05c_resolution_stability.R, scripts/run_xenium_residual_05c_resolution_stability.slurm and the exact reviewed Science CSV. The commit helper's original status snapshot cannot establish that newer local files were uploaded/committed.

## Runtime estimates

Checks: parse under 10 seconds/file (the combined parse completed in about a second locally), shell syntax under 5 seconds/file, structural config under 1 minute, HPC --check-files roughly 1–5 minutes depending on storage, synthetic tests generally under 1 minute each (local pass durations 0.2–19.1 seconds). Phase dry-runs: about 1–3 minutes, paths/small tables only.

Active computation excluding queues/review: conditional Science reprocessing 1–8 hours; reference two-stage chains 10–120 minutes; transfer 8–50 min/task, 41 tasks/reference at concurrency 3 about 2–12 h/reference; consensus apply 15–90 min/task, 41 at concurrency 6 about 1.75–10.5 h; broad scores 2–15 min/task, 123 at concurrency 6 about 0.7–5.25 h; regional subsets 1–5 min/task, 41 at concurrency 3 about 14–70 min/branch; VZ/RL integration 4–16/2–8 h; post-QC after removals VZ/RL 6–16/3–8 h, residual 15–120 min; stability VZ/RL/residual 4–20 h/2–12 h/5–60 min; merges nonspatial/spatial 0.5–4/1–12 h; Spearman 1–6 h; MetaNeighbor 0.5–4 h/reference task, three tasks at concurrency 1 about 1.5–12 h. These are mostly low-confidence planning estimates from static inspection and related resource history, not Slurm requested limits. See UPDATED_REFERENCES_TO_MERGES.md for individual stage estimates/limits.

## Syntax-check inventory

These files received syntax checks; detailed behavioral inspection focused on configuration/task mapping, reference preparation, residual refit/removal/mapping, reviewed-label application, combined/corrected labels, merges, and submission dependencies. This inventory does not imply an exhaustive line-by-line scientific audit of every plotting helper.

- `Gene expression matrix.R`
- `R/atlas_qc.R`
- `R/corrected_broad_labels.R`
- `R/dotplot_helpers.R`
- `R/downstream_resource_logging.R`
- `R/metaneighbor_original_io.R`
- `R/metaneighbor_results.R`
- `R/nonspatial_merge_plots.R`
- `R/palette_refresh.R`
- `R/reference_similarity_plots.R`
- `R/regional_cluster_stability.R`
- `R/regional_resolution_comparison.R`
- `R/regional_resolution_inputs.R`
- `R/residual_post_qc_processing.R`
- `R/residual_spatial_reports.R`
- `R/rl_bg_spatial_diagnostics.R`
- `R/rl_umap_selected.R`
- `R/science_ecn_marker_evidence.R`
- `R/science_original_reference.R`
- `R/science_reviewed_mapping.R`
- `R/spatial_report_helpers.R`
- `R/subcluster_review_markers.R`
- `R/vz_resolution_efficiency.R`
- `R/vz_rl_batch_merge.R`
- `R/vz_rl_spatial_report_helpers.R`
- `R/xenium_harmony_audit.R`
- `R/xenium_original_plots.R`
- `R/xenium_replicate_marker_evidence.R`
- `R/xenium_residual_qc.R`
- `R/xenium_residual_qc_removal.R`
- `R/xenium_rl_identity_diagnostics.R`
- `audit_science_shoji_metadata.R`
- `audit_xenium_merged_outputs.R`
- `color_palette.R`
- `finish_xenium_new_samples_20261015.sh`
- `inspect_science_original_h5.R`
- `inspect_science_shoji.sh`
- `migrate_output_folders.sh`
- `migrate_script_names.sh`
- `migrate_vz_rl_layout.py`
- `rebuild_xenium_regions_20261015.sh`
- `refresh_combined_sample_plots_original.R`
- `refresh_current_plots.R`
- `refresh_reference_plots_original.R`
- `refresh_spatial_umaps_original.R`
- `refresh_xenium_consensus_reports_20261015.sh`
- `retry_xenium_harmony_audits_20261016.sh`
- `run_aldinger_02_standardize_cell_types.slurm`
- `run_gene_expression_matrix.slurm`
- `run_refresh_current_plots.slurm`
- `run_refresh_reference_plots_original.slurm`
- `run_science_ecn_markers.slurm`
- `run_science_map_reviewed_res2.slurm`
- `run_science_reprocess_res2.slurm`
- `run_science_reprocess_res3.slurm`
- `run_xenium_annotate_01b_build_aldinger_resolution5_plot_report.slurm`
- `run_xenium_annotate_03d_plot_report_resolution5_all_samples_weighted2of3.slurm`
- `run_xenium_annotate_03d_plot_report_resolution5_all_samples_weighted2of3_merge.slurm`
- `run_xenium_atlas_qc.slurm`
- `run_xenium_compare_metaneighbor.slurm`
- `run_xenium_compare_reference_similarity.slurm`
- `run_xenium_diagnostic_cn_markers.slurm`
- `run_xenium_original_plots.slurm`
- `run_xenium_residual_01_subset_samples.slurm`
- `run_xenium_residual_04a_review_qc.slurm`
- `run_xenium_residual_04b_apply_qc.slurm`
- `run_xenium_residual_05_plot_subclusters.slurm`
- `run_xenium_residual_05_reintegrate_post_qc.slurm`
- `run_xenium_residual_05c_resolution_stability.slurm`
- `run_xenium_residual_06_map_to_samples.slurm`
- `run_xenium_residual_07_plot_samples.slurm`
- `run_xenium_rl_03a_audit_harmony.slurm`
- `run_xenium_rl_04_review_qc.slurm`
- `run_xenium_rl_05_reintegrate_post_qc.slurm`
- `run_xenium_rl_05a_diagnose_post_qc.slurm`
- `run_xenium_rl_05b_k_resolution_sensitivity.slurm`
- `run_xenium_rl_05c_resolution_stability.slurm`
- `run_xenium_rl_05d_compare_resolutions.slurm`
- `run_xenium_rl_06_annotate_subclusters.slurm`
- `run_xenium_rl_06a_build_replicate_marker_evidence.slurm`
- `run_xenium_rl_06b_diagnose_identities.slurm`
- `run_xenium_rl_06c_compare_umap.slurm`
- `run_xenium_rl_06c_render_selected_umap.slurm`
- `run_xenium_rl_06d_bg_spatial_markers.slurm`
- `run_xenium_rl_07_map_to_samples.slurm`
- `run_xenium_rl_08_plot_samples.slurm`
- `run_xenium_sex_marker_expression.slurm`
- `run_xenium_vz_03a_audit_harmony.slurm`
- `run_xenium_vz_04_review_qc.slurm`
- `run_xenium_vz_05_reintegrate_post_qc.slurm`
- `run_xenium_vz_05c_resolution_stability.slurm`
- `run_xenium_vz_05d_compare_resolutions.slurm`
- `run_xenium_vz_06_annotate_subclusters.slurm`
- `run_xenium_vz_06a_build_replicate_marker_evidence.slurm`
- `run_xenium_vz_07_map_to_samples.slurm`
- `run_xenium_vz_08_plot_samples.slurm`
- `run_xenium_vz_diagnostic_purkinje_dotplot.slurm`
- `run_xenium_vz_rl_01_combine_labels.slurm`
- `run_xenium_vz_rl_02_correct_broad_labels.slurm`
- `run_xenium_vz_rl_03_nonspatial_merge.slurm`
- `run_xenium_vz_rl_03_spatial_merge.slurm`
- `run_xenium_vz_rl_04_nonspatial_process.slurm`
- `run_xenium_vz_rl_04_spatial_integrate.slurm`
- `run_xenium_vz_rl_05_nonspatial_plots.slurm`
- `run_xenium_vz_rl_diagnostic_compare_unknown_annotations.slurm`
- `run_xenium_vz_rl_diagnostic_rl_vz_marker_dotplots.slurm`
- `run_xenium_vz_rl_reports.slurm`
- `science_01_standardize_cell_types.R`
- `science_03_map_reviewed_res2.R`
- `sepp_01_standardize_cell_types.R`
- `submit_refresh_current_plots.sh`
- `submit_updated_references_to_merges.sh`
- `submit_vz17_differentiating_gcs_remerge.sh`
- `submit_vz_marker_plot_refresh_after_jobs.sh`
- `submit_xenium_atlas_qc.sh`
- `submit_xenium_downstream_array.sh`
- `submit_xenium_original_plots.sh`
- `submit_xenium_residual_reports.sh`
- `submit_xenium_rl_bg_spatial_markers.sh`
- `submit_xenium_sex_marker_expression.sh`
- `test_nonspatial_heatmap_markers.R`
- `test_regional_cluster_stability.R`
- `test_regional_resolution_comparison.R`
- `test_residual_post_qc_processing.R`
- `test_vz_resolution_efficiency.R`
- `test_vz_rl_spatial_merge.R`
- `test_xenium_atlas_qc.R`
- `test_xenium_atlas_qc_integration.R`
- `test_xenium_metaneighbor_engine.R`
- `test_xenium_residual_qc.R`
- `test_xenium_residual_qc_removal.R`
- `test_xenium_sex_marker_expression.R`
- `validate_xenium_regional_mapping.R`
- `validate_xenium_vz_rl_02_correct_broad.R`
- `xenium_annotate_01b_build_aldinger_resolution5_plot_report.R`
- `xenium_annotate_03_apply_consensus.R`
- `xenium_annotate_03d_plot_report.R`
- `xenium_atlas_plot_qc.R`
- `xenium_atlas_qc.R`
- `xenium_compare_metaneighbor.R`
- `xenium_compare_reference_similarity.R`
- `xenium_diagnostic_cn_markers.R`
- `xenium_original_plot_plan.R`
- `xenium_redraw_reference_similarity.R`
- `xenium_regional_05c_resolution_stability.R`
- `xenium_residual_04_review_subclusters.R`
- `xenium_residual_04a_review_qc.R`
- `xenium_residual_04b_apply_qc.R`
- `xenium_residual_05_apply_reviewed_labels.R`
- `xenium_residual_05_plot_subclusters.R`
- `xenium_residual_05_reintegrate_post_qc.R`
- `xenium_residual_05c_resolution_stability.R`
- `xenium_residual_06_map_to_samples.R`
- `xenium_residual_07_plot_samples.R`
- `xenium_rl_02_merge_samples.R`
- `xenium_rl_03_integrate.R`
- `xenium_rl_04_review_qc.R`
- `xenium_rl_05_reintegrate_post_qc.R`
- `xenium_rl_05a_diagnose_post_qc.R`
- `xenium_rl_05b_k_resolution_sensitivity.R`
- `xenium_rl_05d_compare_resolutions.R`
- `xenium_rl_06_annotate_subclusters.R`
- `xenium_rl_06a_build_replicate_marker_evidence.R`
- `xenium_rl_06b_diagnose_identities.R`
- `xenium_rl_06c_compare_umap.R`
- `xenium_rl_06d_bg_spatial_markers.R`
- `xenium_rl_07_map_to_samples.R`
- `xenium_rl_09_plot_counts.R`
- `xenium_rl_plot_sample.R`
- `xenium_sex_marker_expression.R`
- `xenium_vz_02_merge_samples.R`
- `xenium_vz_03_integrate.R`
- `xenium_vz_04_review_qc.R`
- `xenium_vz_05_reintegrate_post_qc.R`
- `xenium_vz_05d_compare_resolutions.R`
- `xenium_vz_06_annotate_subclusters.R`
- `xenium_vz_07_map_to_samples.R`
- `xenium_vz_09a_plot_counts.R`
- `xenium_vz_diagnostic_purkinje_dotplot.R`
- `xenium_vz_plot_sample.R`
- `xenium_vz_rl_01_combine_labels.R`
- `xenium_vz_rl_02_correct_broad_labels.R`
- `xenium_vz_rl_03_nonspatial_merge.R`
- `xenium_vz_rl_03_spatial_merge.R`
- `xenium_vz_rl_04_05_nonspatial_process_and_plot.R`
- `xenium_vz_rl_04_spatial_integrate.R`
- `xenium_vz_rl_diagnostic_compare_unknown_annotations.R`
- `xenium_vz_rl_diagnostic_rl_vz_marker_dotplot.R`
- `xenium_vz_rl_optional_cluster_counts.R`
- `xenium_vz_rl_optional_consensus_spatial.R`
- `xenium_vz_rl_reports.R`
