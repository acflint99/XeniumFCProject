# Whole-file Git commit batches

Prepared from the pasted Cheaha status on 2026-10-22. The local scripts folder has no Git repository, so no commits have been created and the exact remote diffs have not been verified. Messages describe file groups and do not assert that scientific validation passed.

Copy `commit_batches.sh` to the Cheaha project root, then run:

```bash
bash commit_batches.sh
bash commit_batches.sh --commit
```

To preview or commit a single batch:

```bash
bash commit_batches.sh --batch 4
bash commit_batches.sh --commit --batch 4
```

The helper stages whole files, records tracked deletions alongside replacements, skips clean files, and refuses to commit if unrelated changes are already staged. It never pushes, runs analysis, installs packages, or modifies the lockfile contents. Running it again skips already committed files. Stop editing these files while it runs. Intermediate commits may depend on later batches because shared files are kept whole.

Estimated runtime: seconds to 2 minutes for preview or all commits, excluding any repository hooks; based on 236 explicitly selected file paths and local Git operations. Shell syntax checking takes under 5 seconds.

## Commit groups

### 1. Update workflow configuration and reviewed annotation tables

Group the existing configuration, broad taxonomy, and reviewed Unknown and residual annotation tables. These files record scientific routing and review decisions; this commit does not execute the analysis.

- `config/README.md`
- `config/config.yml`
- `config/reference_broad_taxonomy.csv`
- `config/reviewed_residual_subcluster_labels.csv`
- `config/reviewed_unknown_qc.csv`
- `scripts/xenium_annotate_03_apply_consensus.R`
- `config/reviewed_residual_qc_removals.csv`

### 2. Add reference review, standardization, and Science marker tools

Group reference standardization launchers, Science reviewed-label mapping, metadata inspection, and eCN marker evidence tools.

- `scripts/science_01_standardize_cell_types.R`
- `scripts/sepp_01_standardize_cell_types.R`
- `scripts/R/science_ecn_marker_evidence.R`
- `scripts/R/science_original_reference.R`
- `scripts/R/science_reviewed_mapping.R`
- `scripts/audit_science_shoji_metadata.R`
- `scripts/inspect_science_original_h5.R`
- `scripts/inspect_science_shoji.sh`
- `scripts/run_aldinger_02_standardize_cell_types.slurm`
- `scripts/run_science_ecn_markers.slurm`
- `scripts/run_science_map_reviewed_res2.slurm`
- `scripts/run_science_reprocess_res2.slurm`
- `scripts/run_science_reprocess_res3.slurm`
- `scripts/science_03_map_reviewed_res2.R`

### 3. Unify plot styling and add protected plot refresh workflows

Group the shared palette and DotPlot/report helpers with reference, consensus, and original-format plot refresh drivers and launchers.

- `scripts/R/dotplot_helpers.R`
- `scripts/R/spatial_report_helpers.R`
- `scripts/color_palette.R`
- `scripts/run_xenium_annotate_01b_build_aldinger_resolution5_plot_report.slurm`
- `scripts/run_xenium_annotate_03d_plot_report_resolution5_all_samples_weighted2of3.slurm`
- `scripts/run_xenium_annotate_03d_plot_report_resolution5_all_samples_weighted2of3_merge.slurm`
- `scripts/xenium_annotate_01b_build_aldinger_resolution5_plot_report.R`
- `scripts/xenium_annotate_03d_plot_report.R`
- `scripts/NONSPATIAL_PLOT_REFRESH.md`
- `scripts/PLOT_PALETTE_ARRAY_FIX_20261020.md`
- `scripts/PLOT_PALETTE_REFERENCE_FIX_20261020.md`
- `scripts/PLOT_PALETTE_REFRESH_20261019.md`
- `scripts/R/palette_refresh.R`
- `scripts/R/xenium_original_plots.R`
- `scripts/RESTORE_ORIGINAL_PLOT_FORMAT_20261020.md`
- `scripts/XENIUM_ORIGINAL_PLOTS_20261020.md`
- `scripts/refresh_combined_sample_plots_original.R`
- `scripts/refresh_current_plots.R`
- `scripts/refresh_reference_plots_original.R`
- `scripts/refresh_spatial_umaps_original.R`
- `scripts/refresh_xenium_consensus_reports_20261015.sh`
- `scripts/run_refresh_current_plots.slurm`
- `scripts/run_refresh_reference_plots_original.slurm`
- `scripts/run_xenium_original_plots.slurm`
- `scripts/submit_refresh_current_plots.sh`
- `scripts/submit_vz_marker_plot_refresh_after_jobs.sh`
- `scripts/submit_xenium_original_plots.sh`
- `scripts/xenium_original_plot_plan.R`

### 4. Update VZ and RL QC, resolution review, and sample mapping

Group VZ/RL merge, integration, Harmony audit, post-QC processing, stability and resolution comparisons, subcluster annotation, replicate evidence, and per-sample mapping/plots.

- `scripts/R/subcluster_review_markers.R`
- `scripts/R/xenium_harmony_audit.R`
- `scripts/R/xenium_replicate_marker_evidence.R`
- `scripts/run_xenium_rl_03a_audit_harmony.slurm`
- `scripts/run_xenium_rl_04_review_qc.slurm`
- `scripts/run_xenium_rl_05_reintegrate_post_qc.slurm`
- `scripts/run_xenium_rl_05a_diagnose_post_qc.slurm`
- `scripts/run_xenium_rl_05b_k_resolution_sensitivity.slurm`
- `scripts/run_xenium_rl_06_annotate_subclusters.slurm`
- `scripts/run_xenium_rl_06a_build_replicate_marker_evidence.slurm`
- `scripts/run_xenium_rl_07_map_to_samples.slurm`
- `scripts/run_xenium_rl_08_plot_samples.slurm`
- `scripts/run_xenium_vz_03a_audit_harmony.slurm`
- `scripts/run_xenium_vz_04_review_qc.slurm`
- `scripts/run_xenium_vz_05_reintegrate_post_qc.slurm`
- `scripts/run_xenium_vz_06_annotate_subclusters.slurm`
- `scripts/run_xenium_vz_06a_build_replicate_marker_evidence.slurm`
- `scripts/run_xenium_vz_07_map_to_samples.slurm`
- `scripts/run_xenium_vz_08_plot_samples.slurm`
- `scripts/xenium_rl_02_merge_samples.R`
- `scripts/xenium_rl_03_integrate.R`
- `scripts/xenium_rl_04_review_qc.R`
- `scripts/xenium_rl_05_reintegrate_post_qc.R`
- `scripts/xenium_rl_05a_diagnose_post_qc.R`
- `scripts/xenium_rl_05b_k_resolution_sensitivity.R`
- `scripts/xenium_rl_06_annotate_subclusters.R`
- `scripts/xenium_rl_06a_build_replicate_marker_evidence.R`
- `scripts/xenium_rl_07_map_to_samples.R`
- `scripts/xenium_rl_09_plot_counts.R`
- `scripts/xenium_rl_plot_sample.R`
- `scripts/xenium_vz_02_merge_samples.R`
- `scripts/xenium_vz_03_integrate.R`
- `scripts/xenium_vz_04_review_qc.R`
- `scripts/xenium_vz_05_reintegrate_post_qc.R`
- `scripts/xenium_vz_06_annotate_subclusters.R`
- `scripts/xenium_vz_07_map_to_samples.R`
- `scripts/xenium_vz_09a_plot_counts.R`
- `scripts/xenium_vz_plot_sample.R`
- `scripts/R/regional_cluster_stability.R`
- `scripts/R/regional_resolution_comparison.R`
- `scripts/R/vz_resolution_efficiency.R`
- `scripts/REGIONAL_RESOLUTION_REVIEW.md`
- `scripts/RL_RESOLUTION_COMPARISON.md`
- `scripts/STAGE6_MERGE_20261017.md`
- `scripts/VZ_DOTPLOT_OPTIMIZATION_20261018.md`
- `scripts/VZ_LABELS_20261017.md`
- `scripts/VZ_RESOLUTION_COMPARISON.md`
- `scripts/retry_xenium_harmony_audits_20261016.sh`
- `scripts/run_xenium_rl_05c_resolution_stability.slurm`
- `scripts/run_xenium_rl_05d_compare_resolutions.slurm`
- `scripts/run_xenium_vz_05c_resolution_stability.slurm`
- `scripts/run_xenium_vz_05d_compare_resolutions.slurm`
- `scripts/submit_vz17_differentiating_gcs_remerge.sh`
- `scripts/test_regional_cluster_stability.R`
- `scripts/test_regional_resolution_comparison.R`
- `scripts/test_vz_resolution_efficiency.R`
- `scripts/validate_xenium_regional_mapping.R`
- `scripts/xenium_regional_05c_resolution_stability.R`
- `scripts/xenium_rl_05d_compare_resolutions.R`
- `scripts/xenium_vz_05d_compare_resolutions.R`

### 5. Add residual QC review, exclusions, and reporting stages

Group residual review and approved-exclusion helpers, post-QC processing, reviewed-label application, mapping, and sample-report drivers.

- `scripts/run_xenium_residual_01_subset_samples.slurm`
- `scripts/run_xenium_residual_06_map_to_samples.slurm`
- `scripts/xenium_residual_04_review_subclusters.R`
- `scripts/xenium_residual_05_apply_reviewed_labels.R`
- `scripts/xenium_residual_06_map_to_samples.R`
- `scripts/R/residual_spatial_reports.R`
- `scripts/R/xenium_residual_qc.R`
- `scripts/R/xenium_residual_qc_removal.R`
- `scripts/run_xenium_residual_04a_review_qc.slurm`
- `scripts/run_xenium_residual_04b_apply_qc.slurm`
- `scripts/run_xenium_residual_05_plot_subclusters.slurm`
- `scripts/run_xenium_residual_07_plot_samples.slurm`
- `scripts/submit_xenium_residual_reports.sh`
- `scripts/test_xenium_residual_qc.R`
- `scripts/test_xenium_residual_qc_removal.R`
- `scripts/xenium_residual_04a_review_qc.R`
- `scripts/xenium_residual_04b_apply_qc.R`
- `scripts/xenium_residual_05_plot_subclusters.R`
- `scripts/xenium_residual_05_reintegrate_post_qc.R`
- `scripts/xenium_residual_07_plot_samples.R`

### 6. Reorganize combined-label, nonspatial, and spatial workflows

Group the deleted legacy entry points with their renamed replacements, corrected broad labels, batched merges, spatial reports, and migration utilities.

- `scripts/migrate_output_folders.sh`
- `scripts/run_xenium_vz_rl_00_compare_unknown_annotations.slurm`
- `scripts/run_xenium_vz_rl_01_combine_labels.slurm`
- `scripts/run_xenium_vz_rl_02_merge_samples.slurm`
- `scripts/run_xenium_vz_rl_03_plots_only.slurm`
- `scripts/run_xenium_vz_rl_03_process.slurm`
- `scripts/run_xenium_vz_rl_rl_vz_marker_dotplots.slurm`
- `scripts/run_xenium_vz_rl_spatial_01_merge.slurm`
- `scripts/run_xenium_vz_rl_spatial_02_integrate.slurm`
- `scripts/xenium_vz_rl_00_compare_unknown_annotations.R`
- `scripts/xenium_vz_rl_01_combine_labels.R`
- `scripts/xenium_vz_rl_01b_plot_spatial.R`
- `scripts/xenium_vz_rl_02_merge_samples.R`
- `scripts/xenium_vz_rl_03_process_and_plot.R`
- `scripts/xenium_vz_rl_03b_plot_cluster_counts.R`
- `scripts/xenium_vz_rl_plot_rl_vz_marker_dotplot.R`
- `scripts/xenium_vz_rl_spatial_01_merge.R`
- `scripts/xenium_vz_rl_spatial_02_integrate.R`
- `scripts/R/corrected_broad_labels.R`
- `scripts/R/nonspatial_merge_plots.R`
- `scripts/R/vz_rl_batch_merge.R`
- `scripts/R/vz_rl_spatial_report_helpers.R`
- `scripts/SPATIAL_FOV_MERGE_FIX_20261020.md`
- `scripts/VZ_RL_RESIDUAL_LABEL_MAPPING_20261018.md`
- `scripts/migrate_script_names.sh`
- `scripts/migrate_vz_rl_layout.py`
- `scripts/run_xenium_vz_rl_02_correct_broad_labels.slurm`
- `scripts/run_xenium_vz_rl_03_nonspatial_merge.slurm`
- `scripts/run_xenium_vz_rl_03_spatial_merge.slurm`
- `scripts/run_xenium_vz_rl_04_nonspatial_process.slurm`
- `scripts/run_xenium_vz_rl_04_spatial_integrate.slurm`
- `scripts/run_xenium_vz_rl_05_nonspatial_plots.slurm`
- `scripts/run_xenium_vz_rl_diagnostic_compare_unknown_annotations.slurm`
- `scripts/run_xenium_vz_rl_diagnostic_rl_vz_marker_dotplots.slurm`
- `scripts/run_xenium_vz_rl_reports.slurm`
- `scripts/test_nonspatial_heatmap_markers.R`
- `scripts/test_vz_rl_spatial_merge.R`
- `scripts/validate_xenium_vz_rl_02_correct_broad.R`
- `scripts/xenium_vz_rl_02_correct_broad_labels.R`
- `scripts/xenium_vz_rl_03_nonspatial_merge.R`
- `scripts/xenium_vz_rl_03_spatial_merge.R`
- `scripts/xenium_vz_rl_04_05_nonspatial_process_and_plot.R`
- `scripts/xenium_vz_rl_04_spatial_integrate.R`
- `scripts/xenium_vz_rl_diagnostic_compare_unknown_annotations.R`
- `scripts/xenium_vz_rl_diagnostic_rl_vz_marker_dotplot.R`
- `scripts/xenium_vz_rl_optional_cluster_counts.R`
- `scripts/xenium_vz_rl_optional_consensus_spatial.R`
- `scripts/xenium_vz_rl_reports.R`

### 7. Add regional identity and marker diagnostics

Group RL identity, selected UMAP and BG spatial diagnostics with CN/Purkinje marker checks and sex-marker expression tools.

- `scripts/R/rl_bg_spatial_diagnostics.R`
- `scripts/R/rl_umap_selected.R`
- `scripts/R/xenium_rl_identity_diagnostics.R`
- `scripts/SEX_MARKER_EXPRESSION.md`
- `scripts/run_xenium_diagnostic_cn_markers.slurm`
- `scripts/run_xenium_rl_06b_diagnose_identities.slurm`
- `scripts/run_xenium_rl_06c_compare_umap.slurm`
- `scripts/run_xenium_rl_06c_render_selected_umap.slurm`
- `scripts/run_xenium_rl_06d_bg_spatial_markers.slurm`
- `scripts/run_xenium_sex_marker_expression.slurm`
- `scripts/run_xenium_vz_diagnostic_purkinje_dotplot.slurm`
- `scripts/submit_xenium_rl_bg_spatial_markers.sh`
- `scripts/submit_xenium_sex_marker_expression.sh`
- `scripts/test_xenium_sex_marker_expression.R`
- `scripts/xenium_diagnostic_cn_markers.R`
- `scripts/xenium_rl_06b_diagnose_identities.R`
- `scripts/xenium_rl_06c_compare_umap.R`
- `scripts/xenium_rl_06d_bg_spatial_markers.R`
- `scripts/xenium_sex_marker_expression.R`
- `scripts/xenium_vz_diagnostic_purkinje_dotplot.R`

### 8. Add atlas coverage and QC reporting

Group atlas metadata templates, extraction/compilation and plotting drivers, submission wrappers, tests, and the coverage/QC guide.

- `config/atlas_anatomical_coverage.csv`
- `config/atlas_sample_metadata.csv`
- `config/atlas_segmentation_review.csv`
- `scripts/ATLAS_COVERAGE_QC.md`
- `scripts/R/atlas_qc.R`
- `scripts/run_xenium_atlas_qc.slurm`
- `scripts/submit_xenium_atlas_qc.sh`
- `scripts/test_xenium_atlas_qc.R`
- `scripts/test_xenium_atlas_qc_integration.R`
- `scripts/xenium_atlas_plot_qc.R`
- `scripts/xenium_atlas_qc.R`

### 9. Add reference similarity, MetaNeighbor, and expression summaries

Group original-reference IO, similarity plots, MetaNeighbor comparisons and tests, and the mean-CPM expression export.

- `scripts/Gene expression matrix.R`
- `scripts/R/metaneighbor_original_io.R`
- `scripts/R/metaneighbor_results.R`
- `scripts/R/reference_similarity_plots.R`
- `scripts/XENIUM_METANEIGHBOR.md`
- `scripts/XENIUM_REFERENCE_SIMILARITY.md`
- `scripts/run_gene_expression_matrix.slurm`
- `scripts/run_xenium_compare_metaneighbor.slurm`
- `scripts/run_xenium_compare_reference_similarity.slurm`
- `scripts/test_xenium_metaneighbor_engine.R`
- `scripts/xenium_compare_metaneighbor.R`
- `scripts/xenium_compare_reference_similarity.R`
- `scripts/xenium_redraw_reference_similarity.R`

### 10. Update downstream submission helpers and resource records

Group manifest-aware downstream submission/retry helpers and resource logging/history with their operating guides.

- `scripts/slurm_resource_history.psv`
- `scripts/CONTINUE_NEW_SAMPLES_20261015.md`
- `scripts/DOWNSTREAM_RESOURCE_UPDATES_20261017.md`
- `scripts/HARMONY_AUDIT_RETRY_20261016.md`
- `scripts/MERGED_OUTPUTS_20261015.md`
- `scripts/R/downstream_resource_logging.R`
- `scripts/REBUILD_REGIONS_20261015.md`
- `scripts/audit_xenium_merged_outputs.R`
- `scripts/finish_xenium_new_samples_20261015.sh`
- `scripts/rebuild_xenium_regions_20261015.sh`
- `scripts/submit_xenium_downstream_array.sh`

### 11. Document current workflow and reference refresh orchestration

Group the top-level workflow guide and reference-to-merge orchestration instructions. Whole-file changes may describe several preceding commits.

- `scripts/README.md`
- `scripts/UPDATED_REFERENCES_TO_MERGES.md`
- `scripts/submit_updated_references_to_merges.sh`

### 12. Record existing R dependency lockfile changes

Checkpoint the lockfile edits already present in the working tree separately from analysis code. No dependency installation or lockfile regeneration is performed.

- `renv.lock`

## Deliberately excluded

- `config/backups/` — Backup directory; contents not reviewed.
- `plot_backups/` — Generated plot backups.
- `reviewed_unknown_qc_APPROVED.csv` — Root-level review copy; authoritative config/reviewed_unknown_qc.csv is included.
- `scripts/._README.md` — macOS metadata.
- `scripts/color_palette_before_vz_marker_prune_20261020.R` — Palette backup.
- `scripts/color_palette_vz_markers_pending.R` — Pending palette alternative.
- `scripts/legacy_vz_rl_names_20261019/` — Historical copies; active renames are included.
- `scripts/reviews/` — Directory contents were not shown in the pasted status; review and add individual approved files separately.

The local reviews directory contains `Science_res2_reviewed_labels_20261022.csv`, but the remote status only lists the directory. If that is the approved source table for the mapping, review it and add that exact path to batch 2 before running the helper. Do not add the whole directory without checking its contents.

No R or production launchers were edited by this task. No analysis validation is claimed. Batch 1 contains scientific configuration/review decisions; committing them records the existing changes without approving new settings. Batch 12 records existing environment changes separately. Review its diff before committing; do not regenerate renv.lock merely for this checkpoint.

Files changed on Cheaha after the pasted status are deliberately not auto-added. They will remain visible in the final status.
