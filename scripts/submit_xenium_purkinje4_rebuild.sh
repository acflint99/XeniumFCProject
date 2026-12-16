#!/usr/bin/env bash
# Submit the approved Purkinjes-4 production rebuild once, after archiving the
# prior Stage-6 production files. Every dependent job requires its parent to
# finish successfully. This script submits jobs; it does not run R on login.
set -euo pipefail

cd /home/acflint/R/Projects/XeniumFCProject
archive=outputs/xenium/vz/06_subclusters/revisions/pre_purkinje4_production_20261216
production=outputs/xenium/vz/06_subclusters
reference_out=outputs/xenium/reference_comparison/reference_similarity_purkinje4_20261216
sc_out=outputs/xenium/sc/sc_spearman_purkinje4_20261216
sc_input=/data/project/zluo_lab/02_seurat_harmony_res2.5_dims50.rds
receipt=logs/Xen_P4_rebuild_submissions_20261216.tsv

[[ -s "$archive/rds/Xenium_VZ_subclusters.rds" ]] || { echo 'Missing archived Stage-6 RDS' >&2; exit 1; }
[[ ! -e "$production/rds/Xenium_VZ_subclusters.rds" ]] || { echo 'Production Stage-6 RDS already exists; stop to avoid duplicate submission' >&2; exit 1; }
[[ ! -e "$reference_out" && ! -e "$sc_out" ]] || { echo 'A comparison output directory already exists' >&2; exit 1; }
[[ ! -e "$receipt" ]] || { echo "Submission receipt already exists: $receipt" >&2; exit 1; }
[[ -s "$sc_input" ]] || { echo "Missing scRNA-seq source: $sc_input" >&2; exit 1; }
grep -q '"22" = "Purkinjes 4"' scripts/xenium_vz_06_annotate_subclusters.R
grep -q '"Purkinjes 4" = "Purkinje"' scripts/R/corrected_broad_labels.R
for script in scripts/color_palette.R scripts/validate_xenium_regional_mapping.R \
  scripts/R/dotplot_helpers.R scripts/R/sc_xenium_lineage_contracts.R \
  scripts/xenium_vz_09a_plot_counts.R scripts/xenium_vz_10_purkinje_subcluster_validation.R \
  scripts/xenium_vz_10d_purkinje_reviewer_spatial_validation.R \
  scripts/xenium_vz_diagnostic_purkinje_dotplot.R \
  scripts/xenium_vz_diagnostic_specific_markers_dotplot.R; do
  grep -q 'Purkinjes 4' "$script" || { echo "Missing Purkinjes 4 update: $script" >&2; exit 1; }
done
grep -q 'purkinje_report_colors <- vz_palette' scripts/xenium_vz_purkinje_plot_sample.R

sample_count=$(Rscript --max-ppsize=500000 scripts/xenium_vz_08_plot_samples.R --list | awk -F '\t' 'NF == 2 && $1 ~ /^[0-9]+$/ {n++} END {print n+0}')
gene_count=$(Rscript --max-ppsize=500000 scripts/xenium_vz_09d_purkinje_expression_contact_sheets.R --list | awk -F '\t' 'NF == 2 && $1 ~ /^[0-9]+$/ {n++} END {print n+0}')
[[ "$sample_count" -eq 41 && "$gene_count" -eq 26 ]] || {
  echo "Array bounds disagree with manifests: samples=$sample_count genes=$gene_count" >&2
  exit 1
}
Rscript --max-ppsize=500000 scripts/xenium_vz_06_annotate_subclusters.R \
  --apply-reviewed-labels --resolution=1 --dry-run

# These environment variables would redirect production processing to an old
# isolated run. The approved rebuild uses the standard project destinations.
unset COMBINED_MERGE_INPUT_DIR COMBINED_NONSPATIAL_OUTPUT_DIR COMBINED_PLOT_OUTPUT_DIR
unset REFERENCE_SIMILARITY_QUERY REFERENCE_SIMILARITY_LEGACY_QUERY_LABELS
unset REFERENCE_SIMILARITY_UBC_BY_BRANCH REFERENCE_SIMILARITY_PURKINJE_BY_BRANCH
printf 'stage\tjob_id\n' > "$receipt"
submit() {
  local stage=$1; shift
  local id
  id=$(sbatch --parsable "$@") || return 1
  printf '%s\t%s\n' "$stage" "$id" >> "$receipt"
  printf '%s: %s\n' "$stage" "$id" >&2
  printf '%s' "$id"
}

# Core labels. Stage 6 has no overwrite switch because all 14 old production
# outputs were moved to the reviewed archive before this submitter is run.
stage6=$(submit vz_stage6 --export=ALL,VZ_SUBCLUSTER_MODE=apply,VZ_SUBCLUSTER_RESOLUTION=1.0 \
  scripts/run_xenium_vz_06_annotate_subclusters.slurm)
stage7=$(submit vz_stage7 --dependency="afterok:$stage6" --export=ALL,VZ_MAPPING_OVERWRITE=true \
  scripts/run_xenium_vz_07_map_to_samples.slurm)
combined=$(submit combined_labels --dependency="afterok:$stage7" --export=ALL,COMBINE_OVERWRITE=true \
  scripts/run_xenium_vz_rl_01_combine_labels.slurm)
broad=$(submit corrected_broad --dependency="afterok:$combined" --export=ALL,CORRECTED_BROAD_OVERWRITE=true \
  scripts/run_xenium_vz_rl_02_correct_broad_labels.slurm)
nonspatial_merge=$(submit nonspatial_merge --dependency="afterok:$broad" --export=ALL,CLEAN_MERGE_OVERWRITE=true \
  scripts/run_xenium_vz_rl_03_nonspatial_merge.slurm)
spatial_merge=$(submit spatial_merge --dependency="afterok:$broad" --export=ALL,SPATIAL_MERGE_OVERWRITE=true \
  scripts/run_xenium_vz_rl_03_spatial_merge.slurm)
nonspatial_process=$(submit nonspatial_process --dependency="afterok:$nonspatial_merge" --export=ALL,COMBINED_PROCESS_OVERWRITE=true \
  scripts/run_xenium_vz_rl_04_nonspatial_process.slurm)
submit nonspatial_plots --dependency="afterok:$nonspatial_process" --export=ALL,COMBINED_PLOTS_OVERWRITE=true \
  scripts/run_xenium_vz_rl_05_nonspatial_plots.slurm >/dev/null
submit spatial_integrate --dependency="afterok:$spatial_merge" --export=ALL,SPATIAL_PROCESS_OVERWRITE=true \
  scripts/run_xenium_vz_rl_04_spatial_integrate.slurm >/dev/null

# Comparisons read the corrected nonspatial merge; existing historical
# comparison directories are retained and these runs use fresh destinations.
submit reference_similarity --dependency="afterok:$nonspatial_merge" \
  --export="ALL,REFERENCE_SIMILARITY_OUT=$reference_out" \
  scripts/run_xenium_compare_reference_similarity.slurm >/dev/null
submit scrna_spearman --dependency="afterok:$nonspatial_merge" \
  scripts/run_xenium_compare_sc_subcluster_spearman.slurm \
  "--sc=$sc_input" "--out=$sc_out" >/dev/null

# VZ label-dependent summaries, dots, and sample-aware identity checks.
submit vz_counts --dependency="afterok:$stage6" --export=ALL,VZ_COUNT_PLOTS_OVERWRITE=true \
  scripts/run_xenium_vz_09a_plot_counts.slurm >/dev/null
submit purkinje_reference_dotplot --dependency="afterok:$stage6" --export=ALL,PURKINJE_DOTPLOT_OVERWRITE=true \
  scripts/run_xenium_vz_diagnostic_purkinje_dotplot.slurm >/dev/null
submit purkinje_specific_dotplot --dependency="afterok:$stage6" --export=ALL,VZ_SPECIFIC_DOTPLOT_OVERWRITE=true \
  scripts/run_xenium_vz_diagnostic_specific_markers_dotplot.slurm >/dev/null
submit purkinje_validation --dependency="afterok:$stage7" --export=ALL,VZ_PURKINJE_VALIDATION_OVERWRITE=true \
  scripts/run_xenium_vz_10_purkinje_subcluster_validation.slurm >/dev/null
submit purkinje_guardrails --dependency="afterok:$stage7" --export=ALL,VZ_PURKINJE_GUARDRAIL_OVERWRITE=true \
  scripts/run_xenium_vz_10b_purkinje_identity_guardrails.slurm >/dev/null
submit immature_purkinje_qc --dependency="afterok:$stage7" --export=ALL,VZ_IMMATURE_PURKINJE_QC_OVERWRITE=true \
  scripts/run_xenium_vz_10c_immature_purkinje_qc_validation.slurm >/dev/null
submit purkinje_spatial_review --dependency="afterok:$stage7" --export=ALL,VZ_PURKINJE_REVIEWER_SPATIAL_OVERWRITE=true \
  scripts/run_xenium_vz_10d_purkinje_reviewer_spatial_validation.slurm >/dev/null

# Per-sample reports and their all-sample PDF merges. Existing plots are
# explicitly replaced under the user's authorization.
vz_reports=$(submit vz_sample_reports --dependency="afterok:$stage7" --export=ALL,VZ_PLOTS_OVERWRITE=true \
  scripts/run_xenium_vz_08_plot_samples.slurm)
submit vz_report_combine --dependency="afterok:$vz_reports" --array=1 \
  --export=ALL,VZ_PLOTS_MODE=combine,VZ_PLOTS_OVERWRITE=true \
  scripts/run_xenium_vz_08_plot_samples.slurm >/dev/null
pc_reports=$(submit purkinje_sample_reports --dependency="afterok:$stage7" --export=ALL,VZ_PURKINJE_PLOTS_OVERWRITE=true \
  scripts/run_xenium_vz_09b_purkinje_reports.slurm)
submit purkinje_report_combine --dependency="afterok:$pc_reports" --array=1 \
  --export=ALL,VZ_PURKINJE_PLOTS_MODE=combine,VZ_PURKINJE_PLOTS_OVERWRITE=true \
  scripts/run_xenium_vz_09b_purkinje_reports.slurm >/dev/null

# The 26-marker expression atlas and contact sheets are label-dependent,
# but are the longest plotting branch (roughly 10–26 h for contact sheets).
scale_limits=$(submit purkinje_expression_limits --dependency="afterok:$stage7" --array=1 \
  --export=ALL,VZ_PURKINJE_EXPRESSION_MODE=build-scale-limits,VZ_PURKINJE_EXPRESSION_OVERWRITE=true \
  scripts/run_xenium_vz_09c_purkinje_expression_spatial.slurm)
expression_samples=$(submit purkinje_expression_samples --dependency="afterok:$scale_limits" \
  --export=ALL,VZ_PURKINJE_EXPRESSION_OVERWRITE=true \
  scripts/run_xenium_vz_09c_purkinje_expression_spatial.slurm)
expression_merge=$(submit purkinje_expression_combine --dependency="afterok:$expression_samples" --array=1 \
  --export=ALL,VZ_PURKINJE_EXPRESSION_MODE=combine,VZ_PURKINJE_EXPRESSION_OVERWRITE=true \
  scripts/run_xenium_vz_09c_purkinje_expression_spatial.slurm)
contact_sheets=$(submit purkinje_contact_sheets --dependency="afterok:$expression_merge" \
  --export=ALL,VZ_PURKINJE_CONTACT_SHEETS_OVERWRITE=true \
  scripts/run_xenium_vz_09d_purkinje_expression_contact_sheets.slurm)
submit purkinje_contact_sheet_combine --dependency="afterok:$contact_sheets" --array=1 \
  --export=ALL,VZ_PURKINJE_CONTACT_SHEETS_MODE=combine,VZ_PURKINJE_CONTACT_SHEETS_OVERWRITE=true \
  scripts/run_xenium_vz_09d_purkinje_expression_contact_sheets.slurm >/dev/null

echo "Submitted rebuild; job IDs saved to $receipt"
