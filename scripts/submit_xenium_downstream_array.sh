#!/bin/bash
# Submit manifest-derived downstream arrays.  Each report driver now creates
# its protected combined PDF itself once all manifest-defined sample PDFs exist.
# Expected preflight runtime: under one minute per selected report; no RDS
# objects are loaded by the list or dry-run checks.
set -euo pipefail
if [[ $# -lt 1 || $# -gt 2 ]]; then
  echo "Usage: bash scripts/submit_xenium_downstream_array.sh {vz-plots|rl-plots|residual-plots|vz-purkinje-reports|residual-subset} [--dry-run]" >&2
  exit 2
fi
stage="$1"
if [[ $# -eq 2 && "$2" != "--dry-run" ]]; then
  echo "The only optional argument is --dry-run." >&2
  exit 2
fi
case "${stage}" in
  vz-plots)
    driver=xenium_vz_08_plot_samples
    launcher=run_xenium_vz_08_plot_samples.slurm
    overwrite_variable=VZ_PLOTS_OVERWRITE
    ;;
  rl-plots)
    driver=xenium_rl_08_plot_samples
    launcher=run_xenium_rl_08_plot_samples.slurm
    overwrite_variable=RL_PLOTS_OVERWRITE
    ;;
  residual-plots)
    driver=xenium_residual_07_plot_samples
    launcher=run_xenium_residual_07_plot_samples.slurm
    overwrite_variable=RESIDUAL_PLOTS_OVERWRITE
    ;;
  vz-purkinje-reports)
    driver=xenium_vz_09_purkinje_reports
    launcher=run_xenium_vz_09b_purkinje_reports.slurm
    overwrite_variable=VZ_PURKINJE_PLOTS_OVERWRITE
    ;;
  residual-subset)
    driver=xenium_residual_01_subset_samples
    launcher=run_xenium_residual_01_subset_samples.slurm
    ;;
  *) echo "Unknown stage: ${stage}" >&2; exit 2 ;;
esac
script_dir="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
cd -- "${script_dir}/.."
task_map="$(Rscript --max-ppsize=500000 "scripts/${driver}.R" --list)"
# Startup notices are allowed; numbered TSV rows must be contiguous and nonempty.
task_count="$(printf '%s\n' "${task_map}" | awk -F '\t' '
  $1 ~ /^[0-9]+$/ {
    count++
    if ($1 != count || NF != 2 || $2 == "" || seen[$2]++) bad=1
  }
  END {if (!count || bad) exit 2; print count}
')"
printf '%s\n' "${task_map}"
Rscript --max-ppsize=500000 "scripts/${driver}.R" --dry-run 1

if [[ "${stage}" == residual-subset ]]; then
  submission=(sbatch "--array=1-${task_count}%3" "scripts/${launcher}")
  printf 'Submission: '
  printf '%q ' "${submission[@]}"
  printf '\n'
  [[ "${2:-}" == --dry-run ]] || "${submission[@]}"
  exit 0
fi

sample_submission=(sbatch "--array=1-${task_count}%3" "scripts/${launcher}")
if [[ "${!overwrite_variable:-false}" == true ]]; then
  sample_submission=(sbatch "--array=1-${task_count}%3" \
    "--export=ALL,${overwrite_variable}=true" "scripts/${launcher}")
fi
printf 'Submission: '
printf '%q ' "${sample_submission[@]}"
printf '\nEach completed task checks the manifest-wide PDF set and automatically creates the protected merged PDF when complete.\n'
if [[ "${2:-}" == --dry-run ]]; then
  echo "DRY-RUN complete; no jobs submitted or outputs changed."
  exit 0
fi
"${sample_submission[@]}"
