#!/bin/bash
#SBATCH --job-name=Xen_Combine
#SBATCH --output=/home/acflint/R/Projects/XeniumFCProject/logs/Xen_Combine_%j.out
#SBATCH --error=/home/acflint/R/Projects/XeniumFCProject/logs/Xen_Combine_%j.err
#SBATCH --time=24:00:00
#SBATCH --cpus-per-task=1
#SBATCH --mem=128G
#SBATCH --partition=medium
#SBATCH --constraint=intel
#SBATCH --mail-user=acflint@uab.edu
#SBATCH --mail-type=END,FAIL,INVALID_DEPEND

module purge
module load rc-base
module load R/4.4.1-foss-2023b
cd /home/acflint/R/Projects/XeniumFCProject || exit 1

driver_options=("--analysis-id=without_ecn")
if [[ "${COMBINE_OVERWRITE:-false}" == "true" ]]; then
  driver_options+=(--overwrite)
fi

# Check all three mapping manifests after the dependent VZ mapping job ends.
Rscript --max-ppsize=500000 scripts/validate_xenium_regional_mapping.R VZ RL RESIDUAL --analysis-id=without_ecn || exit 2
combine_preflight="$(Rscript --max-ppsize=500000 \
  scripts/xenium_vz_rl_01_combine_labels.R --analysis-id=without_ecn --dry-run 2>&1)" || {
  printf '%s\n' "${combine_preflight}" >&2
  exit 2
}
printf '%s\n' "${combine_preflight}"
if [[ "${combine_preflight}" != *"DRY-RUN PASS"* ]]; then
  echo "Combined-label input preflight failed; no analysis outputs were written." >&2
  exit 2
fi
Rscript --max-ppsize=500000 scripts/xenium_vz_rl_01_combine_labels.R "${driver_options[@]}"
