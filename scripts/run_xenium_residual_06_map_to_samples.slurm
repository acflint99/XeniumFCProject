#!/bin/bash
#SBATCH --job-name=Xen_residual_map
#SBATCH --output=/home/acflint/R/Projects/XeniumFCProject/logs/%x_%j.out
#SBATCH --error=/home/acflint/R/Projects/XeniumFCProject/logs/%x_%j.err
#SBATCH --time=04:00:00
#SBATCH --cpus-per-task=1
#SBATCH --mem=128G
#SBATCH --partition=short
#SBATCH --account=acflint
#SBATCH --qos=normal
#SBATCH --constraint=intel
#SBATCH --mail-user=acflint@uab.edu
#SBATCH --mail-type=END,FAIL,INVALID_DEPEND

module purge
module load rc-base
module load R/4.4.1-foss-2023b
cd /home/acflint/R/Projects/XeniumFCProject || exit 1

export RENV_CONFIG_SANDBOX_ENABLED=FALSE
export OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1

driver_options=()
if [[ "${RESIDUAL_MAPPING_OVERWRITE:-false}" == "true" ]]; then
  driver_options+=(--overwrite)
fi
if [[ "${RESIDUAL_MAPPING_ALLOW_STAGE1_TIMESTAMP_REFRESH:-false}" == "true" ]]; then
  driver_options+=(--allow-stage1-timestamp-refresh)
fi
if [[ "${RESIDUAL_MAPPING_ALLOW_STAGE1_REVIEWED_INPUT_REFRESH:-false}" == "true" ]]; then
  driver_options+=(--allow-stage1-reviewed-input-refresh)
fi
dry_run_options=(--dry-run)
if [[ "${RESIDUAL_MAPPING_ALLOW_STAGE1_TIMESTAMP_REFRESH:-false}" == "true" ]]; then
  dry_run_options+=(--allow-stage1-timestamp-refresh)
fi
if [[ "${RESIDUAL_MAPPING_ALLOW_STAGE1_REVIEWED_INPUT_REFRESH:-false}" == "true" ]]; then
  dry_run_options+=(--allow-stage1-reviewed-input-refresh)
fi
Rscript --max-ppsize=500000 scripts/xenium_residual_06_map_to_samples.R "${dry_run_options[@]}" || exit 2
Rscript --max-ppsize=500000 scripts/xenium_residual_06_map_to_samples.R "${driver_options[@]}"
