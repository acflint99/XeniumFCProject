#!/bin/bash
#SBATCH --mail-type=FAIL,INVALID_DEPEND
#SBATCH --mail-user=acflint@uab.edu
# Submit all 25 biological samples from slides containing one sample. At most
# three heavy Xenium jobs run concurrently to limit memory and filesystem load.

#SBATCH --job-name=Xen_single_preprocess
#SBATCH --array=1-25%4
#SBATCH --output=/home/acflint/R/Projects/XeniumFCProject/logs/single_preprocess_%A_%a.out
#SBATCH --error=/home/acflint/R/Projects/XeniumFCProject/logs/single_preprocess_%A_%a.err
#SBATCH --time=12:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=200G
#SBATCH --partition=medium
#SBATCH --constraint=intel
#SBATCH --export=ALL

module purge
module load rc-base
module load R/4.4.1-foss-2023b

cd /home/acflint/R/Projects/XeniumFCProject || exit 1

export RENV_CONFIG_SANDBOX_ENABLED=FALSE
export RENV_CONFIG_NAMESPACES_CHECK=FALSE
export RENV_CONFIG_SYNCHRONIZED_CHECK=FALSE
export OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK}"
export MKL_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1

driver_options=()
preflight_options=(--dry-run)
if [[ "${SINGLE_PREPROCESS_FROM_CROPPED:-false}" == "true" ]]; then
  driver_options+=(--from-cropped)
  preflight_options+=(--from-cropped)
fi
if [[ "${SINGLE_PREPROCESS_OVERWRITE:-false}" == "true" ]]; then
  driver_options+=(--overwrite)
fi

# Large Xenium segmentation imports can exhaust R's default protection stack.
# Match the startup safeguard used by production annotation launchers.
Rscript --max-ppsize=500000 scripts/xenium_preprocess_single_slides.R \
  "${preflight_options[@]}" "${SLURM_ARRAY_TASK_ID}" || exit 2

Rscript --max-ppsize=500000 scripts/xenium_preprocess_single_slides.R \
  "${driver_options[@]}" "${SLURM_ARRAY_TASK_ID}"
