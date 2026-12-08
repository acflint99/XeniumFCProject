#!/bin/bash
# Read-only, sample-aware Purkinje subcluster validation.
#SBATCH --job-name=Xen_VZ_PC_Validate
#SBATCH --output=/home/acflint/R/Projects/XeniumFCProject/logs/Xen_VZ_PC_Validate_%j.out
#SBATCH --error=/home/acflint/R/Projects/XeniumFCProject/logs/Xen_VZ_PC_Validate_%j.err
#SBATCH --time=08:00:00
#SBATCH --cpus-per-task=1
#SBATCH --mem=128G
#SBATCH --partition=short
#SBATCH --constraint=intel
#SBATCH --mail-user=acflint@uab.edu
#SBATCH --mail-type=END,FAIL,INVALID_DEPEND

set -euo pipefail
module purge
module load rc-base
module load R/4.4.1-foss-2023b
cd /home/acflint/R/Projects/XeniumFCProject || exit 1
export OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1

driver_options=()
if [[ "${VZ_PURKINJE_VALIDATION_OVERWRITE:-false}" == "true" ]]; then
  driver_options+=(--overwrite)
fi
Rscript --max-ppsize=500000 scripts/xenium_vz_10_purkinje_subcluster_validation.R --dry-run
Rscript --max-ppsize=500000 scripts/xenium_vz_10_purkinje_subcluster_validation.R "${driver_options[@]}"
