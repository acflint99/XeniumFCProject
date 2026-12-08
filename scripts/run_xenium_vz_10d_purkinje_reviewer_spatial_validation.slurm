#!/bin/bash
# Read-only, age-spanning spatial validation report for VZ Purkinje subclusters.
#SBATCH --job-name=Xen_VZ_PC_Review
#SBATCH --output=/home/acflint/R/Projects/XeniumFCProject/logs/Xen_VZ_PC_Review_%j.out
#SBATCH --error=/home/acflint/R/Projects/XeniumFCProject/logs/Xen_VZ_PC_Review_%j.err
#SBATCH --time=06:00:00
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
Rscript --max-ppsize=500000 scripts/xenium_vz_10d_purkinje_reviewer_spatial_validation.R --dry-run
if [[ "${VZ_PURKINJE_REVIEWER_SPATIAL_OVERWRITE:-false}" == "true" ]]; then
  Rscript --max-ppsize=500000 scripts/xenium_vz_10d_purkinje_reviewer_spatial_validation.R --overwrite
else
  Rscript --max-ppsize=500000 scripts/xenium_vz_10d_purkinje_reviewer_spatial_validation.R
fi
