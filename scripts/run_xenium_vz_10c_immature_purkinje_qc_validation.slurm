#!/bin/bash
# Read-only QC and coexpression validation for the Immature Purkinje group.
#SBATCH --job-name=Xen_VZ_PC_ImmQC
#SBATCH --output=/home/acflint/R/Projects/XeniumFCProject/logs/Xen_VZ_PC_ImmQC_%j.out
#SBATCH --error=/home/acflint/R/Projects/XeniumFCProject/logs/Xen_VZ_PC_ImmQC_%j.err
#SBATCH --time=04:00:00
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
Rscript --max-ppsize=500000 scripts/xenium_vz_10c_immature_purkinje_qc_validation.R --dry-run
if [[ "${VZ_IMMATURE_PURKINJE_QC_OVERWRITE:-false}" == "true" ]]; then
  Rscript --max-ppsize=500000 scripts/xenium_vz_10c_immature_purkinje_qc_validation.R --overwrite
else
  Rscript --max-ppsize=500000 scripts/xenium_vz_10c_immature_purkinje_qc_validation.R
fi
