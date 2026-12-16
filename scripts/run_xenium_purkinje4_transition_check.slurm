#!/bin/bash
# Read-only check of a protected VZ Purkinjes-4 label revision.
#SBATCH --job-name=Xen_VZ_P4_Check
#SBATCH --output=/home/acflint/R/Projects/XeniumFCProject/logs/Xen_VZ_P4_Check_%j.out
#SBATCH --error=/home/acflint/R/Projects/XeniumFCProject/logs/Xen_VZ_P4_Check_%j.err
#SBATCH --time=02:00:00
#SBATCH --cpus-per-task=1
#SBATCH --mem=256G
#SBATCH --partition=express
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
revision="${VZ_SUBCLUSTER_LABEL_REVISION:-purkinje4_20261216}"
Rscript --max-ppsize=500000 scripts/validate_xenium_purkinje4_transition.R "--revision=${revision}" --dry-run
Rscript --max-ppsize=500000 scripts/validate_xenium_purkinje4_transition.R "--revision=${revision}"
