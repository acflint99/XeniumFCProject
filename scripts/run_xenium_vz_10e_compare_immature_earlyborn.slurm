#!/bin/bash
#SBATCH --job-name=Xen_VZ_PC_Pair
#SBATCH --output=/home/acflint/R/Projects/XeniumFCProject/logs/Xen_VZ_PC_Pair_%j.out
#SBATCH --error=/home/acflint/R/Projects/XeniumFCProject/logs/Xen_VZ_PC_Pair_%j.err
#SBATCH --time=02:00:00
#SBATCH --cpus-per-task=1
#SBATCH --mem=128G
#SBATCH --partition=express
#SBATCH --constraint=intel
#SBATCH --mail-user=acflint@uab.edu
#SBATCH --mail-type=END,FAIL

set -euo pipefail
module purge
module load rc-base
module load R/4.4.1-foss-2023b
cd /home/acflint/R/Projects/XeniumFCProject
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
Rscript --max-ppsize=500000 scripts/xenium_vz_10e_compare_immature_earlyborn.R --dry-run
Rscript --max-ppsize=500000 scripts/xenium_vz_10e_compare_immature_earlyborn.R
