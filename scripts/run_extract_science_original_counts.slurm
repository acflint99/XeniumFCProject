#!/bin/bash
#SBATCH --job-name=Science_CountExtract
#SBATCH --output=/home/acflint/R/Projects/XeniumFCProject/logs/%x_%j.out
#SBATCH --error=/home/acflint/R/Projects/XeniumFCProject/logs/%x_%j.err
#SBATCH --time=12:00:00
#SBATCH --cpus-per-task=1
#SBATCH --mem=16G
#SBATCH --partition=short
#SBATCH --constraint=intel
#SBATCH --mail-user=acflint@uab.edu
#SBATCH --mail-type=END,FAIL,INVALID_DEPEND

# Expected 6-8 hours excluding queue time, based on the prior original source read.
set -euo pipefail
module purge
module load rc-base
module load R/4.4.1-foss-2023b
cd /home/acflint/R/Projects/XeniumFCProject
export LC_ALL=C RENV_CONFIG_SANDBOX_ENABLED=FALSE RENV_CONFIG_NAMESPACES_CHECK=FALSE RENV_CONFIG_SYNCHRONIZED_CHECK=FALSE
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1

out="${SCIENCE_COUNT_EXTRACT_OUT:-outputs/references/ScienceBraunFC/original_cerebellum_9to15_counts}"
Rscript --max-ppsize=500000 scripts/extract_science_original_counts.R "--out=$out" --dry-run
/usr/bin/time -v Rscript --max-ppsize=500000 scripts/extract_science_original_counts.R "--out=$out"
