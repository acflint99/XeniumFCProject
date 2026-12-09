#!/bin/bash
# Read-only audit package for final Xenium-informed single-cell labels.
# Expected runtime: 35-90 min/task; 1.5-3 hours wall-clock at concurrency two.
# This is based on prior VZ/RL transfer peaks (93-132 GB); the large regional
# Xenium reference must be loaded once per task to calculate its markers.
#SBATCH --job-name=SC_FinalLabelReview
#SBATCH --array=1-5%2
#SBATCH --output=/home/acflint/R/Projects/XeniumFCProject/logs/%x_%A_%a.out
#SBATCH --error=/home/acflint/R/Projects/XeniumFCProject/logs/%x_%A_%a.err
#SBATCH --time=08:00:00
#SBATCH --cpus-per-task=2
#SBATCH --mem=256G
#SBATCH --partition=short
#SBATCH --constraint=intel
#SBATCH --mail-user=acflint@uab.edu
#SBATCH --mail-type=END,FAIL,INVALID_DEPEND

set -euo pipefail
module purge
module load rc-base
module load R/4.4.1-foss-2023b
cd /home/acflint/R/Projects/XeniumFCProject || exit 1
export RENV_CONFIG_SANDBOX_ENABLED=FALSE
export RENV_CONFIG_NAMESPACES_CHECK=FALSE
export RENV_CONFIG_SYNCHRONIZED_CHECK=FALSE
export OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK}"
export MKL_NUM_THREADS="${SLURM_CPUS_PER_TASK}"
export OPENBLAS_NUM_THREADS="${SLURM_CPUS_PER_TASK}"

case "${SLURM_ARRAY_TASK_ID:-}" in
  1) lineage=VZ_PURKINJE ;;
  2) lineage=VZ_GLIA_PROGENITOR ;;
  3) lineage=VZ_GABA ;;
  4) lineage=RL_GC_RL ;;
  5) lineage=RL_UBC ;;
  *) echo "Expected array task 1-5." >&2; exit 2 ;;
esac

Rscript --max-ppsize=500000 scripts/export_sc_xenium_final_label_review.R --lineage="${lineage}" --dry-run
Rscript --max-ppsize=500000 scripts/export_sc_xenium_final_label_review.R --lineage="${lineage}"
