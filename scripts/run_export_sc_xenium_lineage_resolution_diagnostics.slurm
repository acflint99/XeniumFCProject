#!/bin/bash
# Read-only stability exports for five completed lineage refinements.
# Expected runtime: 15-45 min/task; 15-90 min wall-clock at concurrency four.

#SBATCH --job-name=SC_LineageResDiag
#SBATCH --array=1-5%4
#SBATCH --output=/home/acflint/R/Projects/XeniumFCProject/logs/%x_%A_%a.out
#SBATCH --error=/home/acflint/R/Projects/XeniumFCProject/logs/%x_%A_%a.err
#SBATCH --time=02:00:00
#SBATCH --cpus-per-task=2
#SBATCH --mem=128G
#SBATCH --partition=express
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
Rscript --max-ppsize=500000 scripts/export_sc_xenium_lineage_resolution_diagnostics.R --lineage="${lineage}" --dry-run
Rscript --max-ppsize=500000 scripts/export_sc_xenium_lineage_resolution_diagnostics.R --lineage="${lineage}"
