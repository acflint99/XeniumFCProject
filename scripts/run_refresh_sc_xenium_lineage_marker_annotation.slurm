#!/bin/bash
# Safely refresh one existing marker-annotation branch and its complete plot set.
# Expected runtime: 5-15 min/task; 5-15 min wall-clock for a single task.
#SBATCH --job-name=SC_LineageMarkerRefresh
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
module purge; module load rc-base; module load R/4.4.1-foss-2023b
cd /home/acflint/R/Projects/XeniumFCProject || exit 1
export RENV_CONFIG_SANDBOX_ENABLED=FALSE RENV_CONFIG_NAMESPACES_CHECK=FALSE RENV_CONFIG_SYNCHRONIZED_CHECK=FALSE
export OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK}" MKL_NUM_THREADS="${SLURM_CPUS_PER_TASK}" OPENBLAS_NUM_THREADS="${SLURM_CPUS_PER_TASK}"
case "${SLURM_ARRAY_TASK_ID:-}" in
  1) lineage=VZ_PURKINJE; resolution=0.8 ;;
  2) lineage=VZ_GLIA_PROGENITOR; resolution=0.8 ;;
  3) lineage=VZ_GABA; resolution=0.8 ;;
  4) lineage=RL_GC_RL; resolution=0.4 ;;
  5) lineage=RL_UBC; resolution=0.4 ;;
  *) echo "Expected array task 1-5." >&2; exit 2 ;;
esac
Rscript --max-ppsize=500000 scripts/apply_sc_xenium_lineage_marker_annotations.R --lineage="${lineage}" --resolution="${resolution}" --overwrite --dry-run
Rscript --max-ppsize=500000 scripts/apply_sc_xenium_lineage_marker_annotations.R --lineage="${lineage}" --resolution="${resolution}" --overwrite
Rscript --max-ppsize=500000 scripts/plot_sc_xenium_lineage_marker_annotations.R --lineage="${lineage}" --resolution="${resolution}" --overwrite --dry-run
Rscript --max-ppsize=500000 scripts/plot_sc_xenium_lineage_marker_annotations.R --lineage="${lineage}" --resolution="${resolution}" --overwrite
