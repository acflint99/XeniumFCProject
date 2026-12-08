#!/bin/bash
# Read-only diagnostics for regional Xenium-to-single-cell transfer. VZ/RL are
# independent and run concurrently after their final consensus objects exist.
# Expected runtime: 15-60 min/task, approximately 15-60 min wall-clock.

#SBATCH --job-name=SC_RegXenDiag
#SBATCH --array=1-2%2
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
  1) region=VZ ;;
  2) region=RL ;;
  *) echo "Expected array task 1 (VZ) or 2 (RL)." >&2; exit 2 ;;
esac
Rscript --max-ppsize=500000 scripts/diagnose_sc_xenium_regional_transfer.R --region="${region}" --dry-run
Rscript --max-ppsize=500000 scripts/diagnose_sc_xenium_regional_transfer.R --region="${region}"
