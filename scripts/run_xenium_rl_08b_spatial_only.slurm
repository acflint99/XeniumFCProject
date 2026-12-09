#!/bin/bash
#SBATCH --job-name=Xen_RL_SpatialOnly
#SBATCH --output=/home/acflint/R/Projects/XeniumFCProject/logs/Xen_RL_SpatialOnly_%A_%a.out
#SBATCH --error=/home/acflint/R/Projects/XeniumFCProject/logs/Xen_RL_SpatialOnly_%A_%a.err
#SBATCH --time=02:00:00
#SBATCH --cpus-per-task=1
#SBATCH --mem=64G
#SBATCH --partition=express
#SBATCH --constraint=intel
#SBATCH --mail-user=acflint@uab.edu
#SBATCH --mail-type=END,FAIL,INVALID_DEPEND

set -e
module purge
module load rc-base
module load R/4.4.1-foss-2023b
cd /home/acflint/R/Projects/XeniumFCProject

case "${1:-samples}" in
  samples)
    Rscript --max-ppsize=500000 scripts/xenium_rl_08b_spatial_only.R "${SLURM_ARRAY_TASK_ID:?Submit with manifest-defined --array bounds}"
    ;;
  combine)
    Rscript --max-ppsize=500000 scripts/xenium_rl_08b_spatial_only.R --combine
    ;;
  *)
    echo "Use samples or combine." >&2
    exit 2
    ;;
esac
