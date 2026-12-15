#!/bin/bash
# Pooled scRNA-seq and Xenium cluster comparison. Expected runtime: 5-20 minutes.
# The two-hour Slurm limit leaves headroom for shared-filesystem delays.
#SBATCH --job-name=Xen_SC_Methods
#SBATCH --output=/home/acflint/R/Projects/XeniumFCProject/logs/%x_%j.out
#SBATCH --error=/home/acflint/R/Projects/XeniumFCProject/logs/%x_%j.err
#SBATCH --time=02:00:00
#SBATCH --cpus-per-task=1
#SBATCH --mem=128G
#SBATCH --partition=express
#SBATCH --constraint=intel
#SBATCH --mail-user=acflint@uab.edu
#SBATCH --mail-type=END,FAIL,INVALID_DEPEND

set -euo pipefail
module purge
module load rc-base
module load R/4.4.1-foss-2023b
cd /home/acflint/R/Projects/XeniumFCProject

export RENV_CONFIG_SANDBOX_ENABLED=FALSE
export RENV_CONFIG_NAMESPACES_CHECK=FALSE
export RENV_CONFIG_SYNCHRONIZED_CHECK=FALSE
export OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1

driver=scripts/xenium_compare_sc_subcluster_spearman_methods.R
for option in "$@"; do
  if [[ "$option" == "--dry-run" || "$option" == "--plot-only" ]]; then
    exec Rscript --max-ppsize=500000 "$driver" "$@"
  fi
done
Rscript --max-ppsize=500000 "$driver" "$@" --dry-run
exec Rscript --max-ppsize=500000 "$driver" "$@"
