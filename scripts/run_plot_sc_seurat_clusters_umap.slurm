#!/bin/bash
# Plot saved single-cell UMAP; no reclustering or RDS writes.
#SBATCH --job-name=ZluoSC_UMAP
#SBATCH --output=/home/acflint/R/Projects/XeniumFCProject/logs/%x_%j.out
#SBATCH --error=/home/acflint/R/Projects/XeniumFCProject/logs/%x_%j.err
#SBATCH --time=01:00:00
#SBATCH --cpus-per-task=1
#SBATCH --mem=64G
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

driver=scripts/plot_sc_seurat_clusters_umap.R
for option in "$@"; do
  if [[ "$option" == "--dry-run" ]]; then
    exec Rscript --max-ppsize=500000 "$driver" "$@"
  fi
done
# R driver validates inputs before loading.
exec Rscript --max-ppsize=500000 "$driver" "$@"
