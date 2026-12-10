#!/bin/bash
# Plot-only report for the completed Xenium -> single-cell corrected-broad transfer.
# Expected runtime: 20-90 min, low confidence (RDS I/O and sampled marker tests).
# UMAP-only mode is expected to take 2-10 min, including query RDS I/O.

#SBATCH --job-name=SC_XenBroadPlots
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
cd /home/acflint/R/Projects/XeniumFCProject || exit 1
export RENV_CONFIG_SANDBOX_ENABLED=FALSE
export RENV_CONFIG_NAMESPACES_CHECK=FALSE
export RENV_CONFIG_SYNCHRONIZED_CHECK=FALSE
export OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1

plot_options=()
if [[ -n "${SC_XENIUM_BROAD_PLOTS_INPUT:-}" ]]; then
  plot_options+=("--input=${SC_XENIUM_BROAD_PLOTS_INPUT}")
fi
if [[ -n "${SC_XENIUM_BROAD_PLOTS_OUT_DIR:-}" ]]; then
  plot_options+=("--out-dir=${SC_XENIUM_BROAD_PLOTS_OUT_DIR}")
fi
if [[ "${SC_XENIUM_BROAD_PLOTS_UMAP_ONLY:-false}" == "true" ]]; then
  plot_options+=(--umap-only)
fi

Rscript --max-ppsize=500000 scripts/plot_sc_xenium_broad_transfer.R "${plot_options[@]}" --dry-run
if [[ "${SC_XENIUM_BROAD_PLOTS_OVERWRITE:-false}" == "true" ]]; then
  plot_options+=(--overwrite)
fi
Rscript --max-ppsize=500000 scripts/plot_sc_xenium_broad_transfer.R "${plot_options[@]}"
