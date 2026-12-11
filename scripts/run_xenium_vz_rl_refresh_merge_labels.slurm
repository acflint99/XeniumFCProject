#!/bin/bash
#SBATCH --job-name=Xen_Relabel_Reuse
#SBATCH --output=/home/acflint/R/Projects/XeniumFCProject/logs/%x_%j.out
#SBATCH --error=/home/acflint/R/Projects/XeniumFCProject/logs/%x_%j.err
#SBATCH --time=04:00:00
#SBATCH --cpus-per-task=1
#SBATCH --mem=256G
#SBATCH --partition=short
#SBATCH --constraint=intel
#SBATCH --mail-user=acflint@uab.edu
#SBATCH --mail-type=END,FAIL,INVALID_DEPEND

# Expected 30-90 minutes, excluding queue time; 4 hours is the requested limit.
# Estimate covers two original RDS reads, exact sparse checks and two RDS writes.
set -euo pipefail
module purge
module load rc-base
module load R/4.4.1-foss-2023b
cd /home/acflint/R/Projects/XeniumFCProject
export LC_ALL=C RENV_CONFIG_SANDBOX_ENABLED=FALSE RENV_CONFIG_NAMESPACES_CHECK=FALSE RENV_CONFIG_SYNCHRONIZED_CHECK=FALSE
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1

driver=scripts/xenium_vz_rl_refresh_merge_labels.R
# Keep one argument present: the login-node Bash treats an empty array as
# unbound under set -u, even with the quoted [@] expansion.
args=("--vz-revision=${XENIUM_FAST_VZ_REVISION:-cluster20_glial_progenitors_20261210_retry2}")
if [[ -n "${XENIUM_FAST_OUTPUT:-}" ]]; then
  args+=("--output=$XENIUM_FAST_OUTPUT")
fi
Rscript --max-ppsize=500000 "$driver" "${args[@]}" --dry-run
if [[ "${1:-}" == "--dry-run" ]]; then
  exit 0
fi
if [[ "$#" -ne 0 ]]; then
  printf 'Only --dry-run is accepted by this launcher.\n' >&2
  exit 2
fi
/usr/bin/time -v Rscript --max-ppsize=500000 "$driver" "${args[@]}"
