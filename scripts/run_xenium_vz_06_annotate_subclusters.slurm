#!/bin/bash
#SBATCH --job-name=Xen_VZ_Subclusters
#SBATCH --output=/home/acflint/R/Projects/XeniumFCProject/logs/Xen_VZ_Subclusters_%j.out
#SBATCH --error=/home/acflint/R/Projects/XeniumFCProject/logs/Xen_VZ_Subclusters_%j.err
#SBATCH --time=12:00:00
#SBATCH --cpus-per-task=1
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

export OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1

driver_options=()
subcluster_resolution="${VZ_SUBCLUSTER_RESOLUTION:-1.0}"
case "${subcluster_resolution}" in
  0.5|0.8|1.0)
    driver_options+=("--resolution=${subcluster_resolution}")
    ;;
  *)
    echo "VZ_SUBCLUSTER_RESOLUTION must be 0.5, 0.8, or 1.0." >&2
    exit 2
    ;;
esac
if [[ "${VZ_SUBCLUSTER_OVERWRITE:-false}" == "true" ]]; then
  driver_options+=(--overwrite)
fi
if [[ -n "${VZ_SUBCLUSTER_LABEL_REVISION:-}" ]]; then
  if [[ "${VZ_SUBCLUSTER_MODE:-review}" != "apply" ]]; then
    echo "VZ_SUBCLUSTER_LABEL_REVISION requires VZ_SUBCLUSTER_MODE=apply." >&2
    exit 2
  fi
  driver_options+=("--label-revision=${VZ_SUBCLUSTER_LABEL_REVISION}")
fi

case "${VZ_SUBCLUSTER_MODE:-review}" in
  review)
    # Review generates absent replicate evidence and reuses matching evidence.
    driver_options+=(--review-only)
    ;;
  qc)
    driver_options+=(--qc-only)
    ;;
  apply)
    driver_options+=(--apply-reviewed-labels)
    ;;
  refresh-plots)
    driver_options+=(--plots-only)
    ;;
  refresh-umaps)
    driver_options+=(--umaps-only)
    ;;
  *)
    echo "VZ_SUBCLUSTER_MODE must be 'review', 'qc', 'apply', 'refresh-plots', or 'refresh-umaps'." >&2
    exit 2
    ;;
esac

Rscript --max-ppsize=500000 scripts/xenium_vz_06_annotate_subclusters.R "${driver_options[@]}"
