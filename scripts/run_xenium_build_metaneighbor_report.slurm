#!/bin/bash
#SBATCH --job-name=Xen_MetaNeighborReport
#SBATCH --output=/home/acflint/R/Projects/XeniumFCProject/logs/Xen_MetaNeighborReport_%j.out
#SBATCH --error=/home/acflint/R/Projects/XeniumFCProject/logs/Xen_MetaNeighborReport_%j.err
#SBATCH --time=02:00:00
#SBATCH --cpus-per-task=1
#SBATCH --mem=32G
#SBATCH --partition=express
#SBATCH --constraint=intel
#SBATCH --mail-user=acflint@uab.edu
#SBATCH --mail-type=END,FAIL,INVALID_DEPEND

# Expected runtime: 1-10 minutes after completed reference runs; queue wait excluded.
# This only redraws existing AUROC tables and joins PDFs; it never loads RDS/HDF5 data.
set -euo pipefail
module purge
module load rc-base
module load R/4.4.1-foss-2023b
cd /home/acflint/R/Projects/XeniumFCProject || exit 1

aldinger_dir="${METANEIGHBOR_ALDINGER_DIR:-outputs/xenium/reference_comparison/metaneighbor_original_20261104_current_labels/aldinger}"
sepp_dir="${METANEIGHBOR_SEPP_DIR:-outputs/xenium/reference_comparison/metaneighbor_original_20261104_current_labels/sepp}"
science_dir="${METANEIGHBOR_SCIENCE_DIR:-outputs/xenium/reference_comparison/metaneighbor_original_20261104_current_labels_science_retry/science}"
report_out="${METANEIGHBOR_REPORT_OUT:-outputs/xenium/reference_comparison/metaneighbor_original_20261104_current_labels_combined_report}"
options=("--aldinger=${aldinger_dir}" "--sepp=${sepp_dir}" "--science=${science_dir}" "--out=${report_out}")

Rscript --max-ppsize=500000 scripts/xenium_build_metaneighbor_report.R "${options[@]}" --dry-run
Rscript --max-ppsize=500000 scripts/xenium_build_metaneighbor_report.R "${options[@]}"
