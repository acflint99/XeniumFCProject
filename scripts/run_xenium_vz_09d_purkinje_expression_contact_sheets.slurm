#!/bin/bash
#SBATCH --job-name=Xen_VZ_PC_Tile
#SBATCH --array=1-26%2
#SBATCH --output=/home/acflint/R/Projects/XeniumFCProject/logs/Xen_VZ_PC_Tile_%A_%a.out
#SBATCH --error=/home/acflint/R/Projects/XeniumFCProject/logs/Xen_VZ_PC_Tile_%A_%a.err
#SBATCH --time=04:00:00
#SBATCH --cpus-per-task=1
#SBATCH --mem=64G
#SBATCH --partition=short
#SBATCH --constraint=intel
#SBATCH --mail-user=acflint@uab.edu
#SBATCH --mail-type=END,FAIL,INVALID_DEPEND

set -eo pipefail
module purge
module load rc-base
module load R/4.4.1-foss-2023b
cd /home/acflint/R/Projects/XeniumFCProject || exit 1

driver_options=()
if [[ "${VZ_PURKINJE_CONTACT_SHEETS_OVERWRITE:-false}" == "true" ]]; then
  driver_options+=(--overwrite)
fi
contact_sheet_mode="${VZ_PURKINJE_CONTACT_SHEETS_MODE:-sheets}"
case "${contact_sheet_mode}" in
  sheets)
    Rscript --max-ppsize=500000 scripts/xenium_vz_09d_purkinje_expression_contact_sheets.R "${driver_options[@]}" "${SLURM_ARRAY_TASK_ID}"
    ;;
  combine)
    if [[ "${SLURM_ARRAY_TASK_COUNT:-1}" -ne 1 ]]; then
      echo "VZ Purkinje contact-sheet combine mode must be submitted with --array=1." >&2
      exit 2
    fi
    Rscript --max-ppsize=500000 scripts/xenium_vz_09d_purkinje_expression_contact_sheets.R --combine "${driver_options[@]}"
    ;;
  *)
    echo "VZ_PURKINJE_CONTACT_SHEETS_MODE must be 'sheets' or 'combine'; received '${contact_sheet_mode}'." >&2
    exit 2
    ;;
esac
