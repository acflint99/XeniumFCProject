#!/bin/bash
#SBATCH --job-name=Xen_VZ_PC_Expr
#SBATCH --array=1-41%4
#SBATCH --output=/home/acflint/R/Projects/XeniumFCProject/logs/Xen_VZ_PC_Expr_%A_%a.out
#SBATCH --error=/home/acflint/R/Projects/XeniumFCProject/logs/Xen_VZ_PC_Expr_%A_%a.err
#SBATCH --time=02:00:00
#SBATCH --cpus-per-task=1
#SBATCH --mem=64G
#SBATCH --partition=express
#SBATCH --constraint=intel
#SBATCH --mail-user=acflint@uab.edu
#SBATCH --mail-type=END,FAIL,INVALID_DEPEND

set -eo pipefail
module purge
module load rc-base
module load R/4.4.1-foss-2023b
cd /home/acflint/R/Projects/XeniumFCProject || exit 1

plot_mode="${VZ_PURKINJE_EXPRESSION_MODE:-samples}"
driver_options=()
if [[ "${VZ_PURKINJE_EXPRESSION_OVERWRITE:-false}" == "true" ]]; then
  driver_options+=(--overwrite)
fi
case "${plot_mode}" in
  build-scale-limits)
    if [[ "${SLURM_ARRAY_TASK_COUNT:-1}" -ne 1 ]]; then
      echo "VZ Purkinje expression scale-limit mode must be submitted with --array=1." >&2
      exit 2
    fi
    Rscript --max-ppsize=500000 scripts/xenium_vz_09c_purkinje_expression_spatial.R --build-scale-limits "${driver_options[@]}"
    ;;
  samples)
    Rscript --max-ppsize=500000 scripts/xenium_vz_09c_purkinje_expression_spatial.R "${driver_options[@]}" "${SLURM_ARRAY_TASK_ID}"
    ;;
  combine)
    if [[ "${SLURM_ARRAY_TASK_COUNT:-1}" -ne 1 ]]; then
      echo "VZ Purkinje expression combine mode must be submitted with --array=1." >&2
      exit 2
    fi
    Rscript --max-ppsize=500000 scripts/xenium_vz_09c_purkinje_expression_spatial.R --combine "${driver_options[@]}"
    ;;
  *)
    echo "VZ_PURKINJE_EXPRESSION_MODE must be 'build-scale-limits', 'samples', or 'combine'; received '${plot_mode}'." >&2
    exit 2
    ;;
esac
