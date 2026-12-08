#!/bin/bash
#SBATCH --job-name=Xen_CombPlots
#SBATCH --output=/home/acflint/R/Projects/XeniumFCProject/logs/Xen_CombPlots_%j.out
#SBATCH --error=/home/acflint/R/Projects/XeniumFCProject/logs/Xen_CombPlots_%j.err
#SBATCH --time=24:00:00
#SBATCH --cpus-per-task=1
#SBATCH --mem=600G
#SBATCH --partition=medium
#SBATCH --constraint=intel
#SBATCH --mail-user=acflint@uab.edu
#SBATCH --mail-type=END,FAIL,INVALID_DEPEND

module purge
module load rc-base
module load R/4.4.1-foss-2023b
cd /home/acflint/R/Projects/XeniumFCProject || exit 1

plot_mode="${COMBINED_PLOTS_MODE:-all}"
case "${plot_mode}" in
  all) driver_options=(--plots-only) ;;
  purkinje-dotplot) driver_options=(--purkinje-dotplot-only) ;;
  purkinje-heatmap) driver_options=(--purkinje-heatmap-only) ;;
  *)
    echo "COMBINED_PLOTS_MODE must be 'all', 'purkinje-dotplot', or 'purkinje-heatmap'; received '${plot_mode}'." >&2
    exit 2
    ;;
esac
if [[ "${COMBINED_PLOTS_OVERWRITE:-false}" == "true" ]]; then
  driver_options+=(--overwrite)
fi
Rscript --max-ppsize=500000 'scripts/xenium_vz_rl_04_05_nonspatial_process_and_plot.R' "${driver_options[@]}"
