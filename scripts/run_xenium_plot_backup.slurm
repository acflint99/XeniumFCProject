#!/bin/bash
#SBATCH --job-name=Xen_plot_backup
#SBATCH --output=/home/acflint/R/Projects/XeniumFCProject/logs/Xen_plot_backup_%j.out
#SBATCH --error=/home/acflint/R/Projects/XeniumFCProject/logs/Xen_plot_backup_%j.err
#SBATCH --partition=express
#SBATCH --time=02:00:00
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --mail-user=acflint@uab.edu
#SBATCH --mail-type=END,FAIL
#SBATCH --export=ALL

# Expected 5-60 min for copying (low confidence; file sizes/shared filesystem).
# Check-only is generally <5 min. Requested limit is 2 h, not expected runtime.
# No R, package installation, source removal, or existing-file replacement.
set -euo pipefail
cd /home/acflint/R/Projects/XeniumFCProject
options=()
if [[ -n "${PLOT_BACKUP_DIR:-}" ]]; then
  options+=(--backup-dir "$PLOT_BACKUP_DIR")
fi
if [[ "${PLOT_BACKUP_CHECK_ONLY:-false}" == true ]]; then
  options+=(--check-only)
fi
python3 -u scripts/backup_xenium_plots.py "${options[@]}"
