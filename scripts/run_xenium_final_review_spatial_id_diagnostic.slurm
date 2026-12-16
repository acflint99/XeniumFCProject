#!/bin/bash
# One-sample ID diagnostic. Expected 1-5 minutes, low confidence.
# The one-hour limit covers source-RDS I/O delays.
#SBATCH --job-name=Xen_Spatial_ID
#SBATCH --output=/home/acflint/R/Projects/XeniumFCProject/logs/%x_%j.out
#SBATCH --error=/home/acflint/R/Projects/XeniumFCProject/logs/%x_%j.err
#SBATCH --time=01:00:00
#SBATCH --cpus-per-task=1
#SBATCH --mem=64G
#SBATCH --partition=express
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
driver=scripts/xenium_final_review_spatial_id_diagnostic.R
Rscript --max-ppsize=500000 "$driver" --dry-run
exec Rscript --max-ppsize=500000 "$driver"
