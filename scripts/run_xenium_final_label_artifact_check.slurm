#!/bin/bash
# Cache-based descriptive check. Expected 2-15 minutes, low confidence;
# the 2-hour limit allows for shared-filesystem delays and cache loading.
#SBATCH --job-name=Xen_Label_Artifact
#SBATCH --output=/home/acflint/R/Projects/XeniumFCProject/logs/%x_%j.out
#SBATCH --error=/home/acflint/R/Projects/XeniumFCProject/logs/%x_%j.err
#SBATCH --time=02:00:00
#SBATCH --cpus-per-task=1
#SBATCH --mem=32G
#SBATCH --partition=express

set -euo pipefail
module purge
module load rc-base
module load R/4.4.1-foss-2023b
cd /home/acflint/R/Projects/XeniumFCProject
export RENV_CONFIG_SANDBOX_ENABLED=FALSE
export RENV_CONFIG_NAMESPACES_CHECK=FALSE
export RENV_CONFIG_SYNCHRONIZED_CHECK=FALSE

driver=scripts/xenium_final_label_artifact_check.R
Rscript --max-ppsize=500000 "$driver" --dry-run
exec Rscript --max-ppsize=500000 "$driver"
