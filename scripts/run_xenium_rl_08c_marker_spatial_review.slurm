#!/bin/bash
#SBATCH --job-name=Xen_RL_MarkerSpatial
#SBATCH --output=/home/acflint/R/Projects/XeniumFCProject/logs/Xen_RL_MarkerSpatial_%j.out
#SBATCH --error=/home/acflint/R/Projects/XeniumFCProject/logs/Xen_RL_MarkerSpatial_%j.err
#SBATCH --time=02:00:00
#SBATCH --cpus-per-task=1
#SBATCH --mem=64G
#SBATCH --partition=express
#SBATCH --constraint=intel
#SBATCH --mail-user=acflint@uab.edu
#SBATCH --mail-type=END,FAIL,INVALID_DEPEND

set -e
module purge
module load rc-base
module load R/4.4.1-foss-2023b
cd /home/acflint/R/Projects/XeniumFCProject
Rscript --max-ppsize=500000 scripts/xenium_rl_08c_marker_spatial_review.R "$@"
