#!/bin/bash
# Combines 41 validated spatial CSVs after the array succeeds.
# Expected runtime: under 1 minute; 15-minute requested limit allows filesystem delays.
# Submit with: sbatch --dependency=afterok:<array_job_id> scripts/run_xenium_final_review_spatial_aggregate.slurm
#SBATCH --job-name=Xen_Spatial_Aggregate
#SBATCH --output=/home/acflint/R/Projects/XeniumFCProject/logs/%x_%j.out
#SBATCH --error=/home/acflint/R/Projects/XeniumFCProject/logs/%x_%j.err
#SBATCH --time=00:15:00
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --partition=express
#SBATCH --mail-user=acflint@uab.edu
#SBATCH --mail-type=END,FAIL,INVALID_DEPEND

set -euo pipefail
cd /home/acflint/R/Projects/XeniumFCProject
python3 scripts/aggregate_xenium_final_review_spatial.py \
  --out=outputs/xenium/subcluster_label_troubleshooting/final_label_review_spatial_corrected_20261215
