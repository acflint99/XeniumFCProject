#!/bin/bash
# One spatial sample per task. Expected 30 minutes to 4 hours per task (low confidence).
# At five concurrent tasks, approximately 4 to 32 hours total, excluding queue wait.
#SBATCH --job-name=Xen_Final_Spatial
#SBATCH --output=/home/acflint/R/Projects/XeniumFCProject/logs/%x_%A_%a.out
#SBATCH --error=/home/acflint/R/Projects/XeniumFCProject/logs/%x_%A_%a.err
#SBATCH --time=08:00:00
#SBATCH --cpus-per-task=1
#SBATCH --mem=64G
#SBATCH --partition=short
#SBATCH --array=1-41%5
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
export OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1

manifest=config/final_review_spatial_inputs.csv
spatial_out=outputs/xenium/subcluster_label_troubleshooting/final_label_review_spatial_corrected_20261215
expression_cache=outputs/xenium/subcluster_label_troubleshooting/final_label_review_20261215/review_cache.rds
sample=$(python3 - "$manifest" "$SLURM_ARRAY_TASK_ID" <<'PY'
import csv
import sys

with open(sys.argv[1], newline='') as handle:
    rows = list(csv.DictReader(handle))
task = int(sys.argv[2])
if len(rows) != 41 or len({row['sample'] for row in rows}) != 41:
    raise SystemExit('Spatial manifest must contain exactly 41 distinct samples')
if not 1 <= task <= len(rows):
    raise SystemExit('Array task is outside spatial manifest')
print(rows[task - 1]['sample'])
PY
)

driver=scripts/xenium_final_label_review.R
args=("--spatial-only" "--spatial-manifest=$manifest" "--spatial-sample=$sample" "--out=$spatial_out" "--cache=$expression_cache")
Rscript --max-ppsize=500000 "$driver" "${args[@]}" --dry-run
exec Rscript --max-ppsize=500000 "$driver" "${args[@]}"
