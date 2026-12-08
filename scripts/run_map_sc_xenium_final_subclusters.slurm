#!/bin/bash
# Map final fine labels onto the 5k and all-gene SC objects, then plot both.
# Expected runtime: 1-3 h wall-clock; based on 316k cells, two RDS writes, and two sampled marker analyses.
#SBATCH --job-name=SC_FinalSubclusters
#SBATCH --output=/home/acflint/R/Projects/XeniumFCProject/logs/%x_%j.out
#SBATCH --error=/home/acflint/R/Projects/XeniumFCProject/logs/%x_%j.err
#SBATCH --time=08:00:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=128G
#SBATCH --partition=short
#SBATCH --constraint=intel
#SBATCH --mail-user=acflint@uab.edu
#SBATCH --mail-type=END,FAIL,INVALID_DEPEND
set -euo pipefail
module purge; module load rc-base; module load R/4.4.1-foss-2023b
cd /home/acflint/R/Projects/XeniumFCProject || exit 1
export RENV_CONFIG_SANDBOX_ENABLED=FALSE RENV_CONFIG_NAMESPACES_CHECK=FALSE RENV_CONFIG_SYNCHRONIZED_CHECK=FALSE
export OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK}" MKL_NUM_THREADS="${SLURM_CPUS_PER_TASK}" OPENBLAS_NUM_THREADS="${SLURM_CPUS_PER_TASK}"
Rscript --max-ppsize=500000 scripts/map_sc_xenium_final_subclusters.R --dry-run
Rscript --max-ppsize=500000 scripts/map_sc_xenium_final_subclusters.R
Rscript --max-ppsize=500000 scripts/plot_sc_xenium_final_subclusters.R --input=outputs/references/zluo_fetal_sc/final_subcluster_labels/rds/02_xenium5k_final_subcluster_labels.rds --out-dir=outputs/references/zluo_fetal_sc/final_subcluster_labels/plots/xenium5k --dataset=xenium5k --dry-run
Rscript --max-ppsize=500000 scripts/plot_sc_xenium_final_subclusters.R --input=outputs/references/zluo_fetal_sc/final_subcluster_labels/rds/02_xenium5k_final_subcluster_labels.rds --out-dir=outputs/references/zluo_fetal_sc/final_subcluster_labels/plots/xenium5k --dataset=xenium5k
Rscript --max-ppsize=500000 scripts/plot_sc_xenium_final_subclusters.R --input=outputs/references/zluo_fetal_sc/final_subcluster_labels/rds/02_allgenes_final_subcluster_labels.rds --out-dir=outputs/references/zluo_fetal_sc/final_subcluster_labels/plots/all_genes --dataset=all_genes --dry-run
Rscript --max-ppsize=500000 scripts/plot_sc_xenium_final_subclusters.R --input=outputs/references/zluo_fetal_sc/final_subcluster_labels/rds/02_allgenes_final_subcluster_labels.rds --out-dir=outputs/references/zluo_fetal_sc/final_subcluster_labels/plots/all_genes --dataset=all_genes
