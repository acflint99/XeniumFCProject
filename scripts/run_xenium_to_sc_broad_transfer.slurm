#!/bin/bash
# Prepare the panel-matched 02 single-cell query, then transfer reviewed Xenium
# corrected_broad_label annotations onto it. Source RDS files are never changed.
# The 61-GiB combined Xenium object previously used ~59 GiB immediately after
# loading; scaling both source and 316k-cell query warrants the established
# 600-GiB combined-object request. One R process runs sequentially.

#SBATCH --job-name=XenToSC_Broad
#SBATCH --output=/home/acflint/R/Projects/XeniumFCProject/logs/%x_%j.out
#SBATCH --error=/home/acflint/R/Projects/XeniumFCProject/logs/%x_%j.err
#SBATCH --time=24:00:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=600G
#SBATCH --partition=medium
#SBATCH --constraint=intel
#SBATCH --mail-user=acflint@uab.edu
#SBATCH --mail-type=END,FAIL,INVALID_DEPEND

set -euo pipefail

module purge
module load rc-base
module load R/4.4.1-foss-2023b

cd /home/acflint/R/Projects/XeniumFCProject || exit 1

# The project .Rprofile activates the existing renv. Do not install or restore
# packages in a production job.
export RENV_CONFIG_SANDBOX_ENABLED=FALSE
export RENV_CONFIG_NAMESPACES_CHECK=FALSE
export RENV_CONFIG_SYNCHRONIZED_CHECK=FALSE
export OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK}"
export MKL_NUM_THREADS="${SLURM_CPUS_PER_TASK}"
export OPENBLAS_NUM_THREADS="${SLURM_CPUS_PER_TASK}"

sc_input="${XENIUM_TO_SC_INPUT:-/data/project/zluo_lab/02_seurat_harmony_res2.5_dims50.rds}"
xenium_input="${XENIUM_TO_SC_XENIUM:-outputs/xenium/vz_rl/nonspatial/04_processed/rds/Xenium_VZRL_processed.rds}"
query_output="${XENIUM_TO_SC_QUERY_OUT:-outputs/references/zluo_fetal_sc/rds/02_xenium5k_query.rds}"
transfer_output="${XENIUM_TO_SC_TRANSFER_OUT:-outputs/references/zluo_fetal_sc/rds/02_xenium5k_xenium_broad_labels.rds}"

for required_path in "${sc_input}" "${xenium_input}" "inputs/xenium_5k_genes.rds"; do
  if [[ ! -f "${required_path}" ]]; then
    echo "Required input does not exist: ${required_path}" >&2
    exit 2
  fi
done

# These checks inspect paths only. The subsequent R scripts refuse any existing
# output, so reruns cannot silently replace a prepared or annotated object.
if [[ "${XENIUM_TO_SC_REUSE_QUERY:-false}" == "true" ]]; then
  if [[ ! -s "${query_output}" ]]; then
    echo "XENIUM_TO_SC_REUSE_QUERY=true requires an existing nonempty query: ${query_output}" >&2
    exit 2
  fi
  echo "Reusing explicitly approved prepared query: ${query_output}"
else
  Rscript --max-ppsize=500000 scripts/prepare_sc_query_for_xenium_transfer.R \
    --input="${sc_input}" --out="${query_output}" --dry-run
  Rscript --max-ppsize=500000 scripts/prepare_sc_query_for_xenium_transfer.R \
    --input="${sc_input}" --out="${query_output}"
fi
# The transfer preflight follows preparation because it requires the new query
# RDS to exist; this validates the exact handoff path before anchors are made.
Rscript --max-ppsize=500000 scripts/transfer_xenium_labels_to_sc.R \
  --xenium="${xenium_input}" --query="${query_output}" \
  --label-column=corrected_broad_label --out="${transfer_output}" --dry-run
Rscript --max-ppsize=500000 scripts/transfer_xenium_labels_to_sc.R \
  --xenium="${xenium_input}" --query="${query_output}" \
  --label-column=corrected_broad_label --out="${transfer_output}"
