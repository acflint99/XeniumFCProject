#!/bin/bash
# Submit approved lineage consensus, then its plots after every consensus task.
set -euo pipefail
cd /home/acflint/R/Projects/XeniumFCProject || exit 1
consensus_submit=$(sbatch --parsable scripts/run_apply_sc_xenium_lineage_cluster_consensus.slurm)
consensus_job=${consensus_submit%%;*}
plot_submit=$(sbatch --parsable --dependency="afterok:${consensus_job}" scripts/run_plot_sc_xenium_lineage_cluster_consensus.slurm)
plot_job=${plot_submit%%;*}
printf 'consensus_job=%s\nplot_job=%s\n' "${consensus_job}" "${plot_job}"
