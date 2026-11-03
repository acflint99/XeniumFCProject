#!/bin/bash
#SBATCH --mail-type=END,FAIL,INVALID_DEPEND
#SBATCH --mail-user=acflint@uab.edu
# Apply weighted 2-of-3 consensus labels and generate final plots for all
# resolution-5 samples.

#SBATCH --job-name=Xen_res5_all_w2of3
#SBATCH --array=1-41%4
#SBATCH --output=/home/acflint/R/Projects/XeniumFCProject/logs/Xen_res5_all_w2of3_%A_%a.out
#SBATCH --error=/home/acflint/R/Projects/XeniumFCProject/logs/Xen_res5_all_w2of3_%A_%a.err
#SBATCH --time=02:00:00
#SBATCH --cpus-per-task=1
#SBATCH --mem=32G
#SBATCH --partition=express
#SBATCH --constraint=intel
#SBATCH --export=ALL

module purge
module load rc-base
module load R/4.4.1-foss-2023b

cd /home/acflint/R/Projects/XeniumFCProject || exit 1

manifest_path="config/samples.csv"
if [[ ! -f "${manifest_path}" ]]; then
  echo "Could not find ${manifest_path} from $(pwd)." >&2
  exit 2
fi
manifest_count="$(awk 'END {print NR - 1}' "${manifest_path}")"
if [[ ! "${SLURM_ARRAY_TASK_ID:-}" =~ ^[0-9]+$ ]] || (( SLURM_ARRAY_TASK_ID < 1 || SLURM_ARRAY_TASK_ID > manifest_count )); then
  echo "Task ${SLURM_ARRAY_TASK_ID:-unset} is outside the ${manifest_count}-sample manifest. Review --list and array bounds." >&2
  exit 2
fi

export RENV_CONFIG_SANDBOX_ENABLED=FALSE
export RENV_CONFIG_NAMESPACES_CHECK=FALSE
export RENV_CONFIG_SYNCHRONIZED_CHECK=FALSE
export OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK}"
export MKL_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1

# Unknown-cluster marker calculations can exceed R's default pointer-protection
# stack on larger samples. The R-supported maximum avoids that runtime failure
# without changing the analysis or its memory request.
driver_options=(--all-samples-res5 --weighted-2of3)
if [[ "${RES5_ALL_W2OF3_DOTPLOT_ONLY:-false}" == "true" ]]; then
  driver_options+=(--dotplot-only)
elif [[ "${RES5_ALL_W2OF3_OVERWRITE:-false}" == "true" ]]; then
  driver_options+=(--overwrite)
fi

# The dry-run must inspect the saved annotated RDS in DotPlot-only mode.
preflight_options=(--all-samples-res5 --weighted-2of3 --dry-run)
if [[ "${RES5_ALL_W2OF3_DOTPLOT_ONLY:-false}" == "true" ]]; then
  preflight_options+=(--dotplot-only)
fi
Rscript --max-ppsize=500000 scripts/xenium_annotate_03_apply_consensus.R \
  "${preflight_options[@]}" "${SLURM_ARRAY_TASK_ID}" || exit 2

Rscript --max-ppsize=500000 scripts/xenium_annotate_03_apply_consensus.R \
  "${driver_options[@]}" "${SLURM_ARRAY_TASK_ID}"
