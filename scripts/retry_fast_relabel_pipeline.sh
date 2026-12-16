#!/usr/bin/env bash
# Recover the December 11 fast chain after job 41740819 rejected a valid RL
# cluster with a pre-existing Mature GCs label. --plan is read-only.
set -euo pipefail
cd /home/acflint/R/Projects/XeniumFCProject

mode="${1:---plan}"
if [[ "$#" -gt 1 || ( "$mode" != "--plan" && "$mode" != "--submit" ) ]]; then
  echo "Usage: bash scripts/retry_fast_relabel_pipeline.sh [--plan|--submit]" >&2
  exit 2
fi

science_job=41740346
failed_job=41740819
blocked_jobs=(41740820 41740821 41740822 41740823 41740824)
root=outputs/xenium/vz_rl/nonspatial/relabel_20261210_metadata_only
query="$root/03_merged/rds/Xenium_VZRL_merged.rds"
processed="$root/04_processed/rds/Xenium_VZRL_processed.rds"
science_cache=outputs/references/ScienceBraunFC/original_cerebellum_9to15_counts
similarity_out=outputs/xenium/reference_comparison/reference_similarity_relabel_20261211_fast
mn_out=outputs/xenium/reference_comparison/metaneighbor_original_relabel_20261211_fast
mn_report=outputs/xenium/reference_comparison/metaneighbor_original_relabel_20261211_fast_combined_report
sc_query=outputs/references/zluo_fetal_sc/rds/02_xenium5k_query_relabel_20261211_fast.rds
sc_transfer=outputs/references/zluo_fetal_sc/rds/02_xenium5k_xenium_broad_labels_relabel_20261211_fast.rds

for file in scripts/run_xenium_vz_rl_refresh_merge_labels.slurm \
            scripts/run_xenium_compare_reference_similarity.slurm \
            scripts/run_xenium_compare_metaneighbor.slurm \
            scripts/run_xenium_build_metaneighbor_report.slurm \
            scripts/run_xenium_to_sc_broad_transfer.slurm; do
  [[ -f "$file" ]] || { echo "Missing launcher: $file" >&2; exit 1; }
done
for output in "$root" "$similarity_out" "$mn_out" "$mn_report" "$sc_query" "$sc_transfer"; do
  if [[ -e "$output" || -L "$output" ]]; then
    echo "Protected output already exists: $output" >&2
    exit 1
  fi
done
failed_state=$(sacct -X -j "$failed_job" --format=State -n -P | sed -n '1p' | sed 's/ .*//')
[[ "$failed_state" == "FAILED" ]] || { echo "Expected failed job $failed_job; got '$failed_state'." >&2; exit 1; }
science_state=$(sacct -X -j "$science_job" --format=State -n -P | sed -n '1p' | sed 's/ .*//')
case "$science_state" in
  RUNNING|PENDING|COMPLETED) ;;
  *) echo "Science extract $science_job is '$science_state'; no retry submitted." >&2; exit 1 ;;
esac
for job in "${blocked_jobs[@]}"; do
  states=$(squeue -h -j "$job" -o '%T')
  if [[ -z "$states" || -n "$(printf '%s\n' "$states" | grep -v '^PENDING$' || true)" ]]; then
    echo "Blocked job $job is missing or no longer entirely PENDING." >&2
    exit 1
  fi
done
echo "Failed launcher job: $failed_job; blocked jobs: ${blocked_jobs[*]}"
echo "Science extract: $science_job ($science_state)"
echo "Retry output: $root (estimated 30–90 min, 4-hour limit)"
if [[ "$mode" == "--plan" ]]; then
  echo "Plan only. Run --submit to queue a corrected fast chain, then cancel blocked jobs."
  exit 0
fi

new_jobs=()
cancel_started=0
recover() {
  status=$?
  if [[ "$status" -ne 0 && "$cancel_started" -eq 0 ]]; then
    if [[ "${#new_jobs[@]}" -gt 0 ]]; then scancel "${new_jobs[@]}" || true; fi
    echo "Retry submission failed; new jobs canceled and blocked jobs preserved." >&2
  fi
}
trap recover EXIT
submit() {
  local result_var=$1 id
  shift
  id=$(sbatch --parsable "$@")
  id="${id%%;*}"
  [[ "$id" =~ ^[0-9]+$ ]] || { echo "Unexpected sbatch response: $id" >&2; return 1; }
  new_jobs+=("$id")
  printf -v "$result_var" '%s' "$id"
}

# Hold the replacement until all its dependent jobs are queued and the blocked
# old chain is canceled. None of the original or failed outputs is changed.
submit fast_job --hold scripts/run_xenium_vz_rl_refresh_merge_labels.slurm
submit similarity_job --dependency="afterok:$fast_job,afterok:$science_job" \
  --export="ALL,REFERENCE_SIMILARITY_QUERY=$query,REFERENCE_SIMILARITY_OUT=$similarity_out,SCIENCE_COUNT_EXTRACT=$science_cache" \
  scripts/run_xenium_compare_reference_similarity.slurm
submit mn_as_job --array=1-2%2 --dependency="afterok:$fast_job" \
  --export="ALL,METANEIGHBOR_QUERY=$query,METANEIGHBOR_OUT=$mn_out" \
  scripts/run_xenium_compare_metaneighbor.slurm
submit mn_sc_job --array=3 --dependency="afterok:$fast_job,afterok:$science_job" \
  --export="ALL,METANEIGHBOR_QUERY=$query,METANEIGHBOR_OUT=$mn_out,SCIENCE_COUNT_EXTRACT=$science_cache" \
  scripts/run_xenium_compare_metaneighbor.slurm
submit report_job --dependency="afterok:${mn_as_job}_*,afterok:${mn_sc_job}_*" \
  --export="ALL,METANEIGHBOR_ALDINGER_DIR=$mn_out/aldinger,METANEIGHBOR_SEPP_DIR=$mn_out/sepp,METANEIGHBOR_SCIENCE_DIR=$mn_out/science,METANEIGHBOR_REPORT_OUT=$mn_report" \
  scripts/run_xenium_build_metaneighbor_report.slurm
submit transfer_job --dependency="afterok:$fast_job" \
  --export="ALL,XENIUM_TO_SC_XENIUM=$processed,XENIUM_TO_SC_QUERY_OUT=$sc_query,XENIUM_TO_SC_TRANSFER_OUT=$sc_transfer" \
  scripts/run_xenium_to_sc_broad_transfer.slurm

cancel_started=1
scancel "${blocked_jobs[@]}"
if ! scontrol release "$fast_job"; then
  echo "Blocked jobs canceled, but replacement $fast_job is held. Release it: scontrol release $fast_job" >&2
  exit 1
fi
trap - EXIT
echo "Retried fast chain: merge=$fast_job similarity=$similarity_job MetaNeighbor=$mn_as_job,$mn_sc_job report=$report_job scRNA_transfer=$transfer_job"
echo "Check: squeue -j $(IFS=,; echo "${new_jobs[*]}") -o '%i|%j|%T|%R|%E'"
