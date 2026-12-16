#!/usr/bin/env bash
# Switch the still-pending December 11 full rebuild to the validated label-only
# refresh. Run from the Cheaha project root. No analysis output is overwritten.
# --plan is read-only. --submit handles a pending old merge; --switch-running
# handles a running one. Both queue replacements before canceling old jobs.
set -euo pipefail

cd /home/acflint/R/Projects/XeniumFCProject

mode="${1:---plan}"
if [[ "$#" -gt 1 || ( "$mode" != "--plan" && "$mode" != "--submit" && "$mode" != "--switch-running" ) ]]; then
  echo "Usage: bash scripts/submit_fast_relabel_pipeline.sh [--plan|--submit|--switch-running]" >&2
  exit 2
fi

vz_job=41740383
science_job=41740346
old_jobs=(41740384 41740385 41740386 41740387 41740388 41740389 41740390)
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
    echo "Protected fast-path output already exists: $output" >&2
    exit 1
  fi
done

# Refuse to switch after an old job begins. Array jobs may be printed as a
# compressed row or as individual tasks; every reported state must be PENDING.
old_merge_state=$(squeue -h -j "${old_jobs[0]}" -o '%T')
case "$mode:$old_merge_state" in
  --plan:PENDING|--plan:RUNNING|--submit:PENDING|--switch-running:RUNNING) ;;
  *) echo "Old merge ${old_jobs[0]} is '$old_merge_state'; mode $mode cannot switch it." >&2; exit 1 ;;
esac
for job in "${old_jobs[@]:1}"; do
  states=$(squeue -h -j "$job" -o '%T')
  if [[ -z "$states" || -n "$(printf '%s\n' "$states" | grep -v '^PENDING$' || true)" ]]; then
    echo "Old job $job is missing or no longer entirely PENDING; no switch made." >&2
    exit 1
  fi
done
for job in "$vz_job" "$science_job"; do
  state=$(sacct -X -j "$job" --format=State -n -P | sed -n '1p' | sed 's/ .*//')
  case "$state" in
    RUNNING|PENDING|COMPLETED) ;;
    *) echo "Prerequisite $job has state '$state'; no switch made." >&2; exit 1 ;;
  esac
done

echo "VZ relabel: $vz_job; Science extract: $science_job"
echo "Old merge ${old_jobs[0]}: $old_merge_state"
echo "New label-only merge: $root (estimated 30–90 min, 4-hour limit)"
echo "New similarity: $similarity_out; MetaNeighbor: $mn_out; report: $mn_report"
echo "New scRNA transfer: $sc_transfer; uses refreshed processed object $processed"
echo "Superseded pending jobs: ${old_jobs[*]}"
if [[ "$mode" == "--plan" ]]; then
  if [[ "$old_merge_state" == "PENDING" ]]; then
    echo "Plan only. Run with --submit to switch the pending chain."
  else
    echo "Plan only. Run with --switch-running to replace the running full merge."
  fi
  exit 0
fi

# Hold whichever merge is pending. A replacement for a running merge is also
# submitted held, so it cannot compete for quota before the old job is canceled.
held_old=0
if [[ "$mode" == "--submit" ]]; then
  scontrol hold "${old_jobs[0]}"
  held_old=1
fi
new_jobs=()
cancel_started=0
recover() {
  status=$?
  if [[ "$status" -ne 0 && "$cancel_started" -eq 0 ]]; then
    if [[ "${#new_jobs[@]}" -gt 0 ]]; then scancel "${new_jobs[@]}" || true; fi
    if [[ "$held_old" -eq 1 ]]; then scontrol release "${old_jobs[0]}" || true; fi
    echo "Replacement submission failed; new jobs canceled and original chain remains active." >&2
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

fast_hold=()
if [[ "$mode" == "--switch-running" ]]; then fast_hold=(--hold); fi
submit fast_job "${fast_hold[@]}" --dependency="afterok:$vz_job" scripts/run_xenium_vz_rl_refresh_merge_labels.slurm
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

# All replacements now exist. Cancel dependents first, with the held merge last.
cancel_started=1
scancel "${old_jobs[@]:1}" "${old_jobs[0]}"
if [[ "$mode" == "--switch-running" ]]; then
  if ! scontrol release "$fast_job"; then
    echo "Old chain canceled but fast merge $fast_job is still held; release it with: scontrol release $fast_job" >&2
    exit 1
  fi
fi
trap - EXIT
echo "Switched to fast jobs: merge=$fast_job similarity=$similarity_job MetaNeighbor=$mn_as_job,$mn_sc_job report=$report_job scRNA_transfer=$transfer_job"
echo "Check: squeue -j $(IFS=,; echo "${new_jobs[*]}") -o '%i|%j|%T|%R|%E'"
