#!/usr/bin/env bash
# Switch the still-pending December 11 full rebuild to the validated label-only
# refresh. Run from the Cheaha project root. No analysis output is overwritten.
# --plan is read-only; --submit holds the old merge, queues replacements, then
# cancels only the seven named superseded jobs after all replacements are queued.
set -euo pipefail

cd /home/acflint/R/Projects/XeniumFCProject

mode="${1:---plan}"
if [[ "$#" -gt 1 || ( "$mode" != "--plan" && "$mode" != "--submit" ) ]]; then
  echo "Usage: bash scripts/submit_fast_relabel_pipeline.sh [--plan|--submit]" >&2
  exit 2
fi

vz_job=41740383
science_job=41740346
old_jobs=(41740384 41740385 41740386 41740387 41740388 41740389 41740390)
root=outputs/xenium/vz_rl/nonspatial/relabel_20261210_metadata_only
query="$root/03_merged/rds/Xenium_VZRL_merged.rds"
processed="$root/04_processed/rds/Xenium_VZRL_processed.rds"
science_cache=outputs/references/ScienceBraunFC/original_cerebellum_9to15_counts
similarity_out=outputs/xenium/reference_similarity_relabel_20261211_fast
mn_out=outputs/xenium/metaneighbor_original_relabel_20261211_fast
mn_report=outputs/xenium/metaneighbor_original_relabel_20261211_fast_combined_report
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
for job in "${old_jobs[@]}"; do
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
echo "New label-only merge: $root (estimated 30–90 min, 4-hour limit)"
echo "New similarity: $similarity_out; MetaNeighbor: $mn_out; report: $mn_report"
echo "New scRNA transfer: $sc_transfer; uses refreshed processed object $processed"
echo "Superseded pending jobs: ${old_jobs[*]}"
if [[ "$mode" == "--plan" ]]; then
  echo "Plan only. Run with --submit to queue replacements and cancel the old pending chain."
  exit 0
fi

# Hold the old merge before submitting. If submission fails, remove only new
# jobs and release the old merge so the original dependency chain remains usable.
scontrol hold "${old_jobs[0]}"
new_jobs=()
cancel_started=0
recover() {
  status=$?
  if [[ "$status" -ne 0 && "$cancel_started" -eq 0 ]]; then
    if [[ "${#new_jobs[@]}" -gt 0 ]]; then scancel "${new_jobs[@]}" || true; fi
    scontrol release "${old_jobs[0]}" || true
    echo "Replacement submission failed; new jobs canceled and original merge released." >&2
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

submit fast_job --dependency="afterok:$vz_job" scripts/run_xenium_vz_rl_refresh_merge_labels.slurm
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
trap - EXIT
echo "Switched to fast jobs: merge=$fast_job similarity=$similarity_job MetaNeighbor=$mn_as_job,$mn_sc_job report=$report_job scRNA_transfer=$transfer_job"
echo "Check: squeue -j $(IFS=,; echo "${new_jobs[*]}") -o '%i|%j|%T|%R|%E'"
