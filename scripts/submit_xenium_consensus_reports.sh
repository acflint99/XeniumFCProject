#!/usr/bin/env bash
# Plot-only recovery; replaces consensus DotPlots and report caches/PDFs.
# Runtime and setup: UPDATED_REFERENCES_TO_MERGES.md.
set -euo pipefail
if [[ $# -ne 1 || ( $1 != --dry-run && $1 != --submit ) ]]; then
  echo "Usage: bash scripts/submit_xenium_consensus_reports.sh --dry-run|--submit" >&2
  exit 2
fi
mode=$1
cd /home/acflint/R/Projects/XeniumFCProject
export RENV_CONFIG_SANDBOX_ENABLED=FALSE
export RENV_CONFIG_NAMESPACES_CHECK=FALSE
export RENV_CONFIG_SYNCHRONIZED_CHECK=FALSE
active=$(squeue -h -u acflint -o '%j' | awk '/^Xen_res5_(all_w2of3|w2of3_pages|w2of3_merge)$/')
[[ -z $active ]] || { printf 'Wait for active jobs:\n%s\n' "$active"; exit 2; }
report_map=$(Rscript --max-ppsize=500000 scripts/xenium_annotate_03d_plot_report.R --all-samples-res5 --weighted-2of3 --list)
apply_map=$(Rscript --max-ppsize=500000 scripts/xenium_annotate_03_apply_consensus.R --all-samples-res5 --weighted-2of3 --list)
count_map() {
  awk -F '\t' '$1 ~ /^[0-9]+$/ {n++; if ($1 != n || $2 == "") bad=1} END {if (!n || bad) exit 2; print n}'
}
n=$(printf '%s\n' "$apply_map" | count_map)
pages_n=$(printf '%s\n' "$report_map" | count_map)
[[ $n -eq $pages_n ]] || { echo 'Report/annotation task counts differ'; exit 2; }
printf '%s\n' "$report_map"
Rscript --max-ppsize=500000 scripts/xenium_annotate_03d_plot_report.R --all-samples-res5 --weighted-2of3 --dry-run
for task in $(seq 1 "$n"); do
  result=$(Rscript --max-ppsize=500000 scripts/xenium_annotate_03_apply_consensus.R --all-samples-res5 --weighted-2of3 --dotplot-only --dry-run "$task")
  printf '%s\n' "$result"
  [[ $result == *"DRY-RUN PASS"* && $result != *"DRY-RUN FAIL"* ]] || exit 2
done
[[ $mode == --submit ]] || { echo 'DRY-RUN complete; no jobs submitted or figures changed.'; exit 0; }
mkdir -p logs
dots=$(sbatch --parsable --array="1-$n%6" --export=ALL,RES5_ALL_W2OF3_DOTPLOT_ONLY=true scripts/run_xenium_annotate_03_apply_consensus_resolution5_all_samples_weighted2of3.slurm)
dots=${dots%%;*}
[[ $dots =~ ^[0-9]+$ ]] || exit 2
pages=$(sbatch --parsable --dependency="afterok:$dots" --array="1-$pages_n%6" --export=ALL,RES5_W2OF3_REPORT_OVERWRITE=true scripts/run_xenium_annotate_03d_plot_report_resolution5_all_samples_weighted2of3.slurm)
pages=${pages%%;*}
[[ $pages =~ ^[0-9]+$ ]] || exit 2
merge=$(sbatch --parsable --dependency="afterok:$pages" --export=ALL,RES5_W2OF3_REPORT_OVERWRITE=true scripts/run_xenium_annotate_03d_plot_report_resolution5_all_samples_weighted2of3_merge.slurm)
merge=${merge%%;*}
[[ $merge =~ ^[0-9]+$ ]] || exit 2
printf 'DotPlots=%s Pages=%s Merge=%s\n' "$dots" "$pages" "$merge"
