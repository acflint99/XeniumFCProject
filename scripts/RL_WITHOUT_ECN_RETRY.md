# Protected RL sensitivity rerun without eCN

This is a **new sensitivity cohort**, not a change to the active RL definition.
Stage 1 excludes only cells whose existing `consensus_label` is exactly `eCN`.
It retains the existing RL, Granule, UBC, and reviewed `route_rl` Unknown cells.
The active configuration and all existing `outputs/xenium/rl/` files are left
unchanged.

All new artifacts are isolated under:

```text
outputs/xenium/rl_variants/without_ecn/
```

The Stage-1 provenance and Stage-2 merge manifest record the variant ID and
the excluded broad label.  A variant merge cannot be used by the production
Stage-3 path, and the variant Stage-3 path will not accept an untagged or
different-variant merge manifest.

## Preflight and submission

Run from the HPC project root, using the active 41-row manifest.  These
preflights only inspect configuration and paths; they do not load a large RDS.
They should each finish in under one minute.

```bash
cd /home/acflint/R/Projects/XeniumFCProject
module purge
module load rc-base
module load R/4.4.1-foss-2023b

Rscript --max-ppsize=500000 scripts/xenium_rl_01_subset_samples.R --analysis-id=without_ecn --exclude-ecn --dry-run 1
Rscript --max-ppsize=500000 scripts/xenium_rl_02_merge_samples.R --analysis-id=without_ecn --dry-run
Rscript --max-ppsize=500000 scripts/xenium_rl_03_integrate.R --analysis-id=without_ecn --dry-run
```

Submit each stage only after the prior stage completes and its output manifest
has been reviewed:

```bash
RL_ANALYSIS_ID=without_ecn RL_EXCLUDE_ECN=true sbatch scripts/run_xenium_rl_01_subset_samples.slurm
RL_ANALYSIS_ID=without_ecn sbatch scripts/run_xenium_rl_02_merge_samples.slurm
RL_ANALYSIS_ID=without_ecn sbatch scripts/run_xenium_rl_03_integrate.slurm
```

The Stage-1 launcher retains the manifest-derived 41-task array and concurrency
four.  Estimated runtime is 5–20 minutes per task and about 1–4 hours overall
at that concurrency, excluding queue time (low confidence; static inspection
and saved-object I/O dominate).  The pooled merge is estimated at 30–120
minutes.  The integrated Stage 3 job is estimated at 4–10 hours, based on the
827k-cell cohort's observed post-QC Harmony/UMAP/clustering history; its
24-hour medium-partition limit is a ceiling, not the estimate.

After Stage 3, compare its resolution 0.5/0.8/1 UMAPs with the current RL
figures, then inspect its eCN-exclusion provenance and sample counts before
deciding whether to run new QC and subcluster review.  Do not reuse the current
RL QC decision or approved subcluster labels: their cluster IDs and partitions
are specific to the current eCN-inclusive object.

## Complete the eCN-excluded branch

Stages 4–9 accept the same `RL_ANALYSIS_ID=without_ecn` environment value and
stay below the variant root.  Stage 4 starts in review mode; it does **not**
reuse the production removal decision.  Its expected runtime is 10–30 minutes
(based on the 14-minute 41-sample production QC decision).  After inspecting
the QC evidence, explicitly record either `none` or the newly approved variant
cluster IDs.  Do not use production cluster numbers.

```bash
RL_ANALYSIS_ID=without_ecn sbatch scripts/run_xenium_rl_04_review_qc.slurm

# Only after reviewing the new Stage-4 evidence; this example records no removals.
RL_ANALYSIS_ID=without_ecn RL_QC_MODE=apply RL_QC_REMOVE_CLUSTERS=none \
  sbatch scripts/run_xenium_rl_04_review_qc.slurm
```

Stage 5 is expected to take 15–45 minutes when no cells are removed because it
reuses the reviewed Stage-3 graph and clusters.  If any cells are removed, it
will reintegrate and is estimated at 2–4 hours based on the prior 827k-cell
post-QC run.  Both estimates exclude queue time.

```bash
RL_ANALYSIS_ID=without_ecn sbatch scripts/run_xenium_rl_05_reintegrate_post_qc.slurm
RL_ANALYSIS_ID=without_ecn RL_SUBCLUSTER_MODE=review \
  sbatch scripts/run_xenium_rl_06_annotate_subclusters.slurm
```

The Stage-6 review is expected to take 15–45 minutes (the previous review took
12 minutes); it creates a blank, source-bound approval template.  Review its
UMAP, top markers, focused DotPlots, and replicate-aware evidence.  Copy the
template to the variant review location, fill every cluster label and note, and
mark every row approved.  `eCN` is prohibited as a label in this branch.

```bash
mkdir -p scripts/reviews/RL_variants/without_ecn
cp outputs/xenium/rl_variants/without_ecn/06_subclusters/tables/Xenium_RL_Subcluster_Label_Approval_Template_Res0.8.csv \
  scripts/reviews/RL_variants/without_ecn/RL_subcluster_labels_Res0.8.csv

# Edit scripts/reviews/RL_variants/without_ecn/RL_subcluster_labels_Res0.8.csv,
# then submit only after all labels are reviewed and approved.
RL_ANALYSIS_ID=without_ecn RL_SUBCLUSTER_MODE=apply \
  sbatch scripts/run_xenium_rl_06_annotate_subclusters.slurm
```

After the Stage-6 application completes, map labels back to the whole-tissue
sample objects and render the variant reports.  Mapping is estimated at
20–60 minutes; Stage-8 reports are estimated at 5–20 minutes per sample,
about 1–4 hours at array concurrency four; Stage-9 counts are estimated at
10–45 minutes.  All estimates exclude queue time and are low-to-moderate
confidence where no matching variant job history exists.

```bash
RL_ANALYSIS_ID=without_ecn sbatch scripts/run_xenium_rl_07_map_to_samples.slurm
RL_ANALYSIS_ID=without_ecn sbatch scripts/run_xenium_rl_08_plot_samples.slurm
RL_ANALYSIS_ID=without_ecn sbatch scripts/run_xenium_rl_09_plot_counts.slurm
```
