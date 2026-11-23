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
