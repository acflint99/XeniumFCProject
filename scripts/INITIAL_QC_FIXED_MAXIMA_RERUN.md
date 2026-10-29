# Approved fixed expression maxima and rerun

Approved 2026-10-27: retain `nCount_Xenium <= 2000` and
`nFeature_Xenium <= 1000`, with inclusive boundaries. The values are read from
`qc.max_transcripts` / `qc.max_features` in the active configuration. Lower
MAD/floor rules, area 15 through its sample 99th percentile, controls <=5%,
normalization, dimensions, resolutions, and seeds are unchanged.

The audit for GZFB_1_X_G predicted 41,069 retained cells versus the prior 40,828
(241 recovered, no newly excluded). This is a useful first-sample check, not a
guarantee for other samples. A fixed maximum can tighten the previous filter in
samples whose original percentile was higher. The area filter still excludes
some large cells. No production outputs were regenerated locally.

## Transfer these changed files

- `config/config.yml`
- `R/config.R`
- `xenium_preprocess_02_qc_cells.R`
- `xenium_preprocess_single_slides.R`
- `xenium_preprocess_split_slides.R`
- `run_xenium_preprocess_single_slides.slurm`
- `run_xenium_preprocess_split_slides.slurm`
- `test_initial_qc_maxima.R`
- `README.md`
- `INITIAL_QC_FIXED_MAXIMA_RERUN.md`
- `submit_updated_references_to_merges.sh`

The config loader prefers project-root `config/config.yml` over
`scripts/config/config.yml`. Update the active file as well as the uploaded
scripts copy if the HPC checkout has both; review the diff to preserve other
settings. Do not replace sample manifests or review decisions.

## Preflight and restart from saved crops

Use the established HPC working directory and R/renv environment:

```bash
cd /home/acflint/R/Projects/XeniumFCProject
module purge
module load rc-base
module load R/4.4.1-foss-2023b

Rscript --max-ppsize=500000 scripts/validate_config.R
Rscript --max-ppsize=500000 scripts/xenium_preprocess_single_slides.R --list
Rscript --max-ppsize=500000 scripts/xenium_preprocess_split_slides.R --list
Rscript --max-ppsize=500000 scripts/xenium_preprocess_single_slides.R --from-cropped --dry-run 8
```

Structural validation and each list/path-only dry-run should take under one
minute, including startup (low confidence if renv discovery or filesystem is
slow). `--dry-run` reads no RDS files. Current mappings are 25 single-layout
tasks and 16 split-layout tasks, 41 samples total. GZFB_1_X_G is single-layout
task 8; these maps differ from the combined audit's map. Recheck both lists
before submitting. Each job repeats its path preflight before processing.

`--from-cropped` reads the existing `01_cropped/rds/<sample>_CB.rds`, validates
its cell IDs against its original crop list, then reruns QC and baseline
normalization/PCA/UMAP/neighbors/clustering. The cropped RDS and cropped plot
are excluded from the write set. The small crop-list CSV must still exist.
The default mode still runs the original raw-import/crop workflow.

Existing QC and clustered files are refused unless `--overwrite` is explicitly
enabled. The user's backup scope is plots only: use [PLOT_BACKUP.md](PLOT_BACKUP.md)
to check/resume the previous plot copy before intentionally replacing derived
outputs. RDS objects are not included in that backup and cannot be restored
from it. No backup, replacement, or job submission is performed by editing code.

After those outputs have been preserved and replacement is intended, start
with one sample using the existing launcher (the command-line array overrides
its default array):

```bash
sbatch --array=8 \
  --export=ALL,SINGLE_PREPROCESS_FROM_CROPPED=true,SINGLE_PREPROCESS_OVERWRITE=true \
  scripts/run_xenium_preprocess_single_slides.slurm
```

Review its `*_QC_thresholds.txt`, saved thresholds, counts, logs, and completed
clustered outputs before expanding. For GZFB_1_X_G expect the audited 41,069
retained cells if the same crop and other inputs are used. The prior audit
is a baseline report and is not overwritten or automatically updated.

After the first sample succeeds, the full rerun can submit the two layout
arrays. To avoid repeating task 8, the single-layout command below excludes it:

```bash
sbatch --array=1-7,9-25%3 \
  --export=ALL,SINGLE_PREPROCESS_FROM_CROPPED=true,SINGLE_PREPROCESS_OVERWRITE=true \
  scripts/run_xenium_preprocess_single_slides.slurm
sbatch --array=1-16%3 \
  --export=ALL,SPLIT_PREPROCESS_FROM_CROPPED=true,SPLIT_PREPROCESS_OVERWRITE=true \
  scripts/run_xenium_preprocess_split_slides.slurm
```

These commands intentionally replace existing QC and baseline processing
outputs. They are suggested HPC commands, not actions already performed.
If the manifest changes, derive the bounds again; do not reuse these examples.
Separate layout arrays may together run six heavy tasks, subject to scheduler
and memory availability. Preserve the existing resource requests until the
first completed sample provides better elapsed/MaxRSS evidence.

## Downstream invalidation and review gates

Regenerate the production resolution-5 outputs from the NEW baseline graph,
then all three Xenium label transfers, consensus, Unknown review/application,
routing, VZ/RL/residual subsets, integration/QC/subclusters, per-sample mapped
labels, combined labels, both merges, and dependent analyses/figures. The
reference preparations themselves do not need rerunning solely for Xenium QC.
Do not combine newly processed samples with stale downstream outputs.

Even retained cells can change embedding, neighbors, cluster membership, and
cluster-based labels. Old Unknown and regional QC/identity decisions keyed by
cluster number are review evidence only; they must not be blindly reapplied.
The existing `UPDATED_REFERENCES_TO_MERGES.md` describes the downstream review
gates. Its submitter now also supports the `preprocess` phase and the explicit
`QC_RERUN_REUSE_REFERENCES=true` mode described below. The original reference
refresh behavior remains the default for runs without that mode. No chain is
submitted by editing these scripts.

## Dependency-managed QC restart through annotation and later phases

Upload the updated `submit_updated_references_to_merges.sh` as well as the
QC files above. Use the same established HPC module setup. Complete the
plot-only backup before submission; these commands intentionally replace
existing results, including derived RDS objects, via native overwrite switches.

```bash
export REFERENCE_REFRESH_RUN_ID="qc_fixed_2000_1000_$(date +%Y%m%d_%H%M%S)"
export QC_RERUN_REUSE_REFERENCES=true
echo "$REFERENCE_REFRESH_RUN_ID"

bash scripts/submit_updated_references_to_merges.sh preprocess --dry-run
bash scripts/submit_updated_references_to_merges.sh preprocess --submit
```

Retain this run ID across sessions and all later phases. Preprocessing submits
the manifest-derived single-layout array (currently 25 tasks at concurrency 3)
and split-layout array (16 at 3), then a 41-task resolution-5 array at concurrency
4 with `afterok` dependencies on BOTH preprocessing arrays. Existing crops are
read, not overwritten. The helper records every submission with expected task
counts in `outputs/reference_label_refresh_runs/<run_id>/jobs.tsv`; the new
`config_preprocess.yml` and `samples_preprocess.csv` record its inputs.

After all three jobs/arrays complete successfully, inspect the first-sample
threshold/count report and accounting, then continue:

```bash
bash scripts/submit_updated_references_to_merges.sh annotation --dry-run
bash scripts/submit_updated_references_to_merges.sh annotation --submit
```

The reuse mode requires every recorded preprocessing task to be COMPLETED with
exit 0:0 and the same config/manifest snapshot. It validates the EXISTING
prepared reference RDS files, without running their preparation scripts. It
then queues three reference-transfer arrays -> fresh consensus -> report
pages/merge, broad-score/calibration evidence, and Unknown QC/marker evidence.
It stops for fresh broad-threshold and Unknown QC decisions.

After updating those reviewed decisions for the NEW clusters:

```bash
bash scripts/submit_updated_references_to_merges.sh regions --dry-run
bash scripts/submit_updated_references_to_merges.sh regions --submit
```

This stops at fresh VZ/RL/residual QC review. After making those decisions, set
`VZ_QC_REMOVE_CLUSTERS`, `RL_QC_REMOVE_CLUSTERS`, and `RESIDUAL_QC_ACTION` from
the new review, then use `postqc --dry-run` / `postqc --submit`. After approving
new subcluster labels, use `merges --dry-run` / `merges --submit`. Exact decision
formats and provenance requirements are in `UPDATED_REFERENCES_TO_MERGES.md`;
do not copy previous cluster IDs or assume a no-removal decision.

All helper preflights inspect paths, small tables and task maps, not RDS data;
allow about 1-3 minutes per phase (low confidence; renv startup/filesystem can
extend this). In reuse mode later-phase preflight also queries `sacct` for prior
job completion. Runtime ranges below apply to the submitted analysis. Existing
launcher resource requests are preserved. The next phase refuses to proceed on
failed/incomplete prior tasks, changed config/manifest, or repeated submission
of an already recorded phase. Active conflicting preprocessing and downstream
jobs also block submission. Recover a failed stage individually after review;
do not simply choose a new run ID while the original run is active.

Rollback requires restoring the old configuration/scripts and their matching
derived output snapshot together. Changing config back alone cannot restore
earlier cell sets or cluster identities.

## Runtime estimates (excluding queue waits and human review)

| Work | Expected runtime | Evidence and limits |
|---|---|---|
| Saved-crop QC plus baseline PCA/UMAP/graph/clustering | 20-90 min/sample; GZFB_1_X_G also use this range initially | Low confidence: static inspection, 42,429 cells for the audited sample, plotting and RDS I/O; no matching completed stage in resource history |
| All saved-crop preprocessing | About 3-14 h with both layout arrays sustaining 3 tasks each (6 total); about 5-23 h if the two arrays run sequentially | 25 tasks = 9 waves, 16 tasks = 6 waves; worst-case equal task durations, excluding queue wait and first-sample review |
| Production resolution-5 clustering | About 3-15 min/task, 0.5-3 h for 41 tasks at the existing concurrency 4 | Low confidence; existing saved-SNN workflow estimates, requested limit 1 h/task |
| Three-reference transfer plus consensus/report application | About 4-23 h after clustering | Transfers 8-50 min/task, each 41-task reference array at 3 concurrent tasks (three references may overlap); consensus/report application 15-90 min/sample at 6; related historical transfers averaged 19-20 min |
| Entire downstream regeneration through regional reviews and merges | Budget roughly 2-5 days of active computation overall, not just the QC step | Very low confidence; scope and fresh review decisions matter. Prior VZ post-QC alone took 6 h 13 min and RL 3 h 32 min; multiple integration/stability/merge steps remain. See downstream guide for stage ranges |

The preprocessing launchers still request **12 hours per task**, 200G, and 8
CPUs, with their existing partition/module/working directory unchanged. That
time limit is a ceiling, not the expected duration. No resource-policy changes
are made here. The baseline preprocessing estimates require measurement on the
first sample; the supplied successful audit log has no elapsed measurement.

After completion, collect accounting to refine the estimates:

```bash
sacct -j JOBID --format=JobID,Elapsed,State,MaxRSS,ReqMem,AllocCPUS,ExitCode
```

## Lightweight validation

Changed R files must parse (<10 seconds each), the synthetic boundary checks
take <10 seconds, `validate_config.R` should take <1 minute, and `bash -n`
takes <5 seconds/launcher. Run `validate_config.R --check-files` on HPC when
inputs are available (estimate 1-5 minutes, filesystem-dependent, low confidence).
Local checks do not establish scientific correctness. No package changes or
renv snapshot are required solely for this analysis-code change.

## Git checkpoint for the dependency-managed restart

On Cheaha, after transferring and reviewing the updated submitter and guides:

```bash
files=(scripts/submit_updated_references_to_merges.sh
       scripts/INITIAL_QC_FIXED_MAXIMA_RERUN.md scripts/README.md)
git status --short
git diff --stat HEAD -- "${files[@]}"
git add -- "${files[@]}"
git commit --only -m "Add dependency-managed Xenium QC restart with reference reuse" -- "${files[@]}"
```

The explicit file list leaves other staged changes out of this commit. Review
any earlier changes in these same files before committing their full contents.
