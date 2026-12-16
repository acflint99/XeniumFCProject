# Project Instructions

## Efficient work

- Answer workflow and rules questions from available context; inspect files only when current contents matter. For focused changes, read only relevant files and reuse findings unless they change.
- Keep searches, tool output, and progress updates concise. Batch related remote checks where practical. Run required validation after the final edit; repeat a check only if a later edit affects it or it fails.
- In the first progress update, flag tasks likely to use substantially more credits than a focused edit, such as broad repository reviews, long remote investigations, or repeated analysis of large files. Briefly explain the reason; treat this as a rough forecast, not a measured credit estimate or an automatic pause.
- Use Cheaha only for tasks needing remote inputs, resource history, validation, or an authorized upload. Do not use sub-agents for routine questions, reviews, or focused edits.
- Use portable tools such as `grep`, `find`, `sed`, and `awk`; do not use or recommend `rg`/ripgrep, including on Cheaha.

## Project scope

- Treat `README.md` as the primary guide to workflow order, expected inputs, and expected outputs, while verifying its claims against the current script before making a change.
- Work on current scripts; leave `OLD/` read-only unless the user explicitly requests work there.
- Giotto and SpaTrack are outside the current work scope unless the user explicitly brings them back into scope.
- Prefer focused changes that preserve the established pipeline structure and stable output names.

## Cheaha script uploads

- When an authenticated Cheaha connection is available, upload completed, validated changes to scripts, Slurm launchers, and their required code files directly to the corresponding paths in the Cheaha project checkout as part of the requested work. The user's request to update these files covers this routine upload unless they ask for local-only work or review before transfer.
- Check the remote checkout and target files for independent edits before uploading. Transfer only the files needed for the requested change, preserve unrelated remote edits, and verify the uploaded copies match the validated local versions. Report what reached Cheaha and any conflicts or connection issues that prevented a transfer.
- Treat Slurm submission, Git commits and pushes, and replacement of existing analysis outputs as separate actions subject to their own authorization and project rules.

## Scientific safeguards

- Treat `config/samples.csv` as the authoritative sample manifest. It currently contains 34 biological samples; verify all array bounds and task mappings against the manifest rather than relying only on a hard-coded count.
- Treat `config/config.yml` as the source of truth for stages that have already been migrated to configuration. Do not force unmigrated stages into it without checking the intended scientific workflow.
- Do not change QC thresholds, clustering resolution, dimensionality, integration settings, reference paths or labels, label-transfer thresholds, consensus voting, or VZ/RL identity definitions without explicit user approval.
- Preserve cell IDs, sample IDs, and existing metadata columns. Validate joins for one-to-one or otherwise explicitly intended cardinality before writing outputs.
- Explain the likely scientific effect of any proposed parameter change, including which downstream objects would need to be regenerated.

## Data and output safety

- Use `--list` and/or `--dry-run` before expensive or multi-sample stages when the script supports them.
- Never overwrite, delete, or replace existing RDS files, plots, manifests, or analysis outputs without explicit user authorization. Prefer the script's protected `--overwrite` mechanism after review.
- Do not add raw Xenium data, large RDS objects, generated outputs, or Slurm logs to Git unless the user explicitly requests it and confirms the repository policy.

## Xenium output placement

- For every new or edited Xenium script and Slurm launcher, choose a stage-specific directory under `outputs/xenium/`; do not create a new analysis result directly in `outputs/xenium/`.
- Put reference similarity and MetaNeighbor comparisons under `outputs/xenium/reference_comparison/`; single-cell versus Xenium comparisons and related SC plots under `outputs/xenium/sc/`; and subcluster-label audits, reviews, and troubleshooting under `outputs/xenium/subcluster_label_troubleshooting/`.
- Keep established production and regional stages in their existing directories, including `preprocess/`, `annotation/`, `vz/`, `rl/`, `vz_rl/`, and `residual/`. If a new analysis does not fit an existing category, add an appropriately named subfolder under `outputs/xenium/` and document its purpose in `README.md`.
- Update launcher defaults, downstream input paths, and README examples together when an output location changes. Preserve existing result directories and protected overwrite behavior.

## R and reproducibility conventions

- Use `here::here()` or the project configuration utilities for new project paths instead of adding absolute local or HPC paths.
- Use the existing project `renv` environment and the R version established by the active Slurm launchers. Do not upgrade R or packages implicitly.
- Do not install packages from analysis scripts or Slurm jobs. Report missing dependencies and propose an explicit `renv` workflow.
- Set and document random seeds for stochastic analysis steps when reproducible results are expected.
- Fail early with informative messages when required files, samples, metadata columns, identities, or expected output counts are missing.
- Preserve provenance for important results by recording input paths, parameters, sample/task mappings, and output paths in logs, manifests, or summaries where practical.

## Runtime estimates

- When recommending, creating, editing, reviewing, or asking the user to run R code, an R script, or a Slurm job, give a wall-clock range and its basis. A single line suffices for lightweight checks such as syntax parsing or configuration validation.
- For analyses and jobs, use available `sacct` history, sample or cell count, array size and concurrency, or code inspection. For Slurm arrays, give per-task and approximate total runtime at configured concurrency; exclude queue wait unless estimated and distinguish expected runtime from the requested time limit. Mark weak estimates low-confidence and say what measurement would improve them.

## Validation requirements

- Validate changed R code, configuration, manifests, and Slurm launchers before handoff; use stage-specific checks after jobs. For these tasks, read `VALIDATION_RULES.md` for required checks, runtime expectations, and execution limits.

## Slurm conventions

- For Slurm launchers, submissions, resources, or job reviews, read `SLURM_RULES.md` before changing files or giving advice.

## Code Review Rules

- Flag any change that could silently alter sample-to-array-task mapping, cell filtering or removal, cell/sample identifiers, metadata joins, label-transfer thresholds, consensus-label calculation, VZ/RL identity selection, output filenames, or overwrite behavior.
- For a scientifically meaningful behavior change, identify the affected stage, the downstream outputs that become stale, and a safe validation or rollback path.
- Flag hard-coded sample lists, dated input filenames, absolute paths, and array bounds when a manifest or configuration value should be used instead.
- Treat unexpected missing samples, duplicate cell IDs, unmatched metadata, empty identities, non-finite values, and partial output sets as errors unless the workflow explicitly documents them as acceptable.

## Git and renv follow-up

- Remind the user to make a Git checkpoint after each completed logical change, including small fixes. During longer work, suggest one before moving to an unrelated change; do not repeat the reminder until another validated unit is ready.
- At each checkpoint, inspect `git status` and `git diff` when a checkout is available, run relevant lightweight validation, and provide copy-paste commands with explicit file paths and a focused commit message. If only the Cheaha checkout has Git, clearly identify the commands as commands for the user to run there. Keep backups, generated outputs, and unrelated files out of staging.
- After major package or R-environment changes, suggest `renv::status()` and `renv::snapshot()` when appropriate; do not suggest a snapshot solely for analysis-code changes.
- Clearly distinguish suggested follow-up commands from actions already performed. Never create a Git commit, push changes, or update `renv.lock` without the user's authorization.
