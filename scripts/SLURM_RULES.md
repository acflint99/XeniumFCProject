# Slurm Rules

- Start every R process in current Slurm launchers and shell submission helpers with `Rscript --max-ppsize=500000` (or the equivalent option for a direct `R` invocation), including `--list`, `--dry-run`, and inline `-e` calls. This is a runtime safeguard against pointer-protection stack overflow, not an analysis parameter. Keep the option exactly once per invocation; preserve other startup flags. Apply this rule to new/edited launchers and verify with `python3 update_r_launchers_stack_limit.py --check` from scripts/. Leave historical directories untouched.

- Always use the literal HPC username `acflint` in commands, paths, and examples. Do not use `$USER` or substitute another local username.
- Treat `config/cheaha_slurm_partitions.csv` as a dated partition-policy reference and verify it against current Cheaha information before major resource changes. For CPU batch jobs, prefer `express` for requested limits at or below 2 hours, `short` for limits over 2 and at or below 12 hours, `medium` for limits over 12 and at or below 50 hours, and `long` only above 50 hours. Use `interactive` only for interactive sessions; use GPU, large-memory, or hardware-specific partitions only when the workload requires them.
- Higher `priority_tier` values in the dated partition table indicate higher scheduling priority, but fair-share, node features, memory availability, and per-researcher node caps can still control actual start time. Do not shorten a scientifically justified time limit merely to reach a higher-priority partition.
- Verify array bounds, task-to-sample mapping, and concurrency limits against the active manifest or the R driver's `--list` output before submission.
- Review requested memory and time against `slurm_resource_history.psv` and any relevant `sacct` evidence. Exclude Giotto and SpaTrack jobs from this review while they remain out of scope.
- Keep the requested time limit safely above the expected runtime while avoiding unsupported guesses. Explain the evidence and confidence behind resource recommendations.
- Preserve the established project working directory, module setup, `renv` activation strategy, and job/array identifiers in log filenames unless there is a documented reason to change them.
- Never add package installation or `renv::restore()` to the body of a production Slurm job.
- After important jobs complete, suggest collecting `JobID`, `Elapsed`, `State`, `MaxRSS`, `ReqMem`, `AllocCPUS`, and `ExitCode` with `sacct` so future requests can be refined.
