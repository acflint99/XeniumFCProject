# Validation Rules

- After editing R code, parse every changed R script before handoff. A syntax parse is expected to take under 10 seconds per script and does not establish scientific correctness.
- Run the most relevant supported `--dry-run` after syntax checks. State whether it only inspects paths or loads large RDS objects, and provide an estimated runtime before recommending or running it.
- After changing configuration or manifests, run `Rscript validate_config.R`; use `--check-files` on the HPC when referenced project inputs are available. The structural check is expected to take under 1 minute; full file checking is filesystem-dependent and must be estimated separately.
- Validate changed Slurm launchers with `bash -n`, expected to take under 5 seconds per file, and inspect every `#SBATCH` directive and invoked R command.
- Use stage-specific validation scripts or output manifests after completed jobs. Do not run a full expensive analysis merely as a test without explicit authorization.
- Treat local checks as lightweight validation. Run memory-intensive Seurat/Xenium stages on the HPC unless the user explicitly requests and authorizes a local run.
