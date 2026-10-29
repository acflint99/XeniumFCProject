# Check and resume plot-only backups

Upload `backup_xenium_plots.py` and `run_xenium_plot_backup.slurm` to scripts/.
This is one lightweight CPU job: 1 CPU, 2G memory, express partition, requested
time 2 hours. Expected copying time is 5-60 minutes, low confidence from static
inspection; total file bytes and shared-filesystem speed dominate. Check-only
generally takes under 5 minutes. Both estimates exclude queue wait. Cheaha's
current hardware documentation confirms express allows up to 2 hours:
https://docs.rc.uab.edu/cheaha/hardware/

Only PDF, PNG, JPG/JPEG, TIF/TIFF and SVG files under `outputs/xenium` are
selected. Source files stay in place; RDS/CSV data files are not backed up.
The destination preserves paths such as `outputs/xenium/preprocess/...`.

By default the script checks/resumes the most recently modified directory
matching `plot_backups/before_fixed_qc.*`, the pattern used by the earlier
`cp --parents -p` command. It prints the selected path. Override this selection
with `PLOT_BACKUP_DIR=plot_backups/EXACT_DIRECTORY`. Check-only refuses to create
a new backup if none is found. Copy mode creates a new unique folder when none
exists. No existing destination file is overwritten.

```bash
cd /home/acflint/R/Projects/XeniumFCProject
mkdir -p logs
sbatch --export=ALL,PLOT_BACKUP_CHECK_ONLY=true scripts/run_xenium_plot_backup.slurm
```

Use the returned job ID to inspect `logs/Xen_plot_backup_JOBID.out`, which
reports total/matched/missing/conflicting files and the fraction of bytes
already matched. The comparison is size plus modification time within one
second, not a checksum comparison. The previous `cp -p` preserves this metadata.
While the original copy is still active, run only checks. A file being written
can appear as a conflict; do not launch a second writer into that backup.

Once the original copy has finished or has been stopped, resume missing files:

```bash
sbatch --export=ALL,PLOT_BACKUP_CHECK_ONLY=false scripts/run_xenium_plot_backup.slurm
```

To explicitly select a previous destination, add `PLOT_BACKUP_DIR` to the same
export list, or export it in the submitting shell before the command.
Progress is printed every 30 seconds during copying (and at start/completion),
including progress within large files. Each copy run writes a unique status CSV.
Existing differing files are preserved and flagged as conflicts. These may be
incomplete earlier copies or valid older plot versions; inspect them before
deciding what to do. The job still copies missing files but exits nonzero if
unresolved conflicts remain, and no completion marker is written.

Successful copy runs print `BACKUP COMPLETE` and write a unique
`BACKUP_COMPLETE_*.txt`. Source changes detected during copying stop completion.
Interrupted temporary copies end in `.partial.<id>` and are never published as
completed files. Repeated check-only runs are read-only. A plot-only backup
cannot restore analysis RDS objects after the intended QC rerun replaces them.
