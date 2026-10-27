# Initial Xenium upper-QC sensitivity audit

`xenium_preprocess_02b_audit_upper_qc.R` reviews initial QC without changing
thresholds, cell membership, annotations, or existing outputs. It reads one
manifest sample per process, using the cropped Seurat RDS, initial-QC RDS,
cerebellar crop list, and raw Xenium `cells.csv.gz` or `cells.csv`.

Run on HPC in the established R 4.4.1/project renv environment. Expected runtime
is 2-15 minutes per sample, low confidence from static inspection: two RDS
reads, sparse matrix summaries, raw-table loading, and plotting dominate.
Measure the first sample's elapsed time and memory before expanding the run.
No Slurm launcher or resource request is added by this change.

## First sample

From `/home/acflint/R/Projects/XeniumFCProject`, inside an existing suitable HPC
allocation with the project's usual module setup and renv activation:

```bash
Rscript --max-ppsize=500000 scripts/xenium_preprocess_02b_audit_upper_qc.R --list
Rscript --max-ppsize=500000 scripts/xenium_preprocess_02b_audit_upper_qc.R \
  --sample GZFB_1_X_G --dry-run
Rscript --max-ppsize=500000 scripts/xenium_preprocess_02b_audit_upper_qc.R \
  --sample GZFB_1_X_G --max-counts 2000 --max-features 1000 --review-n 30
```

`--list` and `--dry-run` take under a minute and only read configuration/small
manifests and inspect paths; neither loads RDS objects or writes outputs. The
live manifest determines task mapping (`--task N` is an alternative to
`--sample ID`). Do not reuse the single-slide or split-slide array indices.

The fixed maxima above are a comparison scenario, not an approved QC policy.
All scenarios retain the stored lower, cell-area, and control bounds. The third
scenario removes only the expression upper bounds, providing a ceiling on how
many cells could be recovered by changing those two limits alone.

Use `--markers GENE1,GENE2,...` to choose descriptive markers. The default is
`CALB1,PAX2,ATOH1,NEUROD1,SOX2,SLC1A3,PDGFRA,AIF1,PECAM1`; absent panel markers
are reported as unavailable, not zero. No cell identities are inferred.

## Reports and review

Outputs are created under
`outputs/xenium/preprocess/02b_upper_qc_audit/<sample>/`:

- `scenarios.csv`: retained, recovered, and newly excluded counts for current,
  fixed-maxima, and no-expression-upper scenarios. Always inspect both recovered
  and newly excluded counts; a fixed limit can tighten QC in some samples.
- `failures.csv`: overlapping individual failure counts and exclusive combinations.
- `cells.csv.gz`: all pre-QC metadata and cell IDs plus `audit_` columns for flags,
  raw centroid coordinates, transcript density, available nuclear morphology,
  and selected marker raw counts.
- `spatial_and_distributions.pdf`: each failure reason separately, upper-expression-only
  failures, counts versus features, and grouped morphology distributions.
- `review_cells.csv` and `review_template.csv`: up to 30 upper-expression-only
  candidates covering evenly spaced severity ranks, paired with their nearest
  currently passing cells. Open these IDs in the matching acquisition in Xenium
  Explorer and inspect nuclei, boundaries, and transcripts. The CSV is a review
  list, not an automatic Explorer import or an applied QC decision.
- `marker_summary.csv`, `morphology_summary.csv`, `thresholds.csv`,
  `parameters.txt`, and `provenance.csv`: descriptive evidence and input provenance.
- `COMPLETE.txt`: written last; a directory without it is an incomplete audit.

Selection is deterministic, with no stochastic analysis. Controls may repeat
and are spatial neighbors, not expression-matched controls; review distances
before interpreting them. The selection is deliberately spread across severity,
so its artifact fraction must not be treated as an unbiased prevalence estimate.
If no cells fail exclusively for upper expression, the review tables contain
headers only, with an explicit warning.

Raw centroid coordinates are in micrometers; their plot orientation can differ
from the existing Seurat figures. Missing nuclear fields are explicitly
unavailable. Missing entries in optional `nucleus_area`/`nucleus_count` columns
remain NA, with a warning and per-group available/missing counts in
`morphology_summary.csv`. Medians and multiple-nuclei fractions use observed
entries only; unavailable entries are never interpreted as zero. All-missing
columns are supported. Raw NaN in these two optional nuclear fields is explicitly
converted to NA, with a warning, per-cell `audit_nucleus_area_was_nan` /
`audit_nucleus_count_was_nan` flags, and group/parameter counts preserving provenance.
Numeric text is parsed strictly; malformed text,
negative/infinite values, and fractional nucleus counts still stop the audit
with cell IDs and example values. Required centroids, cell areas, and QC metrics
must remain complete and valid. Missing control
assays reproduce the production zero contribution solely to reconcile existing
QC; their absence is not evidence of low background. Marker raw counts and
detection fractions depend on total transcript counts and cannot alone prove
identity or segmentation validity.

The audit fails on duplicate/unmatched cell IDs, crop-list mismatch, raw versus
cropped cell-area disagreement, or stored thresholds that do not reproduce the
exact initial-QC retained cell set and metrics. Resolve these provenance problems
before interpreting a cutoff comparison.

Existing sample output directories are always refused. For a second scenario,
choose a fresh report root, for example `--output-dir
outputs/xenium/preprocess/02b_upper_qc_audit_alternative`. Paths are relative to
the project root unless absolute. There is no overwrite option.

This audit makes no downstream outputs stale. Actually changing initial QC later
would require regenerating affected QC, clustering, transfer/consensus, and
regional outputs under a separately reviewed plan.

## Lightweight validation

Parsing each changed R file should take under 10 seconds; synthetic logic checks
should also take under 10 seconds. Neither establishes scientific correctness:

```bash
Rscript --max-ppsize=500000 -e 'parse("scripts/xenium_preprocess_02b_audit_upper_qc.R"); parse("scripts/test_upper_qc_audit.R")'
Rscript --max-ppsize=500000 scripts/test_upper_qc_audit.R
```
