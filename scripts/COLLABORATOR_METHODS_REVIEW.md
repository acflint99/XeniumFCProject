# Fetal Cerebellum Xenium Bioinformatics Methods and Review Guide

## Purpose and scope

This document accompanies the project code and README for an independent bioinformatics review of the fetal cerebellum Xenium analysis. It summarizes the active Seurat-based workflow, the scientific decisions encoded in configuration and review tables, and the implementation questions that should be checked in the code.

The active cohort is the 41 biological samples in config/samples.csv. That manifest is the authoritative definition of the cohort and all sample-array task mappings.

The requested review covers Xenium preprocessing, annotation, VZ/RL/residual regional analyses, integrated VZ/RL/residual objects, spatial reports, and reference comparisons. Giotto and SpaTrack are outside the current review scope.

## Suggested handoff bundle

Share a repository revision, not an unversioned copy of selected files, along with:

- this document and README.md;
- config/config.yml, config/samples.csv, and reviewed decision CSVs in config/ and scripts/reviews/;
- active R helpers, R drivers, and Slurm launchers;
- provenance manifests, review tables, validation summaries, and representative figures for completed stages; and
- renv.lock, R version, and Slurm accounting records where available.

Large raw Xenium datasets and RDS files need not be transferred initially if a collaborator can inspect manifests, metadata schemas, provenance records, and representative samples. Full RDS access is needed to audit cell-level filtering, metadata joins, and clustering results.

## Design principles and safeguards

The workflow is designed to preserve cell IDs and sample IDs through all branch-specific and combined stages. It validates joins and regional assignments for overlap and expected cardinality. Existing output files are protected; production drivers generally require an explicit overwrite option before replacement.

Sample enumeration derives from config/samples.csv rather than a hard-coded array bound. Important stages record inputs, settings, sample/task mappings, and output paths in manifests or provenance tables. Reviewed CSVs record human scientific decisions such as QC removal and cluster-to-label maps. The code is intended to reject reuse of old cluster labels after the underlying clustering changes.

Major stochastic stages use fixed seeds. The project default is seed 42 unless a stage documents a different fixed seed.

## Inputs and reference preparation

Each Xenium sample is imported with Seurat LoadXenium. Cerebellum cells are selected from a sample-specific cell-statistics table, with separate handling for multi-sample slides whose shared Xenium directory and sample-specific cell list are recorded in the manifest. Cell-area metadata is retained before QC.

Three published cerebellar references are prepared: Aldinger, Sepp, and Science. Each is harmonized to project cell-type nomenclature, restricted to genes measurable on the Xenium panel, and reprocessed for reference use. This preparation is separate from Xenium annotation so panel restriction, label harmonization, and reference-specific preprocessing can be reviewed independently.

## Per-sample Xenium QC and initial clustering

Each cropped sample is evaluated for Xenium transcript count, detected genes, cell area, and the fraction of blank/control codeword, control probe, and genomic-control counts. The active QC settings are in config/config.yml.

| Metric | Retention rule |
| --- | --- |
| Xenium transcripts | At least max(20, median minus 3 MAD) and at most 2,000 |
| Detected Xenium genes | At least max(10, median minus 3 MAD) and at most 1,000 |
| Cell area | At least 15 and no greater than the sample 99th percentile |
| Control percentage | At most 5 percent |

Thresholds are stored in object metadata. The fixed transcript and feature maxima are approved project settings and should be assessed as biological and technical QC choices, not only as implementation details.

Initial processing uses log normalization with the median transcript count as the scale factor, 2,000 variable features, scaling, 50 principal components, Annoy nearest neighbors over PCs 1–50, Louvain clustering with algorithm 1 at resolution 1.5, and UMAP. A resolution-2.0 analysis exists as a protected pilot; it is not the production default unless separately approved.

## Reference transfer and consensus broad annotation

For the active resolution-5 production workflow, each sample is annotated against Aldinger, Sepp, and Science using reciprocal-PCA anchors. The configured settings are the reference clusters_refined identity, 3,000 variable features, 30 dimensions, a winner mean prediction score of at least 0.4, and a top-two mean-score margin of at least 0.05. The active production mode uses the complete reference.

The three reference results are combined into a cluster-level consensus label. Missing and reference-level Unknown calls are ignored for voting; insufficient support is retained as numbered Unknown groups instead of being force-assigned. Original reference labels are retained as metadata.

A collaborator should assess the panel-gene restriction and reference harmonization, score/margin thresholds, the implications of cluster-level consensus voting, and whether known/unknown handling can remove or relabel cells unintentionally.

## Regional VZ RL and residual analyses

Regional analysis begins from consensus-labelled whole-tissue objects. VZ and RL subsets use configured broad identities. Unknown populations may enter a regional branch only when at least two of the three reference votes agree after collapse to configured VZ, RL, or nonregional categories.

The workflow is:

1. Manifest-driven per-sample subset.
2. Validated incremental merge after removing unnecessary spatial overhead.
3. Normalization, PCA, Harmony integration, UMAP, and clustering.
4. QC review and a reviewed decision to retain all cells or remove specified clusters.
5. Post-QC reintegration, or validated reuse when no removal is approved.
6. Mandatory resolution-stability review and selection, replicate-aware marker evidence, and reviewed subcluster annotation.
7. Mapping refined labels back to each sample.
8. Per-sample spatial reports.
9. Optional count/proportion plots.

Regional integration uses 30 dimensions and 30-neighbor post-QC UMAP/graph settings where configured. Harmony audits quantify sample mixing, biological-label preservation, developmental-stage neighborhood change, and pre/post-neighbor retention. They are diagnostic and do not modify the integrated object.

### Resolution selection and annotation

Resolution stability review is mandatory before labels are applied. It combines clustree-style structure and subsampling stability with marker and replicate evidence. The approved VZ production resolution is 1.0; the approved RL production resolution is 0.8. These settings must be evaluated against their selected post-QC inputs and cannot be inferred from historical maps at another resolution.

Replicate-aware evidence is mandatory for the Stage-6 decision. For each raw regional subcluster, the workflow compares it with other cells from the same biological sample and summarizes effect direction, magnitude, detection contrast, and a sample-level sign test. Positive and anti-marker candidates are ranked separately. Cell-level Wilcoxon tables are retained as descriptive evidence, but their P-values are not treated as biological-replicate inference.

Final cluster-to-label maps are reviewed rather than inferred by one automated classifier. Before application, the code validates the post-QC input, cluster column, cluster set, evidence provenance, and complete cluster coverage. The reviewer should evaluate both the marker logic and whether the provenance checks prevent old cluster numbers being reused after reclustering.

### Residual branch

Cells not assigned to VZ or RL are handled in the residual branch. Residual QC removal decisions and residual subcluster labels are recorded separately in reviewed CSVs. The current label table is bound to the post-QC input with an MD5 and the required post-QC cluster column, which is intended to prevent application to a different object.

Changing either residual review table invalidates residual post-QC outputs, residual labels/maps/reports, and downstream combined objects.

## Combined VZ RL and residual analysis

Mapped VZ, RL, and residual outputs are combined per sample only after their manifests and reviewed inputs pass validation. Every original consensus_label is preserved. Fine regional labels, residual labels, routing provenance, confidence, and annotation status are retained alongside regional_assignment. Overlap among VZ, RL, and residual assignments is treated as an error.

A corrected-broad-label stage adds corrected_broad_label while preserving cell IDs and original labels. It creates inputs for two parallel Stage-3 branches:

- a nonspatial merge, followed by normalization/Harmony processing and nonspatial plots; and
- a spatial merge, followed by spatial integration and spatial plots.

The nonspatial processing stage and plot-only stage share one driver but use separate modes. The reviewer should verify that plot-only mode cannot alter the saved processed object and that both branches maintain independent input/output provenance.

## Reports and automatic PDF merging

Per-sample VZ, RL, residual, and VZ Purkinje report drivers create individual reports within manifest-derived arrays. Each completed task checks whether the expected full PDF set exists. The first task that observes a complete set takes a lock and creates the protected merged PDF automatically. This removes the need for a separately submitted merge job while avoiding concurrent writers.

Consensus report pages use the same pattern: after all pages are rendered, the workflow automatically creates the all-sample PDF. Reference-similarity heatmaps are also merged automatically after all reference-specific heatmaps are available.

The reviewer should assess completeness checks, lock behavior, overwrite protection, page order, and behavior after a failed or retried array task.

## Independent validation analyses

Reference similarity calculates expression and population-specificity correlations, competing matches, and sample-bootstrap stability. MetaNeighbor calculates directed AUROC-based cross-dataset label similarity, competing matches, and reciprocal best hits.

These analyses do not change annotations. They should be interpreted with marker evidence and spatial context, while considering the limited Xenium panel and non-equivalent published nomenclature. A nearest match alone does not establish the presence of a subtype.

## Reproducibility and computational environment

The active HPC environment uses R 4.4.1 with the project renv environment. Current launchers start R with Rscript --max-ppsize=500000, a runtime safeguard for large-object processing that does not change analysis parameters.

Expected validation is syntax parsing of changed R code, shell syntax checks for launchers, path-only dry-run checks before expensive stages, configuration validation, and post-job output-manifest validation. Completed job accounting should retain job ID, elapsed time, state, maximum RSS, requested memory, allocated CPUs, and exit code.

## Priority questions for the collaborator

1. Are the QC thresholds, especially fixed transcript and feature maxima, appropriate for these Xenium data and developmental tissue?
2. Are reciprocal-PCA transfer, reference harmonization, score/margin thresholds, and three-reference consensus voting appropriate and sufficiently validated?
3. Does the two-of-three reference routing rule for Unknown cells have an acceptable false-assignment risk?
4. Are the Harmony, PCA, neighbor, UMAP, and clustering settings appropriate for each regional population, and do the Harmony audits test relevant failure modes?
5. Is resolution 1.0 for VZ and 0.8 for RL supported by stability, replicate-aware marker, and biological evidence?
6. Are manual label maps, residual QC decisions, and corrected-broad labels biologically defensible and protected against provenance mismatch?
7. Are cell-ID preservation, metadata joins, branch overlap checks, and stale-output invalidation correct through the combined analyses?
8. Are automatic PDF merges robust to partial arrays, retries, stale locks, duplicate reports, and accidental overwrite?
9. Are reference-similarity and MetaNeighbor results interpreted as validation evidence rather than circular proof of annotation?

## Known limitations and items to reconcile

- The Xenium panel limits marker availability and reference comparability.
- Many runtime estimates are based on static inspection or limited job history; queue time is not included.
- The 41-row sample manifest and driver list output take precedence over any
  outdated cohort-size wording elsewhere in the repository.
- Cluster identifiers are analysis-instance-specific. Historical VZ resolution-0.8 maps must not be reused for the approved VZ resolution-1.0 partition.
- The repository contains historical OLD material and environment-specific paths. Neither should be treated as active production workflow without a separate review.

## Minimum evidence for each completed stage

For every reviewed stage, provide the input/output provenance manifest, parameter record, validation result, expected and observed output counts, relevant review CSVs, and representative figures/tables. For a stage that changes cell membership or labels, also provide retained/removed counts by sample and cluster, cell-ID consistency checks, and the downstream regeneration plan.

