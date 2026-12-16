#!/usr/bin/env Rscript
# Targeted, within-sample comparison using the existing Stage 7 mapped cells.
suppressPackageStartupMessages(library(here))
source(here("scripts", "R", "config.R"))

args <- commandArgs(trailingOnly = TRUE)
if (!identical(args, character()) && !identical(args, "--dry-run")) {
  stop("Usage: xenium_vz_10e_compare_immature_earlyborn.R [--dry-run]")
}
config <- load_pipeline_config()
sample_ids <- load_sample_manifest(config)$sample_id
if (!length(sample_ids) || anyNA(sample_ids) || any(!nzchar(sample_ids)) ||
    anyDuplicated(sample_ids)) stop("Invalid sample manifest.")
root <- here(config$project$outputs_dir, "xenium", "vz")
inputs <- file.path(root, "07_mapped", "rds", paste0(sample_ids, "_VZ_QC_Subclusters.rds"))
output_dir <- file.path(root, "10e_immature_vs_earlyborn")
outputs <- file.path(output_dir, c(
  "sample_coverage.csv", "nrep_core_by_sample.csv", "depth_matched_by_sample.csv",
  "depth_matched_summary.csv", "marker_availability.csv"
))
if (identical(args, "--dry-run")) {
  ok <- compact_dry_run("Immature vs Early-born Purkinjes (paths only)",
                        inputs = inputs, outputs = outputs)
  quit(save = "no", status = if (ok) 0L else 1L)
}
if (any(!file.exists(inputs))) stop("Missing mapped RDS inputs: ", paste(inputs[!file.exists(inputs)], collapse = ", "))
if (dir.exists(output_dir) || file.exists(output_dir)) stop("Output directory already exists: ", output_dir)
for (package in c("Seurat", "SeuratObject", "Matrix")) {
  if (!requireNamespace(package, quietly = TRUE)) stop("Missing package: ", package)
}

groups <- c("Immature Purkinjes", "Early-born Purkinjes")
core <- c("RORA", "PCP4", "CA8", "CALB1", "ITPR1", "SKOR2", "DAB1", "FOXP2")
markers <- c("NREP", "DCX", "STMN1", "STMN2", "FOXP4", "EBF1", "KITLG", core)

# Match on quarter-octave depth bands. Weight each band by the smaller group
# count and retain a separate effect per sample. Unmatched cells stay visible
# in coverage and raw summaries but do not contribute to adjusted effects.
depth_contrast <- function(values, band, first, second, comparison) {
  first_counts <- table(band[first])
  second_counts <- table(band[second])
  shared <- intersect(names(first_counts), names(second_counts))
  if (!length(shared)) return(NULL)
  weights <- pmin(as.numeric(first_counts[shared]), as.numeric(second_counts[shared]))
  first_means <- rowsum(values[first, , drop = FALSE], as.character(band[first]))
  second_means <- rowsum(values[second, , drop = FALSE], as.character(band[second]))
  first_rate <- colSums(first_means[shared, , drop = FALSE] * (weights / as.numeric(first_counts[shared]))) / sum(weights)
  second_rate <- colSums(second_means[shared, , drop = FALSE] * (weights / as.numeric(second_counts[shared]))) / sum(weights)
  data.frame(
    comparison = comparison, metric = colnames(values),
    first_cells = sum(first), second_cells = sum(second), shared_depth_bands = length(shared),
    first_cells_in_overlap = sum(first_counts[shared]), second_cells_in_overlap = sum(second_counts[shared]),
    matched_weight_per_group = sum(weights), first_adjusted = first_rate,
    second_adjusted = second_rate, first_minus_second = first_rate - second_rate,
    row.names = NULL
  )
}

analyze_sample <- function(path, sample_id) {
  message("Processing ", sample_id)
  object <- readRDS(path)
  meta <- object[[]]
  required <- c("PCW", "VZ_subcluster", "nCount_Xenium")
  if (!all(required %in% names(meta)) || !"Xenium" %in% SeuratObject::Assays(object)) {
    stop(sample_id, " lacks required metadata or the Xenium assay.")
  }
  if (anyDuplicated(rownames(meta)) || !identical(rownames(meta), colnames(object))) {
    stop(sample_id, " has misaligned or duplicate cell IDs.")
  }
  if (!"counts" %in% SeuratObject::Layers(object[["Xenium"]])) stop(sample_id, " lacks a Xenium counts layer.")
  counts <- SeuratObject::LayerData(object[["Xenium"]], layer = "counts")
  assayed <- intersect(markers, rownames(counts))
  available_core <- intersect(core, assayed)
  availability <- data.frame(sample_id, gene = markers, assayed = markers %in% assayed)
  selected <- meta[meta$VZ_subcluster %in% groups, , drop = FALSE]
  pcw <- unique(as.character(if (nrow(selected)) selected$PCW else meta$PCW))
  if (length(pcw) != 1L || is.na(pcw) || !nzchar(pcw)) stop(sample_id, " lacks a unique PCW.")
  group <- as.character(selected$VZ_subcluster)
  depth <- selected$nCount_Xenium
  if (any(!is.finite(depth) | depth < 0) || anyDuplicated(colnames(counts)) ||
      !all(rownames(selected) %in% colnames(counts))) stop(sample_id, " has invalid cell counts or assay IDs.")
  coverage <- data.frame(sample_id, PCW = pcw, VZ_subcluster = groups,
    cells = vapply(groups, function(g) sum(group == g), integer(1)),
    median_transcripts = vapply(groups, function(g) median(depth[group == g]), numeric(1)))
  if (!nrow(selected) || !length(assayed)) return(list(coverage = coverage, availability = availability))
  panel <- as.matrix(counts[assayed, rownames(selected), drop = FALSE])
  if (any(!is.finite(panel) | panel < 0)) stop(sample_id, " has invalid marker transcript counts.")
  other_depth <- depth - colSums(panel)
  if (any(other_depth < 0)) stop(sample_id, " has panel counts above nCount_Xenium.")
  band <- floor(4 * log2(other_depth + 1))
  detection <- t(panel > 0)
  colnames(detection) <- paste0(assayed, "_detected")
  expression <- t(log1p(panel))
  colnames(expression) <- paste0(assayed, "_log1p_counts")
  values <- cbind(detection, expression)
  coexpression <- NULL
  comparisons <- list(depth_contrast(values, band, group == groups[1], group == groups[2],
                                     "Immature minus Early-born"))
  if ("NREP" %in% assayed && length(available_core) >= 2L) {
    nrep <- panel["NREP", ] > 0
    core_detected <- colSums(panel[available_core, , drop = FALSE] > 0)
    core_values <- cbind(core_genes_detected = core_detected,
                         core_1plus = core_detected >= 1L, core_2plus = core_detected >= 2L,
                         detection[, paste0(available_core, "_detected"), drop = FALSE])
    coexpression <- do.call(rbind, lapply(groups, function(g) {
      do.call(rbind, lapply(c(TRUE, FALSE), function(status) {
        cells <- which(group == g & nrep == status)
        data.frame(sample_id, PCW = pcw, VZ_subcluster = g, nrep_positive = status,
          assayed_core_genes = paste(available_core, collapse = ";"), cells = length(cells),
          median_transcripts = median(depth[cells]), cells_with_core_1plus = sum(core_detected[cells] >= 1L),
          cells_with_core_2plus = sum(core_detected[cells] >= 2L))
      }))
    }))
    for (g in groups) {
      comparisons <- c(comparisons, list(depth_contrast(core_values, band, group == g & nrep,
        group == g & !nrep, paste(g, "NREP+ minus NREP-"))))
    }
    comparisons <- c(comparisons, list(depth_contrast(core_values, band, group == groups[1] & nrep,
      group == groups[2] & nrep, "NREP+ Immature minus NREP+ Early-born")))
  }
  matched <- do.call(rbind, comparisons)
  if (!is.null(matched)) {
    matched$sample_id <- sample_id
    matched$PCW <- pcw
    matched$assayed_core_genes <- paste(available_core, collapse = ";")
  }
  list(coverage = coverage, availability = availability, coexpression = coexpression, matched = matched)
}

results <- Map(analyze_sample, inputs, sample_ids)
bind <- function(name) do.call(rbind, lapply(results, function(x) x[[name]]))
matched <- bind("matched")
coexpression <- bind("coexpression")
if (is.null(matched) || is.null(coexpression) ||
    !all(c("Immature minus Early-born", "NREP+ Immature minus NREP+ Early-born") %in% matched$comparison)) {
  stop("Insufficient shared-depth data for the requested comparisons.")
}
summary <- do.call(rbind, lapply(split(matched, list(matched$comparison, matched$metric), drop = TRUE), function(x) {
  delta <- x$first_minus_second
  data.frame(comparison = x$comparison[1], metric = x$metric[1], samples = nrow(x),
    median_first = median(x$first_adjusted), median_second = median(x$second_adjusted),
    median_paired_difference = median(delta), q25_paired_difference = unname(quantile(delta, 0.25)),
    q75_paired_difference = unname(quantile(delta, 0.75)), samples_positive = sum(delta > 0),
    samples_negative = sum(delta < 0), samples_tied = sum(delta == 0),
    total_matched_weight_per_group = sum(x$matched_weight_per_group))
}))

dir.create(dirname(output_dir), recursive = TRUE, showWarnings = FALSE)
staging <- tempfile(".immature-vs-earlyborn-", tmpdir = dirname(output_dir))
if (!dir.create(staging)) stop("Could not create temporary output directory.")
tables <- list(bind("coverage"), coexpression, matched, summary, bind("availability"))
for (i in seq_along(tables)) write.csv(tables[[i]], file.path(staging, basename(outputs[i])), row.names = FALSE)
if (dir.exists(output_dir) || !file.rename(staging, output_dir)) stop("Could not publish outputs. Tables are in ", staging)
message("Completed: ", output_dir)
