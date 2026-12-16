#!/usr/bin/env Rscript
# Read-only check of a protected resolution-1 VZ label application.
rm(list = ls())
suppressPackageStartupMessages(library(here))
source(here("scripts", "R", "config.R"))
source(here("scripts", "R", "corrected_broad_labels.R"))

args <- commandArgs(trailingOnly = TRUE)
revision_arg <- args[grepl("^--revision=", args)]
if (length(revision_arg) != 1L ||
    any(!args %in% c(revision_arg, "--dry-run")) ||
    !grepl("^[a-z0-9][a-z0-9_-]*$", sub("^--revision=", "", revision_arg))) {
  stop("Usage: Rscript scripts/validate_xenium_purkinje4_transition.R --revision=ID [--dry-run]")
}
revision <- sub("^--revision=", "", revision_arg)
config <- load_pipeline_config()
root <- here(config$project$outputs_dir, "xenium", "vz")
source_path <- file.path(root, "05_post_qc", "rds", "Xenium_VZ_postQC.rds")
revision_root <- file.path(root, "06_subclusters", "revisions", revision)
output_path <- file.path(revision_root, "rds", "Xenium_VZ_subclusters.rds")
manifest_path <- file.path(revision_root, "tables", "Xenium_VZ_subcluster_labels.csv")
paths <- c(source_path, output_path, manifest_path)
if ("--dry-run" %in% args) {
  cat("Read-only transition check; no RDS loaded.\n")
  for (path in paths) cat(if (file.exists(path)) "PRESENT " else "MISSING ", path, "\n", sep = "")
  quit(save = "no", status = if (all(file.exists(paths))) 0L else 1L)
}
if (!all(file.exists(paths))) stop("Missing input(s): ", paste(paths[!file.exists(paths)], collapse = ", "))

manifest <- read.csv(manifest_path, stringsAsFactors = FALSE)
needed <- c("cluster_id", "VZ_subcluster", "source_column", "input_rds", "output_rds")
if (!all(needed %in% names(manifest)) || anyDuplicated(manifest$cluster_id) ||
    anyNA(manifest$VZ_subcluster) || any(!nzchar(manifest$VZ_subcluster))) {
  stop("Invalid or incomplete label manifest.")
}
if (!identical(as.character(manifest$cluster_id), as.character(0:28)) ||
    !identical(manifest$VZ_subcluster[manifest$cluster_id == 22], "Purkinjes 4") ||
    !all(manifest$source_column == "Xenium_snn_res.1") ||
    !all(manifest$input_rds == source_path) || !all(manifest$output_rds == output_path)) {
  stop("Label manifest does not describe the approved revision and source.")
}

source_object <- readRDS(source_path)
annotated <- readRDS(output_path)
source_cells <- colnames(source_object)
output_cells <- colnames(annotated)
if (anyDuplicated(source_cells) || !identical(source_cells, output_cells) ||
    !identical(rownames(source_object[[]]), source_cells) ||
    !identical(rownames(annotated[[]]), output_cells)) {
  stop("Cell IDs or order changed during VZ label application.")
}
cluster_column <- "Xenium_snn_res.1"
if (!cluster_column %in% names(source_object[[]]) ||
    !"VZ_subcluster" %in% names(annotated[[]])) stop("Required metadata missing.")
clusters <- as.character(source_object[[cluster_column]][, 1])
lookup <- setNames(manifest$VZ_subcluster, as.character(manifest$cluster_id))
if (!setequal(unique(clusters), names(lookup))) stop("Manifest does not cover source clusters exactly.")
expected <- unname(lookup[clusters])
observed <- as.character(annotated$VZ_subcluster)
if (!identical(observed, expected) || !identical(as.character(SeuratObject::Idents(annotated)), expected)) {
  stop("Output label differs from its source cluster or active identity.")
}
for (column in intersect(c("orig.ident", "PCW", "consensus_label", "nCount_Xenium", "nFeature_Xenium"),
                         names(source_object[[]]))) {
  if (!identical(as.character(source_object[[column]][, 1]),
                 as.character(annotated[[column]][, 1]))) stop("Metadata changed: ", column)
}
if (!identical(names(source_object@assays), names(annotated@assays)) ||
    !identical(names(source_object@reductions), names(annotated@reductions))) {
  stop("Assay or embedding inventory changed.")
}
if (any(observed[clusters == "22"] != "Purkinjes 4") ||
    any(observed[clusters != "22"] == "Purkinjes 4") ||
    !identical(unique(map_corrected_broad_labels(observed[clusters == "22"])), "Purkinje")) {
  stop("Cluster-22 or corrected-broad mapping failed.")
}
cat("PASS:", length(source_cells), "unchanged cell IDs;",
    sum(clusters == "22"), "cluster-22 cells mapped to Purkinjes 4;",
    length(unique(clusters)), "clusters match manifest.\n")
