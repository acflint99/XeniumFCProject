#!/usr/bin/env Rscript

# Merge the complete manifest-defined set of RL consensus subsets.

rm(list = ls())

suppressPackageStartupMessages(library(here))
source(here("scripts", "R", "config.R"))
source(here("scripts", "R", "consensus_labels.R"))
source(here("scripts", "R", "rl_analysis_variant.R"))

config <- load_pipeline_config()
samples <- load_sample_manifest(config)
sample_ids <- samples$sample_id

args <- commandArgs(trailingOnly = TRUE)
valid_options <- c("--dry-run", "--overwrite")
unknown_options <- args[startsWith(args, "--") & !args %in% valid_options]
unknown_options <- unknown_options[!grepl("^--analysis-id=", unknown_options)]
if (length(unknown_options)) stop("Unknown option(s): ", paste(unknown_options, collapse = ", "))
analysis_id <- parse_rl_analysis_id(args)
recognized_args <- c(valid_options, grep("^--analysis-id=", args, value = TRUE))
if (any(!args %in% recognized_args)) {
  stop("Usage: Rscript scripts/xenium_rl_02_merge_samples.R [--dry-run|--overwrite]")
}
dry_run <- "--dry-run" %in% args
overwrite <- "--overwrite" %in% args
if (dry_run && overwrite) stop("--dry-run and --overwrite cannot be combined.")

output_root <- here(config$project$outputs_dir)
branch_root <- rl_analysis_root(output_root, analysis_id)
subset_dir <- file.path(branch_root, "01_subsets", "rds")
merged_rds_dir <- file.path(branch_root, "02_merged", "rds")
merged_table_dir <- file.path(branch_root, "02_merged", "tables")
subset_names <- paste0(sample_ids, "_RLsubset.rds")
subset_paths <- file.path(subset_dir, subset_names)
output_path <- file.path(merged_rds_dir, "Xenium_Merged_RLSubsets.rds")
manifest_path <- file.path(merged_table_dir, "Xenium_Merged_RLSubsets_manifest.csv")

observed_names <- if (dir.exists(subset_dir)) {
  list.files(subset_dir, pattern = "\\.rds$", full.names = FALSE)
} else {
  character()
}
missing_names <- subset_names[!file.exists(subset_paths)]
unexpected_names <- setdiff(observed_names, subset_names)

if (dry_run) {
  compact_dry_run(
    "RL subset merge",
    inputs = subset_paths,
    outputs = c(output_path, manifest_path),
    checks = c(no_unexpected_inputs = !length(unexpected_names))
  )
  if (length(unexpected_names)) cat("  Unexpected inputs: ", paste(unexpected_names, collapse = "; "), "\n")
  quit(save = "no", status = 0L)
}

if (length(missing_names)) {
  stop("Cannot merge RL subsets; missing files:\n- ", paste(missing_names, collapse = "\n- "))
}
if (length(unexpected_names)) {
  stop("Cannot merge RL subsets; unexpected top-level RDS files:\n- ", paste(unexpected_names, collapse = "\n- "))
}

existing_outputs <- c(output_path, manifest_path)[file.exists(c(output_path, manifest_path))]
if (length(existing_outputs) && !overwrite) {
  stop(
    "Refusing to overwrite existing RL merge outputs:\n- ",
    paste(existing_outputs, collapse = "\n- "),
    "\nUse --overwrite only after reviewing them."
  )
}

suppressPackageStartupMessages(library(Seurat))

merge_manifest <- data.frame(
  sample_id = sample_ids,
  input_path = subset_paths,
  cells = integer(length(sample_ids)),
  configured_broad_cells = integer(length(sample_ids)),
  reference_routed_unknown_cells = integer(length(sample_ids)),
  sample_qualified_unknown_labels = character(length(sample_ids)),
  analysis_id = character(length(sample_ids)),
  excluded_broad_labels = character(length(sample_ids)),
  PCW = character(length(sample_ids)),
  stringsAsFactors = FALSE
)
prepared_objects <- vector("list", length(sample_ids))

for (i in seq_along(sample_ids)) {
  sample_id <- sample_ids[[i]]
  message("Reading RL subset ", i, " of ", length(sample_ids), ": ", sample_id)
  obj <- readRDS(subset_paths[[i]])
  subset_provenance <- obj@misc$regional_subset_provenance
  subset_analysis_id <- if (is.null(subset_provenance$analysis_id)) "" else {
    as.character(subset_provenance$analysis_id)
  }
  if (is.null(subset_provenance) || !identical(as.character(subset_provenance$branch), "RL") ||
      !identical(subset_analysis_id, analysis_id)) {
    stop(sample_id, " has missing or mismatched RL variant provenance.")
  }
  excluded_labels <- sort(as.character(subset_provenance$excluded_broad_labels))
  if (identical(analysis_id, "without_ecn") && !identical(excluded_labels, "eCN")) {
    stop(sample_id, " is not proven to exclude eCN for the without_ecn variant.")
  }
  required_metadata <- c(
    "consensus_label", "RL_subset_reason", "unknown_reference_route",
    "unknown_reference_route_support_n", "PCW"
  )
  missing_metadata <- setdiff(required_metadata, colnames(obj[[]]))
  if (length(missing_metadata)) {
    stop(sample_id, " lacks metadata: ", paste(missing_metadata, collapse = ", "))
  }
  pcw_values <- unique(as.character(obj$PCW))
  pcw_values <- pcw_values[!is.na(pcw_values) & nzchar(pcw_values)]
  if (length(pcw_values) != 1L) stop(sample_id, " must contain exactly one nonblank PCW value.")
  if (ncol(obj) == 0L) stop(sample_id, " RL subset contains zero cells.")
  expected_unknown <- is_unknown_consensus_label(obj$consensus_label)
  valid_reasons <- c("configured_broad_label", "reference_route_rl")
  if (anyNA(obj$RL_subset_reason) || any(!obj$RL_subset_reason %in% valid_reasons)) {
    stop(sample_id, " has missing or invalid RL_subset_reason values.")
  }
  if (!all((obj$RL_subset_reason == "reference_route_rl") == expected_unknown)) {
    stop(sample_id, " RL_subset_reason does not match its consensus Unknown identities.")
  }
  if (any(expected_unknown & (
      obj$unknown_reference_route != "route_rl" |
        obj$unknown_reference_route_support_n < 2L
  ), na.rm = TRUE) || any(expected_unknown & (
      is.na(obj$unknown_reference_route) |
        is.na(obj$unknown_reference_route_support_n)
  ))) {
    stop(sample_id, " contains an Unknown cell without supported RL routing.")
  }

  obj$orig.ident <- sample_id
  obj <- add_regional_unknown_labels(obj, sample_id)
  if (!validate_regional_unknown_labels(obj, sample_id)) {
    stop(sample_id, " regional Unknown labels failed validation.")
  }
  Idents(obj) <- "regional_consensus_label"
  obj@images <- list()
  obj <- RenameCells(obj, add.cell.id = sample_id)
  merge_manifest$cells[[i]] <- ncol(obj)
  merge_manifest$configured_broad_cells[[i]] <- sum(!expected_unknown)
  merge_manifest$reference_routed_unknown_cells[[i]] <- sum(expected_unknown)
  merge_manifest$sample_qualified_unknown_labels[[i]] <- paste(
    sort(unique(as.character(obj$regional_consensus_label[expected_unknown]))),
    collapse = "|"
  )
  merge_manifest$analysis_id[[i]] <- analysis_id
  merge_manifest$excluded_broad_labels[[i]] <- paste(
    excluded_labels, collapse = "|"
  )
  merge_manifest$PCW[[i]] <- pcw_values[[1]]

  prepared_objects[[i]] <- obj
  rm(obj)
  gc()
}

message("Prepared all ", length(sample_ids), " RL subsets; merging once.")
merged_obj <- merge(
  x = prepared_objects[[1L]],
  y = prepared_objects[-1L],
  project = "Xenium_RL_Refinement"
)
rm(prepared_objects)
gc()
message("Validating merged RL object.")
if (anyDuplicated(colnames(merged_obj))) stop("Merged RL object contains duplicate cell names.")
if (ncol(merged_obj) != sum(merge_manifest$cells)) {
  stop("Merged RL cell count does not equal the sum of per-sample cell counts.")
}
if (!validate_regional_unknown_labels(merged_obj, merged_obj$orig.ident)) {
  stop("Merged RL regional Unknown labels do not match consensus labels and sample IDs.")
}
Idents(merged_obj) <- "regional_consensus_label"

dir.create(merged_rds_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(merged_table_dir, recursive = TRUE, showWarnings = FALSE)
message("Writing merged RL object.")
saveRDS(merged_obj, output_path, compress = FALSE)
write.csv(merge_manifest, manifest_path, row.names = FALSE)
message("Saved complete ", length(sample_ids), "-sample RL merge: ", output_path)
message("Saved RL merge manifest: ", manifest_path)
