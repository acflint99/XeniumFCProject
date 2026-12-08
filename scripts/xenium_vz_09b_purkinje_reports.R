#!/usr/bin/env Rscript
# Optional Stage-09b Purkinje-only VZ spatial-report array and PCW merge driver.
rm(list = ls())
options(bitmapType = "cairo")

suppressPackageStartupMessages(library(here))
source(here("scripts", "R", "config.R"))
source(here("scripts", "R", "spatial_report_helpers.R"))

config <- load_pipeline_config()
samples <- load_sample_manifest(config)
sample_ids <- samples$sample_id
task_map <- data.frame(task_id = seq_along(sample_ids), sample_id = sample_ids)
args <- commandArgs(trailingOnly = TRUE)
if (identical(args, "--list")) {
  write.table(task_map, row.names = FALSE, quote = FALSE, sep = "\t")
  quit(save = "no", status = 0L)
}
valid_options <- c("--dry-run", "--overwrite", "--combine")
unknown_options <- args[startsWith(args, "--") & !args %in% valid_options]
if (length(unknown_options)) stop("Unknown option(s): ", paste(unknown_options, collapse = ", "))
dry_run <- "--dry-run" %in% args
overwrite <- "--overwrite" %in% args
combine_reports <- "--combine" %in% args
if (dry_run && overwrite) stop("--dry-run and --overwrite cannot be combined.")
task_args <- args[!args %in% valid_options]
if (length(task_args) > 1L || (combine_reports && length(task_args))) {
  stop("Usage: Rscript scripts/xenium_vz_09b_purkinje_reports.R [--list | --combine [--dry-run|--overwrite] | [--dry-run|--overwrite] TASK_ID]")
}

output_root <- here(config$project$outputs_dir)
output_base <- file.path(output_root, "xenium", "vz", "09_purkinje_spatial_reports")
if (combine_reports) {
  source(here("scripts", "R", "spatial_report_helpers.R"))
  page_map <- build_stage8_pcw_page_map(config, samples)
  combine_stage8_sample_reports(
    page_map = page_map,
    report_root = output_base,
    branch = "VZ",
    report_label = "VZ_Purkinje",
    dry_run = dry_run,
    overwrite = overwrite,
    pages_per_sample = 1L
  )
  quit(save = "no", status = 0L)
}

task_value <- if (length(task_args)) task_args[[1]] else Sys.getenv("SLURM_ARRAY_TASK_ID", unset = "")
task_id <- suppressWarnings(as.integer(task_value))
if (is.na(task_id) || task_id < 1L || task_id > length(sample_ids)) {
  stop("TASK_ID must be between 1 and ", length(sample_ids), ". Use --list to inspect the mapping.")
}
sample_id <- sample_ids[[task_id]]
input_path <- file.path(output_root, "xenium", "vz", "07_mapped", "rds", paste0(sample_id, "_VZ_QC_Subclusters.rds"))
sample_dir <- file.path(output_base, sample_id)
output_stem <- paste0(sample_id, "_VZ_Purkinje")
output_paths <- file.path(sample_dir, paste0(
  output_stem,
  c("_cluster_counts.csv", "_marker_availability.csv", "_Spatial_Report.pdf")
))
if (dry_run) {
  compact_dry_run(
    paste0("VZ Purkinje report task ", task_id, "/", length(sample_ids), " [", sample_id, "]"),
    inputs = input_path,
    outputs = output_paths
  )
  quit(save = "no", status = 0L)
}
if (!file.exists(input_path)) stop("VZ mapped input not found: ", input_path)
existing_outputs <- output_paths[file.exists(output_paths)]
if (length(existing_outputs) && !overwrite) {
  stop("Refusing to overwrite existing VZ Purkinje report outputs:\n- ", paste(existing_outputs, collapse = "\n- "), "\nUse --overwrite only after review.")
}
source(here("scripts", "xenium_vz_purkinje_plot_sample.R"))
generate_purkinje_spatial_report(sample_id, input_path, output_base)
missing_outputs <- output_paths[!file.exists(output_paths)]
if (length(missing_outputs)) stop("VZ Purkinje report did not create:\n- ", paste(missing_outputs, collapse = "\n- "))
pdf_size <- file.info(output_paths[grepl("\\.pdf$", output_paths)])$size
if (is.na(pdf_size) || pdf_size < 10000L) stop("VZ Purkinje report PDF is empty or implausibly small.")
message("Completed VZ Purkinje spatial report for ", sample_id, ".")
# Array tasks can finish while another task is still closing an overwritten PDF.
# Defer a transient automatic-merge error to the explicit dependent --combine job
# rather than marking an otherwise valid per-sample report task as failed.
tryCatch(
  auto_combine_stage8_sample_reports_if_complete(
    page_map = build_stage8_pcw_page_map(config, samples),
    report_root = output_base,
    branch = "VZ",
    report_label = "VZ_Purkinje",
    overwrite = overwrite,
    pages_per_sample = 1L
  ),
  error = function(error) {
    message(
      "VZ Purkinje automatic merge deferred: ", conditionMessage(error),
      "\nRun the dependent --combine job after the array completes."
    )
    invisible(FALSE)
  }
)
