# Preprocess one biological sample from a slide containing one sample.
# A Slurm array task ID selects one manifest row. Use --list to inspect the
# complete task-to-sample mapping without loading Xenium data.

rm(list = ls())

suppressPackageStartupMessages(library(here))

source(here("scripts", "R", "config.R"))

config <- load_pipeline_config()
approved_maxima <- qc_expression_maxima(config$qc)
samples <- load_sample_manifest(config)
single_samples <- samples[
  samples$input_layout == "single",
  ,
  drop = FALSE
]

if (nrow(single_samples) == 0L) {
  stop("No single-slide sample rows were found in config/samples.csv.")
}

effective_stats_files <- single_samples$cell_stats_file
effective_stats_files[!nzchar(effective_stats_files)] <-
  config$inputs$cerebellum_cell_stats_file

task_map <- data.frame(
  task_id = seq_len(nrow(single_samples)),
  sample_id = single_samples$sample_id,
  input_directory = single_samples$input_directory,
  cell_stats_file = effective_stats_files,
  stringsAsFactors = FALSE
)

args <- commandArgs(trailingOnly = TRUE)

if (identical(args, "--list")) {
  write.table(task_map, row.names = FALSE, quote = FALSE, sep = "\t")
  quit(save = "no", status = 0L)
}

valid_options <- c("--dry-run", "--overwrite", "--from-cropped")
unknown_options <- args[startsWith(args, "--") & !args %in% valid_options]
if (length(unknown_options) > 0L) {
  stop("Unknown option(s): ", paste(unknown_options, collapse = ", "))
}

dry_run <- "--dry-run" %in% args
overwrite <- "--overwrite" %in% args
from_cropped <- "--from-cropped" %in% args
if (dry_run && overwrite) {
  stop("--dry-run and --overwrite cannot be used together.")
}

task_args <- args[!args %in% valid_options]
if (length(task_args) > 1L) {
  stop(
    "Usage: Rscript scripts/xenium_preprocess_single_slides.R ",
    "[--dry-run|--overwrite] [--from-cropped] [TASK_ID]"
  )
}

task_value <- if (length(task_args) == 1L) {
  task_args[[1]]
} else {
  Sys.getenv("SLURM_ARRAY_TASK_ID", unset = "")
}

task_id <- suppressWarnings(as.integer(task_value))
if (is.na(task_id) || task_id < 1L || task_id > nrow(single_samples)) {
  stop(
    "TASK_ID must be between 1 and ", nrow(single_samples),
    ". Run with --list to see the mapping."
  )
}

sample_record <- single_samples[task_id, , drop = FALSE]
sample_paths <- resolve_sample_paths(sample_record, config)
sample_name <- sample_paths$sample_id

if (!from_cropped && !dir.exists(sample_paths$input_dir)) {
  stop("Input sample directory does not exist: ", sample_paths$input_dir)
}
if (!file.exists(sample_paths$cell_stats_path)) {
  stop("Cell-stat CSV does not exist: ", sample_paths$cell_stats_path)
}

output_root <- here(config$project$outputs_dir)
expected_outputs <- c(
  file.path(output_root, "xenium", "preprocess", "01_cropped", "plots", paste0(sample_name, "_CB_nCount_FeatPlot.tif")),
  file.path(output_root, "xenium", "preprocess", "01_cropped", "rds", paste0(sample_name, "_CB.rds")),
  file.path(output_root, "xenium", "preprocess", "02_qc", "reports", paste0(sample_name, "_QCplots.pdf")),
  file.path(output_root, "xenium", "preprocess", "02_qc", "reports", paste0(sample_name, "_QC_thresholds.txt")),
  file.path(output_root, "xenium", "preprocess", "02_qc", "rds", paste0(sample_name, "_CB_QC.rds")),
  file.path(output_root, "xenium", "preprocess", "03_clustered", "plots", paste0(sample_name, "_UMAP.tif")),
  file.path(output_root, "xenium", "preprocess", "03_clustered", "plots", paste0(sample_name, "_RawCluster_UMAP.tif")),
  file.path(output_root, "xenium", "preprocess", "03_clustered", "plots", paste0(sample_name, "_GlobalRawClustersSpatialPlot.tif")),
  file.path(output_root, "xenium", "preprocess", "03_clustered", "plots", paste0(sample_name, "_FacetRawClustersSpatialPlot.tif")),
  file.path(output_root, "xenium", "preprocess", "03_clustered", "rds", paste0(sample_name, "_CB_QC_cluster.rds"))
)
cropped_path <- expected_outputs[[2]]
if (from_cropped) expected_outputs <- expected_outputs[-c(1, 2)]
required_inputs <- c(if (from_cropped) cropped_path else sample_paths$input_dir, sample_paths$cell_stats_path)
existing_outputs <- expected_outputs[file.exists(expected_outputs)]
message("QC fixed maxima: transcripts <= ", approved_maxima[["nCount_upper"]],
        "; genes <= ", approved_maxima[["nFeature_upper"]], "; from_cropped=", from_cropped)

if (dry_run) {
  compact_dry_run(
    paste0(
      "Single-slide preprocessing task ", task_id, "/", nrow(single_samples),
      " [", sample_name, "]"
    ),
    inputs = required_inputs,
    outputs = expected_outputs
  )
  quit(save = "no", status = if (all(file.exists(required_inputs))) 0L else 1L)
}

if (any(!file.exists(required_inputs))) stop("Missing inputs: ", paste(required_inputs[!file.exists(required_inputs)], collapse = ", "))

if (length(existing_outputs) > 0L && !overwrite) {
  stop(
    "Refusing to overwrite existing outputs for ", sample_name, ":\n- ",
    paste(existing_outputs, collapse = "\n- "),
    "\nRerun with --overwrite only after reviewing these files."
  )
}
if (length(existing_outputs) > 0L) {
  warning("Overwriting ", length(existing_outputs), " existing outputs for ", sample_name, ".")
}

worker_cores <- suppressWarnings(as.integer(
  Sys.getenv("SLURM_CPUS_PER_TASK", unset = "8")
))
if (is.na(worker_cores) || worker_cores < 1L) worker_cores <- 8L

Sys.setenv(
  OMP_NUM_THREADS = worker_cores,
  MKL_NUM_THREADS = 1,
  OPENBLAS_NUM_THREADS = 1
)

library(Seurat)
library(future)

source(here("scripts", "xenium_preprocess_01_crop_cerebellum.R"))
source(here("scripts", "xenium_preprocess_02_qc_cells.R"))
source(here("scripts", "xenium_preprocess_03_normalize_cluster.R"))

future::plan(future::sequential)
options(
  future.globals.maxSize = config$runtime$future_globals_max_gb_default * 1024^3,
  future.fork.enable = FALSE
)

message("Task ", task_id, " of ", nrow(single_samples))
message("Biological sample: ", sample_name)
message("Input directory: ", sample_record$input_directory[[1]])
message("Cell-stat CSV: ", sample_paths$cell_stats_file)
message("Started: ", Sys.time())

if (from_cropped) {
  message("Reusing cropped RDS: ", cropped_path)
  xenium_cereb <- readRDS(cropped_path)
  if (!inherits(xenium_cereb, "Seurat")) stop("Expected cropped Seurat object.")
  ids <- colnames(xenium_cereb)
  crop <- read.csv(sample_paths$cell_stats_path, comment.char = "#", check.names = FALSE, stringsAsFactors = FALSE)
  if (!length(ids) || anyNA(ids) || any(!nzchar(ids)) || anyDuplicated(ids) ||
      !identical(rownames(xenium_cereb[[]]), ids) || !"Cell ID" %in% names(crop) ||
      anyNA(crop$`Cell ID`) || anyDuplicated(crop$`Cell ID`) || !setequal(ids, crop$`Cell ID`)) {
    stop("Invalid/duplicate cell IDs, metadata alignment, or crop-list mismatch in saved crop.")
  }
} else {
  xenium_cereb <- XeniumCropCerebellum(
  sample_name = sample_name,
  cell_stat_file = sample_paths$cell_stats_file,
  input_directory = sample_record$input_directory[[1]],
  sample_path = sample_paths$input_dir
)
}
xenium_cereb_qc <- qc_xenium(xenium_cereb, sample_name = sample_name, qc_settings = config$qc)
process_xenium_clusters(xenium_cereb_qc, sample_name = sample_name)

rm(xenium_cereb, xenium_cereb_qc)
gc()

message("Finished: ", sample_name, " at ", Sys.time())
