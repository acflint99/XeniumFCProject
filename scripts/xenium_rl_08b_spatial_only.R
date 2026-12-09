#!/usr/bin/env Rscript

# Spatial-only report for the approved eCN-excluded RL variant.
suppressPackageStartupMessages(library(here))
source(here("scripts", "R", "config.R"))
source(here("scripts", "R", "spatial_report_helpers.R"))
source(here("scripts", "R", "rl_analysis_variant.R"))

config <- load_pipeline_config()
samples <- load_sample_manifest(config)
sample_ids <- samples$sample_id
args <- commandArgs(trailingOnly = TRUE)
if (identical(args, "--list")) {
  write.table(data.frame(task_id = seq_along(sample_ids), sample_id = sample_ids),
              row.names = FALSE, quote = FALSE, sep = "\t")
  quit(save = "no")
}

report_label <- "RL_HighContrast"
branch_root <- rl_analysis_root(here(config$project$outputs_dir), "without_ecn")
report_root <- file.path(branch_root, "08b_high_contrast_spatial_reports")
input_paths <- file.path(branch_root, "07_mapped", "rds",
                         paste0(sample_ids, "_RL_QC_Subclusters.rds"))
dry_run <- "--dry-run" %in% args
mode <- setdiff(args, "--dry-run")
if (identical(mode, "--combine")) {
  combine_stage8_sample_reports(
    page_map = build_stage8_pcw_page_map(config, samples),
    report_root = report_root, branch = "RL", report_label = report_label,
    dry_run = dry_run, pages_per_sample = 2L
  )
  quit(save = "no")
}
if (identical(mode, "--all-inputs") && dry_run) {
  combined <- file.path(report_root, paste0("Xenium_", report_label,
                        "_AllSamples_Spatial_Report", c(".pdf", "_manifest.csv")))
  sample_pdfs <- file.path(report_root, sample_ids,
                           paste0(sample_ids, "_", report_label, "_Spatial_Report.pdf"))
  compact_dry_run("High-contrast RL spatial report array", input_paths,
                  c(sample_pdfs, combined))
  quit(save = "no", status = if (all(file.exists(input_paths)) &&
         !any(file.exists(c(sample_pdfs, combined)))) 0L else 1L)
}
if (length(mode) != 1L || !grepl("^[1-9][0-9]*$", mode)) {
  stop("Use --list, --all-inputs --dry-run, --combine [--dry-run], or TASK_ID [--dry-run].")
}
task_id <- suppressWarnings(as.integer(mode))
if (is.na(task_id) || task_id > length(sample_ids)) stop("Invalid task ID. Use --list.")
sample_id <- sample_ids[[task_id]]
input_path <- input_paths[[task_id]]
sample_dir <- file.path(report_root, sample_id)
output_path <- file.path(sample_dir, paste0(sample_id, "_", report_label, "_Spatial_Report.pdf"))
if (dry_run) {
  compact_dry_run(paste(sample_id, "high-contrast RL spatial report"), input_path, output_path)
  quit(save = "no", status = if (file.exists(input_path) && !file.exists(output_path)) 0L else 1L)
}
if (!file.exists(input_path)) stop("Missing Stage 7 mapped sample: ", input_path)
if (file.exists(output_path)) stop("Existing spatial report is protected: ", output_path)

rl_colors <- c(
  "RL VZ" = "#FFFFFF", "RL SVZ 1" = "#F044AF", "RL SVZ 2" = "#38B9FF",
  "Cycling RL SVZ Progenitors" = "#D49BFF"
)
ubc_colors <- c(
  "Immature UBCs 1" = "#FFE04B", "Immature UBCs 2" = "#F07237",
  "Mature UBCs 1" = "#46F259", "Mature UBCs 2" = "#42F4E5", "Mature UBCs 3" = "#EF4444"
)
granule_colors <- c(
  "Prolif GCPs 1" = "#FFE04B", "Prolif GCPs 2" = "#F07237",
  "Cycling GCPs" = "#EF4444", "Differentiating GCs" = "#46F259",
  "Migrating GCs 1" = "#42F4E5", "Migrating GCs 2" = "#6D79FF", "Mature GCs" = "#B9DF8F"
)

obj <- readRDS(input_path)
if (!inherits(obj, "Seurat") || !"RL_subcluster" %in% colnames(obj[[]])) {
  stop(sample_id, " is missing Stage 7 RL subcluster metadata.")
}
targets <- unique(c(names(rl_colors), names(ubc_colors), names(granule_colors)))
observed <- unique(as.character(obj$RL_subcluster))
if (!any(targets %in% observed)) stop(sample_id, " has no approved RL, UBC or granule labels.")
spatial <- prepare_spatial_plot_data(obj, "RL_subcluster", targets, sample_id)
if (any(!is.finite(spatial$plot_x) | !is.finite(spatial$plot_y))) {
  stop(sample_id, " has non-finite spatial coordinates.")
}
if (length(setdiff(colnames(obj)[obj$RL_subcluster %in% targets], spatial$cell))) {
  stop(sample_id, " is missing coordinates for target cells.")
}
rm(obj)
pages <- list("RL and UBC" = c(rl_colors, ubc_colors),
              "RL and Granule" = c(rl_colors, granule_colors))
plots <- lapply(names(pages), function(panel) {
  colors <- pages[[panel]]
  build_layered_spatial_plot(
    spatial, colors, paste(sample_id, "|", panel, "subclusters"),
    targets = names(colors), background_color = "gray24", background_size = 0.35,
    rasterize = TRUE
  )
})

dir.create(sample_dir, showWarnings = FALSE, recursive = TRUE)
temporary_pdf <- tempfile(".spatial-", tmpdir = sample_dir, fileext = ".pdf")
tryCatch({
  save_spatial_report_pdf(plots, temporary_pdf, width = 14, height = 11)
  if (file.size(temporary_pdf) < 10000L || pdf_page_count(temporary_pdf) != 2L) {
    stop("Expected a complete two-page PDF for ", sample_id)
  }
  if (!file.link(temporary_pdf, output_path)) stop("Could not publish protected output: ", output_path)
}, finally = unlink(temporary_pdf))
message("Saved ", output_path)
