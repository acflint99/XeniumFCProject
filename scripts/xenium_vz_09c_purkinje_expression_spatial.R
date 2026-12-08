#!/usr/bin/env Rscript
# Stage-09c array driver: spatial expression PDFs for each Purkinje marker, then PCW merges.
rm(list = ls())
options(bitmapType = "cairo")

suppressPackageStartupMessages(library(here))
source(here("scripts", "R", "config.R"))
source(here("scripts", "R", "spatial_report_helpers.R"))
source(here("scripts", "color_palette.R"))

expression_pdf_name <- function(sample_id, gene) {
  paste0(sample_id, "_VZ_Purkinje_", gene, "_SpatialFeature.pdf")
}

expression_availability_name <- function(sample_id) {
  paste0(sample_id, "_VZ_Purkinje_SpatialFeature_marker_availability.csv")
}

expression_scale_limits_name <- "Xenium_VZ_Purkinje_SpatialFeature_scale_limits.csv"

build_expression_scale_limits <- function(input_paths, sample_ids, genes, output_path, overwrite) {
  if (file.exists(output_path) && !overwrite) {
    stop("Refusing to overwrite spatial-expression scale limits: ", output_path,
         "\nUse --overwrite only after review.")
  }
  maxima <- stats::setNames(rep(NA_real_, length(genes)), genes)
  assayed_samples <- stats::setNames(integer(length(genes)), genes)
  for (i in seq_along(input_paths)) {
    object <- readRDS(input_paths[[i]])
    if (!"Xenium" %in% names(object@assays)) stop(sample_ids[[i]], " lacks the Xenium assay.")
    expression <- Seurat::GetAssayData(object, assay = "Xenium", layer = "data")
    present <- intersect(genes, rownames(expression))
    for (gene in present) {
      gene_max <- max(expression[gene, , drop = FALSE])
      if (!is.finite(gene_max) || gene_max < 0) stop(sample_ids[[i]], " has invalid normalized ", gene, " values.")
      maxima[[gene]] <- max(c(maxima[[gene]], gene_max), na.rm = TRUE)
      assayed_samples[[gene]] <- assayed_samples[[gene]] + 1L
    }
    rm(object, expression)
    gc()
  }
  # A targeted Xenium panel can omit a requested marker in every sample.  Keep
  # it in the scale manifest with a harmless display range so that downstream
  # per-sample and all-sample reports can render an explicit "not assayed"
  # panel instead of failing the entire marker panel.
  never_assayed <- assayed_samples == 0L
  if (any(never_assayed)) {
    message("No sample assays: ", paste(genes[never_assayed], collapse = ", "),
            ". These markers will be shown as not assayed.")
  }
  limits <- data.frame(
    gene = genes,
    normalized_global_max = unname(maxima[genes]),
    display_max = ifelse(never_assayed, 1, pmax(unname(maxima[genes]), 1)),
    n_samples_assayed = unname(assayed_samples[genes]),
    n_samples_not_assayed = length(sample_ids) - unname(assayed_samples[genes]),
    scaling_method = ifelse(
      never_assayed,
      "not assayed in manifest; display range reserved for placeholder panels",
      "existing Xenium data layer; per-gene global maximum across manifest samples"
    ),
    stringsAsFactors = FALSE
  )
  temporary_path <- tempfile(pattern = ".purkinje_scale_limits_", tmpdir = dirname(output_path), fileext = ".csv")
  on.exit(unlink(temporary_path, force = TRUE), add = TRUE)
  utils::write.csv(limits, temporary_path, row.names = FALSE)
  if (!file.rename(temporary_path, output_path)) stop("Could not atomically place spatial-expression scale limits.")
  message("Created shared Purkinje spatial-expression scale limits: ", output_path)
  invisible(limits)
}

combine_purkinje_expression_pdfs <- function(page_map, spatial_feature_dir, all_samples_dir,
                                             genes, dry_run, overwrite) {
  pdf_tools <- Sys.which(c("pdfinfo", "pdfunite"))
  missing_tools <- names(pdf_tools)[!nzchar(pdf_tools)]
  if (length(missing_tools)) stop("Required Poppler command(s) are unavailable: ",
                                  paste(missing_tools, collapse = ", "))
  sample_ids <- as.character(page_map$sample_id)
  for (gene in genes) {
    input_paths <- file.path(spatial_feature_dir, vapply(
      sample_ids, expression_pdf_name, character(1), gene = gene
    ))
    output_pdf <- file.path(all_samples_dir, paste0("Xenium_VZ_Purkinje_", gene,
                                                "_AllSamples_SpatialFeature.pdf"))
    output_manifest <- sub("\\.pdf$", "_manifest.csv", output_pdf)
    missing_inputs <- input_paths[!file.exists(input_paths)]
    if (length(missing_inputs)) {
      stop(gene, " is missing ", length(missing_inputs), " manifest-defined spatial PDF(s):\n- ",
           paste(missing_inputs, collapse = "\n- "))
    }
    input_info <- file.info(input_paths)
    invalid_inputs <- input_paths[is.na(input_info$size) | input_info$size < 1000L]
    if (length(invalid_inputs)) stop(gene, " has empty or implausibly small input PDF(s):\n- ",
                                     paste(invalid_inputs, collapse = "\n- "))
    input_pages <- vapply(input_paths, pdf_page_count, integer(1),
                          pdfinfo_command = pdf_tools[["pdfinfo"]])
    if (any(input_pages != 1L)) stop(gene, " inputs must each contain exactly one page.")
    if (dry_run) {
      message("DRY-RUN PASS | ", gene, " spatial-expression merge | inputs=",
              length(input_paths), " | pages=", length(input_paths), " | output=", output_pdf)
      next
    }
    existing_outputs <- c(output_pdf, output_manifest)[file.exists(c(output_pdf, output_manifest))]
    if (length(existing_outputs) && !overwrite) {
      stop("Refusing to overwrite existing merged ", gene, " output(s):\n- ",
           paste(existing_outputs, collapse = "\n- "), "\nUse --overwrite only after review.")
    }
    dir.create(all_samples_dir, recursive = TRUE, showWarnings = FALSE)
    temporary_pdf <- tempfile(pattern = paste0(".", gene, "_"), tmpdir = all_samples_dir, fileext = ".pdf")
    temporary_manifest <- tempfile(pattern = paste0(".", gene, "_"), tmpdir = all_samples_dir, fileext = ".csv")
    on.exit(unlink(c(temporary_pdf, temporary_manifest), force = TRUE), add = TRUE)
    merge_output <- suppressWarnings(system2(
      pdf_tools[["pdfunite"]], args = c(shQuote(input_paths), shQuote(temporary_pdf)),
      stdout = TRUE, stderr = TRUE
    ))
    if (!is.null(attr(merge_output, "status")) && attr(merge_output, "status") != 0L) {
      stop("pdfunite failed for ", gene, ":\n", paste(merge_output, collapse = "\n"))
    }
    if (pdf_page_count(temporary_pdf, pdf_tools[["pdfinfo"]]) != length(input_paths)) {
      stop("Merged ", gene, " PDF has an unexpected page count.")
    }
    manifest <- data.frame(
      page_map,
      gene = gene,
      input_pdf = normalizePath(input_paths, mustWork = TRUE),
      input_bytes = input_info$size,
      stringsAsFactors = FALSE
    )
    write.csv(manifest, temporary_manifest, row.names = FALSE)
    if (!file.rename(temporary_pdf, output_pdf) || !file.rename(temporary_manifest, output_manifest)) {
      stop("Could not atomically place merged ", gene, " outputs.")
    }
    message("Created ", length(input_paths), "-page merged spatial-expression PDF: ", output_pdf)
  }
}

config <- load_pipeline_config()
samples <- load_sample_manifest(config)
sample_ids <- samples$sample_id
task_map <- data.frame(task_id = seq_along(sample_ids), sample_id = sample_ids)
genes <- vz_compact_lineage_markers[["Purkinje"]]
args <- commandArgs(trailingOnly = TRUE)
if (identical(args, "--list")) {
  write.table(task_map, row.names = FALSE, quote = FALSE, sep = "\t")
  quit(save = "no", status = 0L)
}
valid_options <- c("--dry-run", "--overwrite", "--combine", "--build-scale-limits")
unknown_options <- args[startsWith(args, "--") & !args %in% valid_options]
if (length(unknown_options)) stop("Unknown option(s): ", paste(unknown_options, collapse = ", "))
dry_run <- "--dry-run" %in% args
overwrite <- "--overwrite" %in% args
combine_reports <- "--combine" %in% args
build_scale_limits <- "--build-scale-limits" %in% args
if (dry_run && overwrite) stop("--dry-run and --overwrite cannot be combined.")
task_args <- args[!args %in% valid_options]
if (sum(combine_reports, build_scale_limits) > 1L || length(task_args) > 1L ||
    ((combine_reports || build_scale_limits) && length(task_args))) {
  stop("Usage: Rscript scripts/xenium_vz_09c_purkinje_expression_spatial.R [--list | --build-scale-limits [--dry-run|--overwrite] | --combine [--dry-run|--overwrite] | [--dry-run|--overwrite] TASK_ID]")
}
output_root <- here(config$project$outputs_dir)
output_base <- file.path(output_root, "xenium", "vz", "09c_purkinje_spatial_expression")
spatial_feature_dir <- file.path(output_base, "spatial_feature_pdfs")
all_samples_dir <- file.path(output_base, "all_samples_pdfs")
scale_limits_path <- file.path(output_base, expression_scale_limits_name)
all_input_paths <- file.path(output_root, "xenium", "vz", "07_mapped", "rds",
                             paste0(sample_ids, "_VZ_QC_Subclusters.rds"))
if (build_scale_limits) {
  if (dry_run) {
    compact_dry_run("VZ Purkinje spatial-expression shared scale limits (paths only; no RDS loading)",
                    inputs = all_input_paths, outputs = scale_limits_path)
    quit(save = "no", status = 0L)
  }
  dir.create(output_base, recursive = TRUE, showWarnings = FALSE)
  if (any(!file.exists(all_input_paths))) stop("Missing VZ mapped input RDS file(s):\n- ",
                                               paste(all_input_paths[!file.exists(all_input_paths)], collapse = "\n- "))
  build_expression_scale_limits(all_input_paths, sample_ids, genes, scale_limits_path, overwrite)
  quit(save = "no", status = 0L)
}
if (combine_reports) {
  combine_purkinje_expression_pdfs(
    page_map = build_stage8_pcw_page_map(config, samples), spatial_feature_dir = spatial_feature_dir,
    all_samples_dir = all_samples_dir,
    genes = genes, dry_run = dry_run, overwrite = overwrite
  )
  quit(save = "no", status = 0L)
}
task_value <- if (length(task_args)) task_args[[1]] else Sys.getenv("SLURM_ARRAY_TASK_ID", unset = "")
task_id <- suppressWarnings(as.integer(task_value))
if (is.na(task_id) || task_id < 1L || task_id > length(sample_ids)) {
  stop("TASK_ID must be between 1 and ", length(sample_ids), ". Use --list to inspect the mapping.")
}
sample_id <- sample_ids[[task_id]]
input_path <- file.path(output_root, "xenium", "vz", "07_mapped", "rds",
                        paste0(sample_id, "_VZ_QC_Subclusters.rds"))
output_paths <- file.path(
  spatial_feature_dir,
  vapply(genes, function(gene) expression_pdf_name(sample_id, gene), character(1))
)
output_paths <- c(output_paths, file.path(spatial_feature_dir, expression_availability_name(sample_id)))
if (dry_run) {
  compact_dry_run(paste0("VZ Purkinje spatial-expression task ", task_id, "/", length(sample_ids),
                         " [", sample_id, "]"), inputs = c(input_path, scale_limits_path), outputs = output_paths)
  quit(save = "no", status = 0L)
}
existing_outputs <- output_paths[file.exists(output_paths)]
if (length(existing_outputs) && !overwrite) {
  stop("Refusing to overwrite existing Purkinje spatial-expression outputs:\n- ",
       paste(existing_outputs, collapse = "\n- "), "\nUse --overwrite only after review.")
}
source(here("scripts", "xenium_vz_purkinje_expression_plot_sample.R"))
generate_purkinje_expression_spatial_pdfs(sample_id, input_path, spatial_feature_dir, scale_limits_path)
missing_outputs <- output_paths[!file.exists(output_paths)]
if (length(missing_outputs)) stop("Purkinje spatial-expression task did not create:\n- ",
                                  paste(missing_outputs, collapse = "\n- "))
