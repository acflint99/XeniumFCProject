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

combine_purkinje_expression_pdfs <- function(page_map, report_root, genes, dry_run, overwrite) {
  pdf_tools <- Sys.which(c("pdfinfo", "pdfunite"))
  missing_tools <- names(pdf_tools)[!nzchar(pdf_tools)]
  if (length(missing_tools)) stop("Required Poppler command(s) are unavailable: ",
                                  paste(missing_tools, collapse = ", "))
  sample_ids <- as.character(page_map$sample_id)
  for (gene in genes) {
    input_paths <- file.path(report_root, sample_ids, vapply(
      sample_ids, expression_pdf_name, character(1), gene = gene
    ))
    output_pdf <- file.path(report_root, paste0("Xenium_VZ_Purkinje_", gene,
                                                "_AllSamples_SpatialFeature.pdf"))
    output_manifest <- sub("\\.pdf$", "_manifest.csv", output_pdf)
    missing_inputs <- input_paths[!file.exists(input_paths)]
    if (length(missing_inputs)) {
      stop(gene, " is missing ", length(missing_inputs), " manifest-defined spatial PDF(s):\n- ",
           paste(missing_inputs, collapse = "\n- "))
    }
    input_info <- file.info(input_paths)
    invalid_inputs <- input_paths[is.na(input_info$size) | input_info$size < 10000L]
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
    temporary_pdf <- tempfile(pattern = paste0(".", gene, "_"), tmpdir = report_root, fileext = ".pdf")
    temporary_manifest <- tempfile(pattern = paste0(".", gene, "_"), tmpdir = report_root, fileext = ".csv")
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
valid_options <- c("--dry-run", "--overwrite", "--combine")
unknown_options <- args[startsWith(args, "--") & !args %in% valid_options]
if (length(unknown_options)) stop("Unknown option(s): ", paste(unknown_options, collapse = ", "))
dry_run <- "--dry-run" %in% args
overwrite <- "--overwrite" %in% args
combine_reports <- "--combine" %in% args
if (dry_run && overwrite) stop("--dry-run and --overwrite cannot be combined.")
task_args <- args[!args %in% valid_options]
if (length(task_args) > 1L || (combine_reports && length(task_args))) {
  stop("Usage: Rscript scripts/xenium_vz_09c_purkinje_expression_spatial.R [--list | --combine [--dry-run|--overwrite] | [--dry-run|--overwrite] TASK_ID]")
}
output_root <- here(config$project$outputs_dir)
output_base <- file.path(output_root, "xenium", "vz", "09c_purkinje_spatial_expression")
if (combine_reports) {
  combine_purkinje_expression_pdfs(
    page_map = build_stage8_pcw_page_map(config, samples), report_root = output_base,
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
sample_dir <- file.path(output_base, sample_id)
output_paths <- file.path(sample_dir, vapply(genes, expression_pdf_name, character(1), sample_id = sample_id))
if (dry_run) {
  compact_dry_run(paste0("VZ Purkinje spatial-expression task ", task_id, "/", length(sample_ids),
                         " [", sample_id, "]"), inputs = input_path, outputs = output_paths)
  quit(save = "no", status = 0L)
}
existing_outputs <- output_paths[file.exists(output_paths)]
if (length(existing_outputs) && !overwrite) {
  stop("Refusing to overwrite existing Purkinje spatial-expression outputs:\n- ",
       paste(existing_outputs, collapse = "\n- "), "\nUse --overwrite only after review.")
}
source(here("scripts", "xenium_vz_purkinje_expression_plot_sample.R"))
generate_purkinje_expression_spatial_pdfs(sample_id, input_path, sample_dir)
missing_outputs <- output_paths[!file.exists(output_paths)]
if (length(missing_outputs)) stop("Purkinje spatial-expression task did not create:\n- ",
                                  paste(missing_outputs, collapse = "\n- "))
