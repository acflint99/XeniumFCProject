#!/usr/bin/env Rscript

# Merge the read-only Meninges-versus-OPC diagnostic PDFs in config/samples.csv
# order. This script never reads or modifies a Seurat object.

rm(list = ls())

suppressPackageStartupMessages(library(here))
here::i_am("scripts/xenium_vz_rl_merge_meninges_opc_feature_pdfs.R")
source(here("scripts", "R", "config.R"))

args <- commandArgs(trailingOnly = TRUE)
valid_options <- c("--dry-run", "--overwrite")
if (any(!args %in% valid_options) || anyDuplicated(args) ||
    all(c("--dry-run", "--overwrite") %in% args)) {
  stop("Usage: Rscript scripts/xenium_vz_rl_merge_meninges_opc_feature_pdfs.R [--dry-run|--overwrite]")
}
dry_run <- "--dry-run" %in% args
overwrite <- "--overwrite" %in% args

config <- load_pipeline_config()
samples <- load_sample_manifest(config)
if (!"sample_id" %in% names(samples) || anyDuplicated(samples$sample_id) ||
    anyNA(samples$sample_id) || any(!nzchar(samples$sample_id))) {
  stop("The active sample manifest has missing, blank, or duplicate sample_id values.")
}
sample_ids <- as.character(samples$sample_id)
plot_dir <- here(
  config$project$outputs_dir, "xenium", "vz_rl", "diagnostics",
  "meninges_opc_spatial_features", "plots"
)
input_paths <- file.path(plot_dir, paste0(sample_ids, "_MeningesOPC_Features.pdf"))
output_pdf <- file.path(plot_dir, "Xenium_VZRL_MeningesOPC_Features_AllSamples.pdf")
output_manifest <- file.path(
  plot_dir, "Xenium_VZRL_MeningesOPC_Features_AllSamples_manifest.csv"
)
pdf_tools <- Sys.which(c("pdfinfo", "pdfunite"))

if (dry_run) {
  ok <- compact_dry_run(
    "Meninges-versus-OPC diagnostic PDF merge (paths only; no RDS loading)",
    inputs = input_paths,
    outputs = c(output_pdf, output_manifest),
    checks = c(
      sample_manifest_unique = !anyDuplicated(sample_ids),
      pdfinfo_available = nzchar(pdf_tools[["pdfinfo"]]),
      pdfunite_available = nzchar(pdf_tools[["pdfunite"]])
    )
  )
  cat("Expected sample PDFs: ", length(sample_ids), "; expected combined pages: ",
      length(sample_ids), "; order: config/samples.csv\n", sep = "")
  quit(save = "no", status = if (ok) 0L else 1L)
}

missing_tools <- names(pdf_tools)[!nzchar(pdf_tools)]
if (length(missing_tools)) {
  stop(
    "Required Poppler command(s) are unavailable: ", paste(missing_tools, collapse = ", "),
    ". Load the Cheaha Poppler module; do not install packages from this script."
  )
}
missing_inputs <- input_paths[!file.exists(input_paths)]
if (length(missing_inputs)) {
  stop(
    "Cannot merge Meninges-versus-OPC diagnostic PDFs; missing ",
    length(missing_inputs), " manifest-defined file(s):\n- ",
    paste(missing_inputs, collapse = "\n- ")
  )
}
input_info <- file.info(input_paths)
empty_inputs <- input_paths[is.na(input_info$size) | input_info$size <= 0L]
if (length(empty_inputs)) {
  stop("Cannot merge empty diagnostic PDF(s):\n- ", paste(empty_inputs, collapse = "\n- "))
}
existing_outputs <- c(output_pdf, output_manifest)[file.exists(c(output_pdf, output_manifest))]
if (length(existing_outputs) && !overwrite) {
  stop(
    "Refusing to replace existing merged diagnostic output(s):\n- ",
    paste(existing_outputs, collapse = "\n- "), "\nUse --overwrite only after review."
  )
}

pdf_page_count <- function(path) {
  result <- suppressWarnings(system2(
    pdf_tools[["pdfinfo"]], shQuote(path), stdout = TRUE, stderr = TRUE
  ))
  status <- attr(result, "status")
  if (!is.null(status) && status != 0L) {
    stop("pdfinfo failed for ", path, ":\n", paste(result, collapse = "\n"))
  }
  page_line <- grep("^Pages:[[:space:]]+[0-9]+", result, value = TRUE)
  if (length(page_line) != 1L) stop("Could not determine PDF page count for ", path)
  as.integer(sub("^Pages:[[:space:]]+", "", page_line))
}

input_pages <- vapply(input_paths, pdf_page_count, integer(1))
wrong_pages <- input_paths[input_pages != 1L]
if (length(wrong_pages)) {
  stop(
    "Each diagnostic sample PDF must have exactly one page; incorrect input(s):\n- ",
    paste(paste0(wrong_pages, " (", input_pages[input_pages != 1L], " pages)"), collapse = "\n- ")
  )
}

temporary_pdf <- tempfile(pattern = ".meninges_opc_merge_", tmpdir = plot_dir, fileext = ".pdf")
temporary_manifest <- tempfile(pattern = ".meninges_opc_merge_manifest_", tmpdir = plot_dir, fileext = ".csv")
on.exit(unlink(c(temporary_pdf, temporary_manifest), force = TRUE), add = TRUE)
merge_result <- suppressWarnings(system2(
  pdf_tools[["pdfunite"]], c(shQuote(input_paths), shQuote(temporary_pdf)),
  stdout = TRUE, stderr = TRUE
))
merge_status <- attr(merge_result, "status")
if (!is.null(merge_status) && merge_status != 0L) {
  stop("pdfunite failed:\n", paste(merge_result, collapse = "\n"))
}
if (!file.exists(temporary_pdf) || file.info(temporary_pdf)$size <= 0L) {
  stop("pdfunite did not create a valid temporary merged PDF.")
}
combined_pages <- pdf_page_count(temporary_pdf)
if (combined_pages != length(sample_ids)) {
  stop("Combined PDF has ", combined_pages, " pages; expected ", length(sample_ids), ".")
}

manifest <- data.frame(
  page = seq_along(sample_ids),
  sample_id = sample_ids,
  input_pdf = normalizePath(input_paths, mustWork = TRUE),
  input_bytes = as.numeric(input_info$size),
  input_modified = format(input_info$mtime, "%Y-%m-%d %H:%M:%S %Z"),
  combined_pdf = normalizePath(output_pdf, mustWork = FALSE),
  combined_page_count = combined_pages,
  stringsAsFactors = FALSE
)
write.csv(manifest, temporary_manifest, row.names = FALSE)
if (!file.rename(temporary_pdf, output_pdf)) {
  stop("Could not atomically place the verified merged PDF at ", output_pdf)
}
if (!file.rename(temporary_manifest, output_manifest)) {
  stop("Merged PDF was created, but its page manifest could not be placed at ", output_manifest)
}
if (pdf_page_count(output_pdf) != length(sample_ids)) {
  stop("Final merged PDF failed page-count verification.")
}
message(
  "Merged ", length(sample_ids), " one-page diagnostic PDFs in config/samples.csv order:\n- ",
  output_pdf, "\nCreated page manifest:\n- ", output_manifest
)
