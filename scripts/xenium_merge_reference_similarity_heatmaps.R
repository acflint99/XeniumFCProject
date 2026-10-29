#!/usr/bin/env Rscript
# Merge redrawn Spearman heatmaps across original references by Xenium label level.
# Expected runtime <1 minute; no expression objects are loaded.
args <- commandArgs(trailingOnly = TRUE)
allowed <- c("input", "out")
opt <- list()
for (arg in setdiff(args, "--dry-run")) {
  if (!grepl("^--[^=]+=.+$", arg)) stop("Use --input=REDRAW_OUTPUT --out=NEW_DIR [--dry-run].")
  key <- sub("=.*$", "", substring(arg, 3L))
  if (!key %in% allowed || !is.null(opt[[key]])) stop("Unknown/repeated option: ", arg)
  opt[[key]] <- sub("^[^=]+=", "", arg)
}
if (!all(allowed %in% names(opt))) stop("Supply --input=REDRAW_OUTPUT and --out=NEW_DIR.")
if (!requireNamespace("here", quietly = TRUE)) stop("Missing here in project renv.")
here::i_am("scripts/xenium_merge_reference_similarity_heatmaps.R")
resolve <- function(path) if (grepl("^/", path)) path else here::here(path)
input <- resolve(opt$input)
out <- resolve(opt$out)
refs <- c("aldinger", "sepp", "science")
levels <- c("corrected_broad_label", "comb_subcluster")
pdfinfo <- Sys.which("pdfinfo")
pdfunite <- Sys.which("pdfunite")
if (!nzchar(pdfinfo) || !nzchar(pdfunite)) stop("This merge requires Poppler commands pdfinfo and pdfunite. Load the Cheaha Poppler module; do not install packages from this script.")
if (file.exists(out)) stop("Output exists; choose a new directory: ", out)
if (!file.exists(file.path(input, "comparison_mode.csv"))) stop("Input must be a completed Spearman redraw output directory.")
page_count <- function(path) {
  result <- suppressWarnings(system2(pdfinfo, shQuote(path), stdout = TRUE, stderr = TRUE))
  if (!is.null(attr(result, "status")) && attr(result, "status") != 0L) stop("pdfinfo failed for ", path, ":\n", paste(result, collapse = "\n"))
  line <- grep("^Pages:[[:space:]]+[0-9]+", result, value = TRUE)
  if (length(line) != 1L) stop("Could not read page count for ", path)
  as.integer(sub("^Pages:[[:space:]]+", "", line))
}
input_paths <- lapply(levels, function(level) file.path(input, "heatmaps", paste0(refs, "_", level, "_heatmaps.pdf")))
names(input_paths) <- levels
for (level in levels) {
  missing <- input_paths[[level]][!file.exists(input_paths[[level]])]
  if (length(missing)) stop("Missing redraw PDFs for ", level, ":\n- ", paste(missing, collapse = "\n- "))
  invalid <- input_paths[[level]][file.info(input_paths[[level]])$size <= 0L]
  if (length(invalid)) stop("Empty redraw PDFs for ", level, ":\n- ", paste(invalid, collapse = "\n- "))
}
pages <- lapply(input_paths, function(paths) vapply(paths, page_count, integer(1)))
if ("--dry-run" %in% args) {
  for (level in levels) cat("DRY-RUN PASS | ", level, " | references=", paste(refs, collapse = ","), " | input pages=", paste(pages[[level]], collapse = ","), " | merged pages=", sum(pages[[level]]), "\n", sep = "")
  quit(save = "no")
}
if (!dir.create(out, recursive = TRUE)) stop("Cannot create merge output directory.")
manifest <- list()
for (level in levels) {
  output <- file.path(out, paste0("Spearman_all_references_", level, "_heatmaps.pdf"))
  temporary <- tempfile(pattern = ".spearman_merge_", tmpdir = out, fileext = ".pdf")
  on.exit(unlink(temporary, force = TRUE), add = TRUE)
  result <- suppressWarnings(system2(pdfunite, c(shQuote(input_paths[[level]]), shQuote(temporary)), stdout = TRUE, stderr = TRUE))
  if (!is.null(attr(result, "status")) && attr(result, "status") != 0L) stop("pdfunite failed for ", level, ":\n", paste(result, collapse = "\n"))
  if (!file.exists(temporary) || file.info(temporary)$size <= 0L) stop("pdfunite did not create a valid merged PDF for ", level)
  observed_pages <- page_count(temporary)
  expected_pages <- sum(pages[[level]])
  if (observed_pages != expected_pages) stop("Merged ", level, " PDF has ", observed_pages, " pages; expected ", expected_pages)
  if (!file.rename(temporary, output)) stop("Could not finalize merged PDF: ", output)
  manifest[[level]] <- data.frame(level = level, reference = refs, input_pdf = normalizePath(input_paths[[level]], mustWork = TRUE), input_pages = pages[[level]], output_pdf = normalizePath(output, mustWork = TRUE), merged_pages = observed_pages, stringsAsFactors = FALSE)
}
write.csv(do.call(rbind, manifest), file.path(out, "merged_heatmap_manifest.csv"), row.names = FALSE)
writeLines("Complete: broad and subcluster Spearman PDFs merged in Aldinger, Sepp, Science order.", file.path(out, "COMPLETED.txt"))
cat("Merged PDFs:", out, "\n")
