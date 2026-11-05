#!/usr/bin/env Rscript
# Redraw and merge completed single-reference MetaNeighbor results.
# This is report-only: it never reads an expression object or changes labels.
args <- commandArgs(trailingOnly = TRUE)
keys <- c("aldinger", "sepp", "science", "out")
opt <- list()
for (arg in setdiff(args, "--dry-run")) {
  if (!grepl("^--[^=]+=.+$", arg)) stop("Use --aldinger=DIR --sepp=DIR --science=DIR --out=NEW_DIR [--dry-run].")
  key <- sub("=.*$", "", substring(arg, 3L))
  if (!key %in% keys || !is.null(opt[[key]])) stop("Unknown or repeated option: ", arg)
  opt[[key]] <- sub("^[^=]+=", "", arg)
}
if (!all(keys %in% names(opt))) stop("Supply --aldinger=DIR --sepp=DIR --science=DIR --out=NEW_DIR.")
if (!requireNamespace("here", quietly = TRUE)) stop("Missing here in project renv.")
here::i_am("scripts/xenium_build_metaneighbor_report.R")

resolve <- function(path) if (grepl("^/", path)) path else here::here(path)
inputs <- c(aldinger = resolve(opt$aldinger), sepp = resolve(opt$sepp), science = resolve(opt$science))
out <- resolve(opt$out)
levels <- c("corrected_broad_label", "comb_subcluster")
required_files <- unlist(lapply(levels, function(level) paste0("_", level, "_all_AUROCs.csv")), use.names = FALSE)
required <- lapply(names(inputs), function(ref) c("COMPLETED.txt", paste0(ref, required_files)))
names(required) <- names(inputs)
input_paths <- unlist(lapply(names(inputs), function(ref) file.path(inputs[[ref]], required[[ref]])), use.names = FALSE)
input_info <- file.info(input_paths)
missing <- input_paths[!file.exists(input_paths) | is.na(input_info$size) | input_info$size <= 0]
read_mode <- function(path) {
  mode_path <- file.path(path, "comparison_mode.csv")
  if (!file.exists(mode_path)) stop("Missing comparison_mode.csv: ", path)
  mode <- utils::read.csv(mode_path, stringsAsFactors = FALSE, check.names = FALSE)
  if (nrow(mode) != 1L || !"legacy_query_labels" %in% names(mode)) stop("Invalid comparison_mode.csv: ", mode_path)
  isTRUE(mode$legacy_query_labels[[1L]])
}
modes <- if (!length(missing)) vapply(inputs, read_mode, logical(1)) else logical()
checks <- c(completed_reference_results = !length(missing), consistent_query_label_mode = !length(modes) || length(unique(modes)) == 1L,
            new_output_directory = !file.exists(out), pdfinfo = nzchar(Sys.which("pdfinfo")),
            pdfunite = nzchar(Sys.which("pdfunite")))
if ("--dry-run" %in% args) {
  cat(if (all(checks)) "DRY-RUN PASS" else "DRY-RUN FAIL", " | MetaNeighbor combined report | inputs=", sum(!input_paths %in% missing), "/", length(input_paths), " | checks=", sum(checks), "/", length(checks), "\n", sep = "")
  if (length(missing)) cat("  Missing or empty inputs:\n- ", paste(missing, collapse = "\n- "), "\n", sep = "")
  if (length(modes) && length(unique(modes)) != 1L) cat("  Reference results mix legacy and current query-label modes.\n")
  quit(save = "no", status = if (all(checks)) 0L else 1L)
}
if (!all(checks)) stop("Cannot build MetaNeighbor combined report. Run with --dry-run for details.")
if (!dir.create(out, recursive = TRUE)) stop("Cannot create report output directory: ", out)

run_rscript <- function(script, arguments) {
  status <- system2("Rscript", c("--max-ppsize=500000", script, arguments))
  if (!identical(status, 0L)) stop("Failed report step: ", script)
}
for (ref in names(inputs)) {
  run_rscript("scripts/xenium_redraw_metaneighbor.R", c(
    paste0("--input=", inputs[[ref]]),
    paste0("--out=", file.path(out, paste0(ref, "_white_stars")))
  ))
}
merged_out <- file.path(out, "combined_all_references")
run_rscript("scripts/xenium_merge_metaneighbor_heatmaps.R", c(
  paste0("--input-root=", out), paste0("--out=", merged_out)
))
utils::write.csv(data.frame(reference = names(inputs), completed_result_dir = unname(inputs),
                            legacy_query_labels = unname(modes), stringsAsFactors = FALSE),
                 file.path(out, "source_reference_results.csv"), row.names = FALSE)
writeLines("Complete: redrawn and merged Aldinger, Sepp, and Science MetaNeighbor heatmaps.",
           file.path(out, "COMPLETED.txt"))
cat("Complete MetaNeighbor combined report: ", out, "\n", sep = "")
