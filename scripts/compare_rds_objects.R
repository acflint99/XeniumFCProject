#!/usr/bin/env Rscript
# Read-only comparison of two RDS objects, with Seurat-aware summaries.
#
# Expected runtime for multi-GB single-cell RDS files: 3-20 min total on the
# HPC (low confidence; dominated by RDS decompression and filesystem speed).
# Peak memory is approximately the larger object plus its metadata, because
# objects are loaded one at a time. No object or source RDS is modified.

usage <- paste(
  "Usage:",
  "  Rscript --max-ppsize=500000 scripts/compare_rds_objects.R --first=PATH --second=PATH [--out=REPORT.txt] [--dry-run]",
  "",
  "Loads two RDS files sequentially and prints a compact structural comparison.",
  "--dry-run checks paths and file sizes only; it does not deserialize either RDS.",
  "--out writes the same report and refuses to replace an existing file.",
  sep = "\n"
)

args <- commandArgs(trailingOnly = TRUE)
if ("--help" %in% args) {
  cat(usage, "\n")
  quit(save = "no")
}

value_for <- function(flag) {
  hits <- args[startsWith(args, paste0(flag, "="))]
  if (length(hits) > 1L) stop("Option supplied more than once: ", flag)
  if (!length(hits)) return(NULL)
  value <- sub(paste0("^", flag, "="), "", hits)
  if (!nzchar(value)) stop("Empty value for ", flag)
  value
}

first <- value_for("--first")
second <- value_for("--second")
out <- value_for("--out")
dry_run <- "--dry-run" %in% args
valid_arg <- args %in% c("--dry-run") |
  startsWith(args, "--first=") |
  startsWith(args, "--second=") |
  startsWith(args, "--out=")
if (any(!valid_arg) || is.null(first) || is.null(second)) stop(usage)
if (identical(normalizePath(first, mustWork = FALSE), normalizePath(second, mustWork = FALSE))) {
  stop("--first and --second must name different files.")
}
if (!is.null(out) && file.exists(out)) stop("Refusing to overwrite existing report: ", out)

describe_file <- function(path, label) {
  exists <- file.exists(path)
  bytes <- if (exists) file.info(path)$size else NA_real_
  c(paste0(label, ": ", path),
    paste0("  exists: ", exists),
    paste0("  size (GiB): ", if (is.na(bytes)) "NA" else format(round(bytes / 1024^3, 3), nsmall = 3)))
}

header <- c("# RDS comparison (read-only)",
            paste("Run:", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")), "")
file_lines <- c(describe_file(first, "FIRST"), describe_file(second, "SECOND"))
if (!all(file.exists(c(first, second)))) stop(paste(c(header, file_lines), collapse = "\n"))
if (dry_run) {
  cat(paste(c(header, file_lines,
              "", "Dry run successful: neither RDS was deserialized."), collapse = "\n"), "\n")
  quit(save = "no")
}

fmt <- function(x) if (!length(x)) "<none>" else paste(x, collapse = ", ")
safe <- function(expr, fallback = "<unavailable>") tryCatch(expr, error = function(e) fallback)

summarize_seurat <- function(object, label) {
  if (!requireNamespace("SeuratObject", quietly = TRUE)) {
    return(list(lines = c(paste0(label, " is a Seurat object, but SeuratObject is unavailable for detailed inspection."),
                          "Install/activate the project's existing renv environment; this script never installs packages."),
                cells = NULL, features = NULL, metadata = character()))
  }
  assays <- safe(SeuratObject::Assays(object), character())
  default_assay <- safe(SeuratObject::DefaultAssay(object), "<unavailable>")
  cells <- safe(SeuratObject::Cells(object), NULL)
  metadata <- safe(colnames(object[[]]), character())
  reductions <- safe(names(object@reductions), character())
  graphs <- safe(names(object@graphs), character())
  commands <- safe(names(object@commands), character())
  assay_lines <- unlist(lapply(assays, function(assay_name) {
    assay <- safe(object[[assay_name]], NULL)
    if (is.null(assay)) return(paste0("  assay ", assay_name, ": <unavailable>"))
    layers <- safe(SeuratObject::Layers(assay), character())
    feature_count <- safe(length(SeuratObject::Features(assay)), NA_integer_)
    paste0("  assay ", assay_name, ": ", feature_count, " features; layers=", fmt(layers))
  }), use.names = FALSE)
  active_ident <- safe(as.character(SeuratObject::Idents(object)), character())
  list(
    lines = c(
      paste0(label, " (Seurat)"),
      paste0("  cells: ", length(cells), "; assays: ", fmt(assays), "; default assay: ", default_assay),
      assay_lines,
      paste0("  metadata columns (", length(metadata), "): ", fmt(metadata)),
      paste0("  reductions: ", fmt(reductions)),
      paste0("  graphs: ", fmt(graphs)),
      paste0("  stored commands: ", fmt(commands)),
      paste0("  active identity levels: ", fmt(names(sort(table(active_ident), decreasing = TRUE))))
    ),
    cells = cells,
    features = safe(SeuratObject::Features(object), NULL),
    metadata = metadata
  )
}

summarize_object <- function(path, label) {
  object <- readRDS(path)
  class_text <- paste(class(object), collapse = ", ")
  base_lines <- c(paste0(label, " class: ", class_text),
                  paste0(label, " object.size (GiB): ", format(round(as.numeric(object.size(object)) / 1024^3, 3), nsmall = 3)))
  if (inherits(object, "Seurat")) {
    result <- summarize_seurat(object, label)
    result$lines <- c(base_lines, result$lines)
  } else {
    result <- list(
      lines = c(base_lines,
                paste0(label, " is not a Seurat object. names(): ", fmt(safe(names(object), character()))),
                paste0(label, " dimensions: ", fmt(safe(dim(object), character())))),
      cells = NULL, features = NULL, metadata = character()
    )
  }
  rm(object)
  gc(verbose = FALSE)
  result
}

first_summary <- summarize_object(first, "FIRST")
second_summary <- summarize_object(second, "SECOND")

compare_ids <- function(left, right, what) {
  if (is.null(left) || is.null(right)) return(paste0(what, " overlap: unavailable (not identified for both objects)."))
  shared <- intersect(left, right)
  c(
    paste0(what, ": first=", length(left), "; second=", length(right), "; shared=", length(shared)),
    paste0("  first-only=", length(setdiff(left, right)), "; second-only=", length(setdiff(right, left))),
    paste0("  identical ordered IDs: ", identical(left, right))
  )
}

comparison <- c(
  "", "# Direct comparison",
  compare_ids(first_summary$cells, second_summary$cells, "Cell IDs"),
  compare_ids(first_summary$features, second_summary$features, "Feature IDs"),
  paste0("Metadata columns shared: ", fmt(intersect(first_summary$metadata, second_summary$metadata))),
  "", "# Interpretation guide",
  "A raw count object commonly has only a counts layer and lacks reductions, graphs, cluster identities, and processing commands.",
  "A processed Seurat object commonly has normalized/data layers plus PCA/UMAP/Harmony reductions, neighbor graphs, cluster metadata, or stored commands.",
  "Matching cell IDs with extra reductions/metadata in one object suggests it is a later processing stage; different cell IDs may indicate filtering, subsetting, or distinct inputs.",
  "This report describes object structure. It does not prove the biological provenance of a count matrix or alter either input."
)
report <- c(header, file_lines, "", first_summary$lines, "", second_summary$lines, comparison)
cat(paste(report, collapse = "\n"), "\n")
if (!is.null(out)) writeLines(report, out, useBytes = TRUE)
