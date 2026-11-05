#!/usr/bin/env Rscript

# Read-only spatial diagnostic for distinguishing PDGFRA-positive meningeal
# fibroblast states from OPC-like cells. This script never changes labels or
# writes a Seurat object.

rm(list = ls())
options(bitmapType = "cairo")

suppressPackageStartupMessages({
  library(here)
  library(Seurat)
  library(SeuratObject)
  library(ggplot2)
  library(patchwork)
})
here::i_am("scripts/xenium_vz_rl_diagnostic_meninges_opc_features.R")
source(here("scripts", "R", "config.R"))
source(here("scripts", "color_palette.R"))

usage <- paste(
  "Usage:",
  "  Rscript scripts/xenium_vz_rl_diagnostic_meninges_opc_features.R --list",
  "  Rscript scripts/xenium_vz_rl_diagnostic_meninges_opc_features.R --dry-run [--sample=SAMPLE_ID|--all]",
  "  Rscript scripts/xenium_vz_rl_diagnostic_meninges_opc_features.R --sample=SAMPLE_ID [--overwrite]",
  "  Rscript scripts/xenium_vz_rl_diagnostic_meninges_opc_features.R --all [--overwrite]",
  sep = "\n"
)

args <- commandArgs(trailingOnly = TRUE)
sample_options <- grep("^--sample=", args, value = TRUE)
if (length(sample_options) > 1L) stop("Specify --sample only once.\n", usage)
sample_id <- if (length(sample_options)) sub("^--sample=", "", sample_options) else NULL
flag_args <- args[!startsWith(args, "--sample=")]
valid_flags <- c("--list", "--dry-run", "--all", "--overwrite")
if (any(!flag_args %in% valid_flags) || anyDuplicated(flag_args) ||
    ("--list" %in% flag_args && length(args) != 1L) ||
    ("--all" %in% flag_args && !is.null(sample_id)) ||
    ("--overwrite" %in% flag_args && "--dry-run" %in% flag_args) ||
    (!"--list" %in% flag_args && is.null(sample_id) && !"--all" %in% flag_args)) {
  stop(usage)
}

config <- load_pipeline_config()
samples <- load_sample_manifest(config)
if (!all(c("sample_id") %in% names(samples)) || anyDuplicated(samples$sample_id) ||
    anyNA(samples$sample_id) || any(!nzchar(samples$sample_id))) {
  stop("The active sample manifest has missing, blank, or duplicate sample_id values.")
}
all_sample_ids <- as.character(samples$sample_id)
if ("--list" %in% flag_args) {
  cat(paste(all_sample_ids, collapse = "\n"), "\n", sep = "")
  quit(save = "no")
}
if (!is.null(sample_id) && !sample_id %in% all_sample_ids) {
  stop("Sample is absent from the active manifest: ", sample_id)
}
selected_ids <- if ("--all" %in% flag_args) all_sample_ids else sample_id

features <- c("PDGFRA", "FOXC1", "SLC7A11", "OLIG2", "SOX10")
output_root <- here(config$project$outputs_dir, "xenium", "vz_rl", "diagnostics",
                    "meninges_opc_spatial_features")
input_dir <- here(config$project$outputs_dir, "xenium", "vz_rl", "02_corrected_broad", "rds")
plot_dir <- file.path(output_root, "plots")
table_dir <- file.path(output_root, "tables")
input_paths <- file.path(input_dir, paste0(selected_ids, "_VZ_RL_QC_CorrectedBroad.rds"))
plot_paths <- file.path(plot_dir, paste0(selected_ids, "_MeningesOPC_Features.pdf"))
availability_paths <- file.path(table_dir, paste0(selected_ids, "_MeningesOPC_FeatureAvailability.csv"))
summary_paths <- file.path(table_dir, paste0(selected_ids, "_MeningesOPC_ExpressionByBroadLabel.csv"))
provenance_paths <- file.path(table_dir, paste0(selected_ids, "_MeningesOPC_Provenance.csv"))
output_paths <- c(plot_paths, availability_paths, summary_paths, provenance_paths)
packages <- c("Seurat", "SeuratObject", "ggplot2", "patchwork", "Matrix")
checks <- vapply(packages, requireNamespace, logical(1), quietly = TRUE)
checks <- c(checks, cairo_pdf_device = capabilities("cairo"))

if ("--dry-run" %in% flag_args) {
  ok <- compact_dry_run(
    "Meninges-versus-OPC spatial feature diagnostic (paths only; no RDS loading)",
    inputs = input_paths, outputs = output_paths,
    checks = c(checks, sample_manifest_unique = !anyDuplicated(all_sample_ids))
  )
  cat("Selected samples: ", length(selected_ids), "; features: ",
      paste(features, collapse = ", "), "\n", sep = "")
  quit(save = "no", status = if (ok) 0L else 1L)
}
if (!all(checks)) stop("Failed checks: ", paste(names(checks)[!checks], collapse = ", "))
if (any(!file.exists(input_paths))) {
  stop("Missing corrected-broad input(s): ", paste(input_paths[!file.exists(input_paths)], collapse = "; "))
}
existing <- output_paths[file.exists(output_paths)]
if (length(existing) && !"--overwrite" %in% flag_args) {
  stop("Refusing to replace existing diagnostic output(s): ",
       paste(existing, collapse = "; "), ". Review them before using --overwrite.")
}
dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)

for (i in seq_along(selected_ids)) {
  id <- selected_ids[[i]]
  input <- input_paths[[i]]
  message("Loading ", i, "/", length(selected_ids), ": ", id)
  object <- readRDS(input)
  metadata <- object[[]]
  required_metadata <- c("corrected_broad_label")
  missing_metadata <- setdiff(required_metadata, names(metadata))
  if (ncol(object) == 0L || anyDuplicated(colnames(object)) ||
      !identical(rownames(metadata), colnames(object)) || length(missing_metadata)) {
    stop(id, " has invalid cell IDs/metadata; required metadata: ",
         paste(required_metadata, collapse = ", "))
  }
  if (!"Xenium" %in% Assays(object) || !length(Images(object))) {
    stop(id, " lacks the Xenium assay or a spatial image.")
  }
  SeuratObject::DefaultAssay(object) <- "Xenium"
  availability <- data.frame(
    sample_id = id,
    feature = features,
    available = features %in% rownames(object[["Xenium"]]),
    stringsAsFactors = FALSE
  )
  if (any(!availability$available)) {
    stop(id, " lacks diagnostic feature(s): ",
         paste(availability$feature[!availability$available], collapse = ", "))
  }
  labels <- as.character(metadata$corrected_broad_label)
  if (anyNA(labels) || any(!nzchar(labels))) {
    stop(id, " has missing or blank corrected_broad_label values.")
  }
  present_labels <- intersect(celltype_order, unique(labels))
  unexpected_labels <- setdiff(unique(labels), present_labels)
  if (length(unexpected_labels)) {
    stop(id, " has corrected broad label(s) absent from the shared order: ",
         paste(unexpected_labels, collapse = ", "))
  }
  object$corrected_broad_label <- factor(labels, levels = present_labels)

  label_plot <- ImageDimPlot(
    object, group.by = "corrected_broad_label", size = 0.7,
    cols = resolve_cluster_colors(present_labels)
  ) + ggtitle("Corrected broad labels")
  feature_plots <- SpatialFeaturePlot(object, features = features, pt.size.factor = 1.6)
  report <- label_plot + feature_plots +
    plot_layout(ncol = 3) +
    plot_annotation(
      title = paste(id, "Meninges-versus-OPC spatial marker review"),
      subtitle = paste(
        "PDGFRA alone is not OPC-specific. Compare PDGFRA with meningeal markers",
        "(FOXC1, SLC7A11) and OPC markers (OLIG2, SOX10)."
      )
    )
  grDevices::cairo_pdf(plot_paths[[i]], width = 18, height = 12, onefile = FALSE)
  print(report)
  grDevices::dev.off()

  data_layer <- SeuratObject::Layers(object[["Xenium"]], search = "^data($|\\.)")
  if (length(data_layer) != 1L) {
    stop(id, " must have exactly one normalized Xenium data layer; found: ",
         paste(data_layer, collapse = ", "))
  }
  values <- SeuratObject::LayerData(object[["Xenium"]], layer = data_layer)
  if (!all(features %in% rownames(values)) || !setequal(colnames(values), colnames(object))) {
    stop(id, " has incomplete or misaligned normalized Xenium expression data.")
  }
  summary_rows <- lapply(present_labels, function(label) {
    selected <- which(labels == label)
    data.frame(
      sample_id = id,
      corrected_broad_label = label,
      feature = features,
      cells = length(selected),
      pct_detected = 100 * Matrix::rowMeans(values[features, selected, drop = FALSE] > 0),
      mean_normalized_expression = Matrix::rowMeans(values[features, selected, drop = FALSE]),
      stringsAsFactors = FALSE
    )
  })
  expression_summary <- do.call(rbind, summary_rows)
  if (any(!is.finite(expression_summary$pct_detected)) ||
      any(!is.finite(expression_summary$mean_normalized_expression))) {
    stop(id, " produced non-finite expression summaries.")
  }
  provenance <- data.frame(
    sample_id = id,
    input_path = normalizePath(input, mustWork = TRUE),
    input_size_bytes = as.numeric(file.info(input)$size),
    input_mtime = as.character(file.info(input)$mtime),
    output_plot = normalizePath(plot_paths[[i]], mustWork = TRUE),
    features = paste(features, collapse = ";"),
    label_column = "corrected_broad_label",
    cells = ncol(object),
    stringsAsFactors = FALSE
  )
  write.csv(availability, availability_paths[[i]], row.names = FALSE)
  write.csv(expression_summary, summary_paths[[i]], row.names = FALSE)
  write.csv(provenance, provenance_paths[[i]], row.names = FALSE)
  rm(object, metadata, availability, labels, label_plot, feature_plots, report,
     values, summary_rows, expression_summary, provenance)
  gc(verbose = FALSE)
}

message("Completed ", length(selected_ids), " read-only Meninges-versus-OPC spatial feature diagnostic(s): ", output_root)
