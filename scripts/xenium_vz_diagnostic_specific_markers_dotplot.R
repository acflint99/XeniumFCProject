#!/usr/bin/env Rscript
# Read-only diagnostic DotPlot using markers nominated from the VZ top-marker heatmap.
suppressPackageStartupMessages(library(here))
here::i_am("scripts/xenium_vz_diagnostic_specific_markers_dotplot.R")
source(here("scripts", "R", "config.R"))
source(here("scripts", "color_palette.R"))

args <- commandArgs(trailingOnly = TRUE)
if (any(!args %in% c("--dry-run", "--overwrite")) ||
    all(c("--dry-run", "--overwrite") %in% args)) {
  stop("Use --dry-run or --overwrite, or no arguments.")
}

config <- load_pipeline_config()
marker_sets <- list(
  "Immature Purkinjes" = c("NREP", "DCX"),
  "Purkinjes 1" = c("PTGER3", "CNTNAP4"),
  "Purkinjes 2" = c("CDH13", "EBF1"),
  "Purkinjes 3" = c("TMEFF2", "TRPC3"),
  # Cluster-22 differential markers, also observed in UBC populations.
  "Purkinjes 4" = c("CBLN1", "RELN", "ZIC2"),
  "Maturing Purkinjes" = c("CALB1", "VSTM2L", "EBF2"),
  "GABA Progenitors" = c("NEUROG2", "NHLH2", "PAX2", "TFAP2B"),
  "MLIs" = c("GRIK3", "LRRTM1"),
  "Golgi Cells" = c("NXPH2", "CDH22"),
  "Radial Glia" = c("SOX2", "SLC1A3", "TNC", "AQP4", "FOXJ1"),
  "Cycling Radial Glia" = c("TOP2A", "MYBL2", "RRM2", "FANCI", "TYMS", "CHEK1")
)
groups <- names(marker_sets)
input <- here(
  config$project$outputs_dir, "xenium", "vz", "06_subclusters", "rds",
  "Xenium_VZ_subclusters.rds"
)
root <- here(
  config$project$outputs_dir, "xenium", "vz", "diagnostics",
  "specific_heatmap_markers"
)
prefix <- "Xenium_VZ_SpecificHeatmapMarker"
paths <- c(
  pdf = file.path(root, "plots", paste0(prefix, "_DotPlot.pdf")),
  tiff = file.path(root, "plots", paste0(prefix, "_DotPlot.tif")),
  availability = file.path(root, "tables", paste0(prefix, "_Availability.csv")),
  expression = file.path(root, "tables", paste0(prefix, "_Expression.csv")),
  counts = file.path(root, "tables", paste0(prefix, "_CellCounts.csv")),
  provenance = file.path(root, "tables", paste0(prefix, "_Provenance.csv"))
)
packages <- c("Seurat", "SeuratObject", "ggplot2", "scales", "Cairo")
checks <- vapply(packages, requireNamespace, logical(1), quietly = TRUE)
checks <- c(checks, cairo = capabilities("cairo"))

if ("--dry-run" %in% args) {
  ok <- compact_dry_run(
    "VZ specific heatmap-marker DotPlot (paths only; no RDS loading)",
    inputs = input, outputs = paths, checks = checks
  )
  cat("Groups: ", paste(groups, collapse = "; "), "\n", sep = "")
  quit(save = "no", status = if (ok) 0L else 1L)
}
if (!all(checks)) stop("Failed checks: ", paste(names(checks)[!checks], collapse = ", "))
if (!file.exists(input)) stop("Missing annotated VZ object: ", input)
if (any(file.exists(paths)) && !"--overwrite" %in% args) {
  stop("Diagnostic outputs already exist; review before using --overwrite.")
}

message(Sys.time(), ": loading annotated VZ object: ", input)
object <- readRDS(input)
metadata <- object[[]]
if (!"VZ_subcluster" %in% names(metadata) || anyDuplicated(colnames(object)) ||
    !identical(rownames(metadata), colnames(object))) {
  stop("Invalid VZ object: VZ_subcluster metadata and unique aligned cells are required.")
}
required_groups <- c("Immature Purkinjes", "Purkinjes 1", "Purkinjes 2",
                     "Purkinjes 3", "Purkinjes 4", "Maturing Purkinjes")
missing_required <- setdiff(required_groups, as.character(metadata$VZ_subcluster))
if (length(missing_required)) {
  stop("Expected Purkinje identities missing: ", paste(missing_required, collapse = ", "))
}
absent_optional <- setdiff(groups, as.character(metadata$VZ_subcluster))
if (length(absent_optional)) {
  message("Omitting unobserved optional identity panels: ", paste(absent_optional, collapse = ", "))
}
marker_sets <- marker_sets[!names(marker_sets) %in% absent_optional]
groups <- names(marker_sets)
if (!"Xenium" %in% names(object@assays)) stop("Missing Xenium assay.")

availability <- data.frame(
  identity = rep(names(marker_sets), lengths(marker_sets)),
  gene = unname(unlist(marker_sets, use.names = FALSE)),
  stringsAsFactors = FALSE
)
availability$present <- availability$gene %in% rownames(object[["Xenium"]])
available_sets <- lapply(marker_sets, function(markers) {
  markers[markers %in% rownames(object[["Xenium"]])]
})
empty_groups <- names(available_sets)[!lengths(available_sets)]
if (length(empty_groups)) {
  stop("No requested markers are available for: ", paste(empty_groups, collapse = ", "))
}
features <- unique(unlist(available_sets, use.names = FALSE))
selected_cells <- rownames(metadata)[metadata$VZ_subcluster %in% groups]

Seurat::DefaultAssay(object) <- "Xenium"
object <- subset(object, cells = selected_cells, features = features)
layers <- SeuratObject::Layers(object[["Xenium"]], search = "^data($|[.])")
if (!length(layers)) stop("Normalized Xenium data are missing; this diagnostic does not normalize.")
if (length(layers) > 1L) {
  object <- SeuratObject::JoinLayers(object, assay = "Xenium", layers = "^data($|[.])", new = "data")
}
object$VZ_subcluster <- factor(as.character(object$VZ_subcluster), levels = rev(groups))
Seurat::Idents(object) <- "VZ_subcluster"

plot <- workflow_dotplot(
  object, features = available_sets, assay = "Xenium", idents = rev(groups),
  cluster.idents = FALSE, scale = TRUE
) +
  ggplot2::labs(
    title = "VZ subclusters: specific markers nominated from top-marker heatmap",
    subtitle = "Existing reviewed labels; gene-wise scaled expression",
    x = NULL, y = NULL
  )
if (any(!is.finite(as.matrix(plot$data[, c("avg.exp", "pct.exp", "avg.exp.scaled")])))) {
  stop("Non-finite DotPlot expression summaries; no outputs written.")
}
expected_rows <- length(unique(unlist(available_sets, use.names = FALSE))) * length(groups)
if (nrow(plot$data) != expected_rows) stop("Incomplete gene-by-group expression summary.")

dimensions <- workflow_dotplot_dimensions(plot, minimum_width = 18, feature_spacing = 0.27)
strip_colors <- vz_palette[names(available_sets)]
display <- workflow_dotplot_grob(plot, strip_colors = strip_colors)
counts <- as.data.frame(table(object$orig.ident, object$VZ_subcluster), stringsAsFactors = FALSE)
names(counts) <- c("sample_id", "VZ_subcluster", "cells")
counts <- counts[counts$cells > 0L, , drop = FALSE]
if (sum(counts$cells) != ncol(object)) stop("Plotted cell counts do not reconcile.")

for (directory in unique(dirname(paths))) dir.create(directory, recursive = TRUE, showWarnings = FALSE)
ggplot2::ggsave(paths[["pdf"]], display, device = grDevices::cairo_pdf,
                width = dimensions[["width"]], height = dimensions[["height"]], bg = "white")
Cairo::CairoTIFF(paths[["tiff"]], width = dimensions[["width"]], height = dimensions[["height"]],
                 units = "in", res = 600)
grid::grid.newpage()
grid::grid.draw(display)
grDevices::dev.off()
write.csv(availability, paths[["availability"]], row.names = FALSE)
write.csv(plot$data, paths[["expression"]], row.names = FALSE)
write.csv(counts, paths[["counts"]], row.names = FALSE)
write.csv(data.frame(
  input_rds = normalizePath(input), input_size = file.info(input)$size,
  input_mtime = as.numeric(file.info(input)$mtime), plotted_cells = ncol(object),
  assay = "Xenium", layer = "data", group_by = "VZ_subcluster",
  groups = paste(groups, collapse = ";"),
  marker_source = "Top-marker heatmap candidates plus CBLN1, RELN, ZIC2 depth-matched cluster-22 signals; latter overlap UBC expression",
  omitted_unobserved_groups = paste(absent_optional, collapse = ";"),
  scaling = "Gene-wise z-score across plotted identities, clipped to [-2.5,2.5]",
  pdf_path = paths[["pdf"]], tiff_path = paths[["tiff"]]
), paths[["provenance"]], row.names = FALSE)
if (any(is.na(file.info(paths)$size) | file.info(paths)$size <= 0)) stop("Incomplete diagnostic outputs.")
message("Completed: ", paths[["pdf"]])
