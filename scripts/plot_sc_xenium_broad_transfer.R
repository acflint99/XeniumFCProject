#!/usr/bin/env Rscript
# Plot-only report for Xenium corrected_broad_label predictions transferred to
# the panel-matched single-cell query. The annotated input RDS is never altered.
# Expected HPC runtime: 20-90 min (low confidence; RDS I/O and sampled marker
# testing dominate). --dry-run checks paths only and does not load an RDS.
# UMAP only: about 2-10 min on Cheaha, primarily for loading the query RDS.

args <- commandArgs(trailingOnly = TRUE)
usage <- paste(
  "Usage: Rscript --max-ppsize=500000 scripts/plot_sc_xenium_broad_transfer.R",
  "       [--input=ANNOTATED.rds] [--out-dir=DIR] [--umap-only] [--dry-run|--overwrite]",
  "",
  "Creates protected UMAP, broad-marker DotPlot, and sampled broad-label heatmap",
  "in TIFF/PDF formats plus a top-marker CSV and plot manifest.",
  "--umap-only exports just the transferred-label UMAP as TIFF and PDF.", sep = "\n"
)
if ("--help" %in% args) { cat(usage, "\n"); quit(save = "no") }
arg_value <- function(name, default) {
  hit <- args[startsWith(args, paste0(name, "="))]
  if (length(hit) > 1L) stop("Repeated option: ", name)
  if (!length(hit)) return(default)
  value <- sub(paste0("^", name, "="), "", hit)
  if (!nzchar(value)) stop("Empty option: ", name)
  value
}
input <- arg_value("--input", "outputs/references/zluo_fetal_sc/rds/02_xenium5k_xenium_broad_labels.rds")
out_dir <- arg_value("--out-dir", "outputs/references/zluo_fetal_sc/plots")
umap_only <- "--umap-only" %in% args
dry_run <- "--dry-run" %in% args
overwrite <- "--overwrite" %in% args
valid <- args %in% c("--umap-only", "--dry-run", "--overwrite") |
  startsWith(args, "--input=") | startsWith(args, "--out-dir=")
if (any(!valid) || (dry_run && overwrite)) stop(usage)
outputs <- file.path(out_dir, c(
  "ZluoSC_XeniumCorrectedBroad_UMAP.tif",
  "ZluoSC_XeniumCorrectedBroad_UMAP.pdf",
  "ZluoSC_XeniumCorrectedBroad_DotPlot.tif",
  "ZluoSC_XeniumCorrectedBroad_DotPlot.pdf",
  "ZluoSC_XeniumCorrectedBroad_Heatmap.tif",
  "ZluoSC_XeniumCorrectedBroad_Heatmap.pdf",
  "ZluoSC_XeniumCorrectedBroad_Heatmap_marker_summary.csv",
  "ZluoSC_XeniumCorrectedBroad_ConfidenceScore_UMAP.tif",
  "ZluoSC_XeniumCorrectedBroad_ConfidenceScore_UMAP.pdf",
  "ZluoSC_XeniumCorrectedBroad_Confidence_distribution.tif",
  "ZluoSC_XeniumCorrectedBroad_Confidence_distribution.pdf",
  "ZluoSC_XeniumCorrectedBroad_Confidence_summary.csv",
  "ZluoSC_XeniumCorrectedBroad_plot_manifest.csv"
))
if (umap_only) outputs <- outputs[1:2]
cat("Input:", input, "\nPlot directory:", out_dir, "\n")
if (!file.exists(input)) stop("Annotated single-cell input does not exist: ", input)
if (dry_run) {
  cat("Dry run successful: input exists; no RDS was loaded.\nExpected outputs:\n",
      paste(outputs, collapse = "\n"), "\n", sep = "")
  quit(save = "no")
}
existing <- outputs[file.exists(outputs)]
if (length(existing) && !overwrite) {
  stop("Refusing to overwrite existing report output(s):\n- ", paste(existing, collapse = "\n- "),
       "\nReview them first; use --overwrite only for an intentional replacement.")
}

suppressPackageStartupMessages({
  library(here)
  library(Seurat)
  library(Cairo)
  library(dplyr)
  library(ggplot2)
  library(patchwork)
})
source(here("scripts", "color_palette.R"))
set.seed(42L)
object <- readRDS(input)
if (!inherits(object, "Seurat")) stop("Annotated input is not a Seurat object.")
if (!"RNA" %in% Assays(object)) stop("Annotated input lacks RNA assay.")
DefaultAssay(object) <- "RNA"
if (!"xenium_predicted.id" %in% colnames(object[[]])) {
  stop("Annotated input lacks xenium_predicted.id; rerun the completed label-transfer stage.")
}
if (!"umap" %in% Reductions(object)) stop("Annotated input lacks its query UMAP.")
if (anyDuplicated(Cells(object)) || !identical(rownames(object[[]]), Cells(object))) {
  stop("Annotated input has duplicate or misaligned cell IDs/metadata.")
}
labels <- trimws(as.character(object$xenium_predicted.id))
if (anyNA(labels) || any(!nzchar(labels))) stop("Transferred broad labels contain missing or blank values.")
label_levels <- c(intersect(celltype_order, unique(labels)), setdiff(sort(unique(labels)), celltype_order))
validate_palette(label_levels)
label_colors <- resolve_cluster_colors(label_levels)
object$xenium_predicted.id <- factor(labels, levels = label_levels)
umap_xy <- Embeddings(object, "umap")
if (!identical(rownames(umap_xy), Cells(object)) || ncol(umap_xy) < 2L || any(!is.finite(umap_xy[, 1:2]))) {
  stop("Query UMAP coordinates are invalid or not aligned to cell IDs.")
}
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
save_plot <- function(plot, tiff_path, pdf_path, width, height) {
  Cairo::CairoTIFF(tiff_path, width = width, height = height, units = "in", res = 600)
  tryCatch({ if (inherits(plot, "grob")) grid::grid.draw(plot) else print(plot) },
           finally = grDevices::dev.off())
  ggplot2::ggsave(pdf_path, plot = plot, width = width, height = height,
                  device = grDevices::cairo_pdf, limitsize = FALSE)
}

# UMAP: the query embedding was calculated on the same panel-matched object;
# only its display grouping is changed here.
p_umap <- DimPlot(object, reduction = "umap", group.by = "xenium_predicted.id",
                  cols = label_colors, raster = TRUE, shuffle = TRUE, seed = 42L) +
  scale_color_manual(values = label_colors, breaks = label_levels, drop = FALSE,
                     name = "Xenium corrected broad label") +
  labs(title = "Single-cell query: Xenium corrected broad-label transfer", x = "UMAP 1", y = "UMAP 2") +
  theme_classic(base_size = 14) + coord_fixed() +
  guides(color = guide_legend(ncol = 3, byrow = TRUE, override.aes = list(size = 3, alpha = 1))) +
  theme(legend.position = "bottom")
save_plot(p_umap, outputs[[1]], outputs[[2]], width = 12, height = 10)
if (umap_only) {
  sizes <- file.info(outputs)$size
  if (anyNA(sizes) || any(sizes <= 0)) stop("The UMAP TIFF/PDF output set is incomplete.")
  cat("Exported UMAP for", length(labels), "cells and", length(label_levels),
      "transferred broad labels:\n", paste(outputs, collapse = "\n"), "\n")
  quit(save = "no")
}

# DotPlot shares the project marker groups, expression scale, facet colors, and
# TIFF/PDF conventions. Only genes present in this panel-matched query are used.
marker_groups <- lapply(reference_broad_markers(), intersect, y = rownames(object))
marker_groups <- marker_groups[lengths(marker_groups) > 0L]
if (!length(marker_groups)) stop("No configured broad markers are present in the query assay.")
Idents(object) <- factor(object$xenium_predicted.id, levels = rev(label_levels))
p_dot <- workflow_dotplot(object, features = marker_groups, assay = "RNA") +
  labs(title = "Single-cell expression by Xenium corrected broad-label prediction", x = NULL, y = NULL)
dot_dimensions <- workflow_dotplot_dimensions(p_dot)
dot_grob <- workflow_dotplot_grob(p_dot, broad_colors = cluster_colors)
save_plot(dot_grob, outputs[[3]], outputs[[4]], width = dot_dimensions[["width"]], height = dot_dimensions[["height"]])

# Confidence is reported, not used to remove or replace any transferred label.
# `prediction.score.max` is the leading TransferData class score. The top-two
# margin captures ambiguity between the leading and runner-up broad labels.
score_max_column <- "xenium_prediction.score.max"
score_columns <- grep("^xenium_prediction\\.score\\.", colnames(object[[]]), value = TRUE)
score_columns <- setdiff(score_columns, score_max_column)
if (!score_max_column %in% colnames(object[[]]) || length(score_columns) < 2L) {
  stop("Annotated input lacks the per-class Xenium prediction scores required for confidence reporting.")
}
score_matrix <- as.matrix(object[[]][, score_columns, drop = FALSE])
if (any(!is.finite(score_matrix))) stop("Xenium prediction-score matrix contains non-finite values.")
top_one <- object[[score_max_column, drop = TRUE]]
if (any(!is.finite(top_one))) stop("xenium_prediction.score.max contains non-finite values.")
score_matrix[cbind(seq_len(nrow(score_matrix)), max.col(score_matrix, ties.method = "first"))] <- -Inf
top_two_margin <- top_one - apply(score_matrix, 1L, max)
if (any(!is.finite(top_two_margin)) || any(top_two_margin < -1e-8)) {
  stop("Top-two Xenium score margins are invalid.")
}
object$xenium_prediction_top2_margin <- top_two_margin
confidence_data <- data.frame(
  label = as.character(object$xenium_predicted.id), score_max = top_one,
  top2_margin = top_two_margin, stringsAsFactors = FALSE
)
confidence_summary <- confidence_data |>
  dplyr::group_by(label) |>
  dplyr::summarise(
    cells = dplyr::n(), score_median = stats::median(score_max),
    score_iqr = stats::IQR(score_max), margin_median = stats::median(top2_margin),
    margin_iqr = stats::IQR(top2_margin),
    fraction_score_ge_0_4 = mean(score_max >= 0.4),
    fraction_score_ge_0_5 = mean(score_max >= 0.5),
    fraction_score_ge_0_6 = mean(score_max >= 0.6),
    fraction_margin_ge_0_05 = mean(top2_margin >= 0.05),
    fraction_margin_ge_0_10 = mean(top2_margin >= 0.10), .groups = "drop"
  )
confidence_summary <- confidence_summary[match(label_levels, confidence_summary$label), , drop = FALSE]
write.csv(confidence_summary, outputs[[12]], row.names = FALSE)
p_score_umap <- FeaturePlot(object, features = score_max_column, reduction = "umap", raster = TRUE,
                            cols = c("grey92", "#B2182B"), order = TRUE) +
  labs(title = "Transfer confidence: maximum Xenium prediction score", x = "UMAP 1", y = "UMAP 2") +
  theme_classic(base_size = 14) + coord_fixed()
save_plot(p_score_umap, outputs[[8]], outputs[[9]], width = 12, height = 10)
p_score_distribution <- ggplot(confidence_data, aes(x = score_max)) +
  geom_histogram(binwidth = 0.025, boundary = 0, fill = "grey70", color = "white") +
  geom_vline(xintercept = c(0.4, 0.5, 0.6), linetype = "dashed",
             color = c("#1B9E77", "#D95F02", "#7570B3")) +
  scale_x_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.1)) +
  labs(title = "Xenium-to-single-cell transfer confidence", x = "Maximum prediction score", y = "Single cells",
       subtitle = "Dashed lines: 0.4, 0.5, and 0.6; labels are retained regardless of score") +
  theme_classic(base_size = 14)
save_plot(p_score_distribution, outputs[[10]], outputs[[11]], width = 10, height = 7)
rm(score_matrix, confidence_data, confidence_summary, p_score_umap, p_score_distribution)
invisible(gc(verbose = FALSE))

# Perform marker testing on a reproducible balanced sample (up to 500 cells per
# transferred label), then render at most 100 cells per label. This avoids a
# dense all-cell differential-expression/heatmap allocation for 315k cells.
set.seed(42L)
marker_object <- subset(object, downsample = 500)
Idents(marker_object) <- factor(marker_object$xenium_predicted.id, levels = label_levels)
marker_table <- FindAllMarkers(marker_object, only.pos = TRUE, min.pct = 0.25,
                               logfc.threshold = 0.25, max.cells.per.ident = 500,
                               random.seed = 42L, verbose = FALSE)
if (!nrow(marker_table)) stop("No positive markers found for transferred broad labels in the balanced sample.")
top_markers <- marker_table |>
  dplyr::group_by(cluster) |>
  dplyr::slice_max(n = 5, order_by = avg_log2FC, with_ties = FALSE) |>
  dplyr::ungroup()
marker_summary <- data.frame(label = label_levels, stringsAsFactors = FALSE) |>
  dplyr::left_join(
    top_markers |>
      dplyr::group_by(cluster) |>
      dplyr::summarise(markers = paste(gene, collapse = "; "), markers_selected = dplyr::n(), .groups = "drop") |>
      dplyr::rename(label = cluster),
    by = "label"
  )
marker_summary$markers_selected[is.na(marker_summary$markers_selected)] <- 0L
marker_summary$markers[is.na(marker_summary$markers)] <- ""
write.csv(marker_summary, outputs[[7]], row.names = FALSE)
heatmap_genes <- unique(as.character(top_markers$gene))
heatmap_object <- ScaleData(marker_object, features = heatmap_genes, verbose = FALSE)
set.seed(42L)
heatmap_object <- subset(heatmap_object, downsample = 100)
present_levels <- label_levels[label_levels %in% as.character(heatmap_object$xenium_predicted.id)]
Idents(heatmap_object) <- factor(heatmap_object$xenium_predicted.id, levels = present_levels)
ordered_genes <- unlist(lapply(present_levels, function(label) {
  as.character(top_markers$gene[as.character(top_markers$cluster) == label])
}), use.names = FALSE)
p_heatmap <- DoHeatmap(heatmap_object, features = ordered_genes,
                        group.by = "xenium_predicted.id", group.colors = unname(label_colors[present_levels]),
                        size = 3.5, angle = 45, draw.lines = TRUE, raster = FALSE, combine = FALSE)[[1]] +
  scale_fill_viridis_c(option = "viridis", name = "Z-Score", na.value = "white") +
  guides(color = "none") +
  labs(title = "Top 5 markers per Xenium corrected broad-label prediction",
       subtitle = "Marker testing: up to 500 cells/label; heatmap: up to 100 cells/label")
save_plot(p_heatmap, outputs[[5]], outputs[[6]], width = 16, height = 12)

manifest <- data.frame(
  filename = basename(outputs), input_rds = normalizePath(input), label_column = "xenium_predicted.id",
  cells = ncol(object), seed = 42L,
  note = c("UMAP grouped by transferred broad labels", "UMAP grouped by transferred broad labels",
           "Configured broad markers; panel-present genes only", "Configured broad markers; panel-present genes only",
           "Balanced-sample top-marker heatmap", "Balanced-sample top-marker heatmap",
           "Top-marker summary from balanced sample", "Continuous maximum prediction-score UMAP",
           "Continuous maximum prediction-score UMAP", "Maximum-score distribution with reference thresholds",
           "Maximum-score distribution with reference thresholds", "Per-label maximum-score and top-two-margin summary",
           "Plot-output manifest"),
  stringsAsFactors = FALSE
)
write.csv(manifest, outputs[[13]], row.names = FALSE)
cat("Wrote transferred-broad-label plot report to:", out_dir, "\n")
