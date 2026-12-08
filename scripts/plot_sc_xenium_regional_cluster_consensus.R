#!/usr/bin/env Rscript
# Plot the selected cluster-level Xenium subcluster consensus labels on the
# final regional single-cell objects. Inputs are never modified.

args <- commandArgs(trailingOnly = TRUE)
usage <- paste(
  "Usage: Rscript --max-ppsize=500000 scripts/plot_sc_xenium_regional_cluster_consensus.R",
  "       --region=VZ|RL [--dry-run]",
  "",
  "Creates protected consensus-label UMAP, regional marker DotPlot, and",
  "balanced-sample top-five-marker heatmap for the approved resolution.", sep = "\n"
)
if ("--help" %in% args) { cat(usage, "\n"); quit(save = "no") }
region_arg <- args[startsWith(args, "--region=")]
valid <- args == "--dry-run" | startsWith(args, "--region=")
if (length(region_arg) != 1L || any(!valid)) stop(usage)
region <- toupper(sub("^--region=", "", region_arg))
if (!region %in% c("VZ", "RL")) stop(usage)
dry_run <- "--dry-run" %in% args

suppressPackageStartupMessages(library(here))
source(here("scripts", "R", "config.R"))
config <- load_pipeline_config()
region_key <- tolower(region)
resolution_text <- if (region == "VZ") "0.8" else "0.6"
input <- here("outputs", "references", "zluo_fetal_sc", "rds",
              paste0("02_xenium5k_xenium_", region_key,
                     "_subclusters_cluster_consensus_res", resolution_text, ".rds"))
out_dir <- here("outputs", "references", "zluo_fetal_sc", "regional", region_key,
                paste0("cluster_consensus_res", resolution_text))
stem <- paste0("ZluoSC_", region, "_XeniumSubclusterConsensus_Res", resolution_text)
outputs <- file.path(out_dir, c(
  paste0(stem, "_UMAP.tif"), paste0(stem, "_UMAP.pdf"),
  paste0(stem, "_DotPlot.tif"), paste0(stem, "_DotPlot.pdf"),
  paste0(stem, "_Heatmap.tif"), paste0(stem, "_Heatmap.pdf"),
  paste0(stem, "_Heatmap_marker_summary.csv"),
  paste0(stem, "_Marker_availability.csv"),
  paste0(stem, "_plot_manifest.csv")
))
prefix <- paste0("xenium_", region_key, "_subcluster_")
weighted_column <- paste0(prefix, "cluster_weighted")
cluster_column <- paste0(prefix, "cluster_id")
expected_resolution <- as.numeric(resolution_text)
cat("Region:", region, "\nInput:", input, "\nPlot directory:", out_dir, "\n")
if (!file.exists(input)) stop("Final cluster-consensus input is missing: ", input)
if (dry_run) {
  cat("Dry run successful: input path exists; no RDS was loaded.\nExpected outputs:\n",
      paste(outputs, collapse = "\n"), "\n", sep = "")
  quit(save = "no")
}
existing <- outputs[file.exists(outputs)]
if (length(existing)) stop("Refusing to overwrite existing plot output(s):\n- ", paste(existing, collapse = "\n- "))

suppressPackageStartupMessages({
  library(Seurat)
  library(Cairo)
  library(dplyr)
  library(ggplot2)
})
source(here("scripts", "color_palette.R"))
object <- readRDS(input)
if (!inherits(object, "Seurat") || !"RNA" %in% Assays(object)) stop("Input must be a Seurat object with RNA assay.")
if (anyDuplicated(Cells(object)) || !identical(rownames(object[[]]), Cells(object))) {
  stop("Input has duplicate cell IDs or misaligned metadata.")
}
if (!all(c(weighted_column, cluster_column) %in% colnames(object[[]]))) {
  stop("Input lacks selected cluster-consensus metadata. Run the prior consensus stage first.")
}
provenance <- object@misc[[paste0(prefix, "cluster_consensus")]]
if (!is.list(provenance) || !identical(as.numeric(provenance$selected_resolution), expected_resolution)) {
  stop("Input cluster-consensus provenance does not match the selected ", region, " resolution ", resolution_text, ".")
}
if (!"umap_harmony" %in% Reductions(object)) stop("Input lacks the reprocessed Harmony UMAP.")
umap <- Embeddings(object, "umap_harmony")
if (!identical(rownames(umap), Cells(object)) || ncol(umap) < 2L || any(!is.finite(umap[, 1:2]))) {
  stop("Harmony UMAP coordinates are invalid or misaligned.")
}
DefaultAssay(object) <- "RNA"
labels <- trimws(as.character(object[[weighted_column, drop = TRUE]]))
if (anyNA(labels) || any(!nzchar(labels)) || length(unique(labels)) < 2L) {
  stop("Cluster-weighted consensus labels must be nonblank and contain at least two labels.")
}
palette <- if (region == "VZ") vz_palette else rl_palette
palette["Unknown"] <- "#808080"
label_levels <- c(intersect(names(palette), unique(labels)), setdiff(sort(unique(labels)), names(palette)))
missing_colors <- setdiff(label_levels, names(palette))
if (length(missing_colors)) stop("Consensus labels lack palette colors: ", paste(missing_colors, collapse = ", "))
label_colors <- unname(palette[label_levels])
names(label_colors) <- label_levels
object[[weighted_column]] <- factor(labels, levels = label_levels)

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
save_plot <- function(plot, tiff_path, pdf_path, width, height) {
  Cairo::CairoTIFF(tiff_path, width = width, height = height, units = "in", res = 600)
  tryCatch(print(plot), finally = grDevices::dev.off())
  ggsave(pdf_path, plot = plot, width = width, height = height,
         device = grDevices::cairo_pdf, limitsize = FALSE)
}

# This uses the same Harmony coordinates as the selected-cluster UMAP, but
# colors every cell by its cluster-level weighted Xenium consensus label.
p_umap <- DimPlot(object, reduction = "umap_harmony", group.by = weighted_column,
                  cols = label_colors, raster = TRUE, pt.size = 0.3, alpha = 0.8) +
  ggtitle(paste0("Single-cell ", region, ": Xenium subcluster cluster consensus, resolution ", resolution_text)) +
  theme_classic(base_size = 12) + theme(plot.title = element_text(hjust = 0.5, face = "bold"))
save_plot(p_umap, outputs[[1]], outputs[[2]], width = 12, height = 10)

# Use the active regional Xenium marker contracts, restricted to labels
# observed in the consensus result. Unknown has no biological marker panel.
identities_for_markers <- setdiff(label_levels, "Unknown")
marker_sets <- if (region == "VZ") {
  active_vz_dotplot_markers(identities_for_markers)
} else {
  rl_merged_marker_panel(identities_for_markers)
}
if (!length(marker_sets)) stop("No regional marker panels match the observed consensus labels.")
requested_markers <- unlist(marker_sets, use.names = FALSE)
availability <- data.frame(
  region = region, resolution = expected_resolution, consensus_column = weighted_column,
  marker_group = rep(names(marker_sets), lengths(marker_sets)), gene = requested_markers,
  available = requested_markers %in% rownames(object[["RNA"]]), stringsAsFactors = FALSE
)
write.csv(availability, outputs[[8]], row.names = FALSE)
marker_sets <- lapply(marker_sets, intersect, y = rownames(object[["RNA"]]))
marker_sets <- marker_sets[lengths(marker_sets) > 0L]
if (!length(marker_sets)) stop("No regional marker genes are present in the single-cell RNA assay.")
Idents(object) <- factor(labels, levels = rev(label_levels))
p_dot <- workflow_dotplot(object, features = marker_sets, assay = "RNA", cols = c("lightgrey", "red"),
                          dot.scale = 6, cluster.idents = FALSE) +
  RotatedAxis() + theme(axis.text.x = element_text(size = 12, face = "italic"),
                        axis.text.y = element_text(size = 12, face = "plain")) +
  ggtitle(paste0("Single-cell ", region, " Xenium subcluster consensus markers, resolution ", resolution_text))
dot_dimensions <- workflow_dotplot_dimensions(p_dot)
dot_grob <- workflow_dotplot_grob(p_dot)
Cairo::CairoTIFF(outputs[[3]], width = dot_dimensions[["width"]], height = dot_dimensions[["height"]], units = "in", res = 600)
tryCatch(grid::grid.draw(dot_grob), finally = grDevices::dev.off())
ggsave(outputs[[4]], plot = dot_grob, width = dot_dimensions[["width"]], height = dot_dimensions[["height"]],
       device = grDevices::cairo_pdf, limitsize = FALSE)

# Differential expression is deliberately limited to a reproducible balanced
# sample, then the heatmap is limited to 100 cells per consensus label.
set.seed(as.integer(config$runtime$random_seed))
marker_object <- subset(object, downsample = 500)
marker_object[[weighted_column]] <- factor(as.character(marker_object[[weighted_column, drop = TRUE]]), levels = label_levels)
Idents(marker_object) <- weighted_column
marker_table <- FindAllMarkers(marker_object, only.pos = TRUE, min.pct = 0.25,
                               logfc.threshold = 0.25, max.cells.per.ident = 500,
                               random.seed = as.integer(config$runtime$random_seed), verbose = FALSE)
if (!nrow(marker_table)) stop("No positive consensus-label markers were found in the balanced sample.")
top_markers <- marker_table |>
  group_by(cluster) |>
  slice_max(n = 5, order_by = avg_log2FC, with_ties = FALSE) |>
  ungroup()
marker_summary <- data.frame(label = label_levels, stringsAsFactors = FALSE) |>
  left_join(top_markers |>
              group_by(cluster) |>
              summarise(markers = paste(gene, collapse = "; "), markers_selected = n(), .groups = "drop") |>
              rename(label = cluster), by = "label")
marker_summary$markers_selected[is.na(marker_summary$markers_selected)] <- 0L
marker_summary$markers[is.na(marker_summary$markers)] <- ""
write.csv(marker_summary, outputs[[7]], row.names = FALSE)
heatmap_genes <- unique(as.character(top_markers$gene))
heatmap_object <- ScaleData(marker_object, features = heatmap_genes, verbose = FALSE)
set.seed(as.integer(config$runtime$random_seed))
heatmap_object <- subset(heatmap_object, downsample = 100)
heatmap_object[[weighted_column]] <- factor(as.character(heatmap_object[[weighted_column, drop = TRUE]]), levels = label_levels)
Idents(heatmap_object) <- weighted_column
present_levels <- label_levels[label_levels %in% as.character(heatmap_object[[weighted_column, drop = TRUE]])]
ordered_genes <- unlist(lapply(present_levels, function(label) {
  as.character(top_markers$gene[as.character(top_markers$cluster) == label])
}), use.names = FALSE)
p_heatmap <- DoHeatmap(heatmap_object, features = ordered_genes, group.by = weighted_column,
                        group.colors = unname(label_colors[present_levels]), size = 3.5,
                        angle = 45, draw.lines = TRUE, raster = FALSE) +
  scale_fill_viridis_c(option = "viridis", name = "Z-Score", na.value = "white") +
  guides(color = "none") +
  theme(axis.text.y = element_text(size = 6, face = "italic"),
        plot.title = element_text(hjust = 0.5, face = "bold")) +
  ggtitle(paste0("Top 5 markers per ", region, " Xenium subcluster consensus label"))
heatmap_width <- max(16, 2 + 0.8 * length(present_levels))
save_plot(p_heatmap, outputs[[5]], outputs[[6]], width = heatmap_width, height = 12)

manifest <- data.frame(
  filename = basename(outputs), input_rds = normalizePath(input), region = region,
  selected_resolution = expected_resolution, consensus_column = weighted_column,
  seed = as.integer(config$runtime$random_seed),
  note = c("Harmony UMAP grouped by cluster-level weighted consensus", "Harmony UMAP grouped by cluster-level weighted consensus",
           "Regional lineage-marker DotPlot", "Regional lineage-marker DotPlot",
           "Balanced-sample top-five-marker heatmap", "Balanced-sample top-five-marker heatmap",
           "Top-five marker summary", "Regional marker availability", "Plot-output manifest"),
  stringsAsFactors = FALSE
)
write.csv(manifest, outputs[[9]], row.names = FALSE)
cat("Wrote regional cluster-consensus plots to: ", out_dir, "\n", sep = "")
