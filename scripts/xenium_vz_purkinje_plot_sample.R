# Per-sample VZ Purkinje-only spatial and marker report.
library(Seurat)
library(ggplot2)
library(here)

source(here("scripts", "color_palette.R"))
source(here("scripts", "R", "spatial_report_helpers.R"))

# High-contrast colors for the dedicated report's black spatial panels.
purkinje_report_colors <- c(
  "Patterning Purkinjes" = "#D55E00",
  "Immature Purkinjes" = "#E69F00",
  "Early-born Purkinjes" = "#CC79A7",
  "Late-born Purkinjes 1" = "#009E73",
  "Late-born Purkinjes 2" = "#7B2CBF",
  "Maturing Purkinjes" = "#0072B2",
  "Cycling Purkinjes" = "#F0E442"
)

generate_purkinje_spatial_report <- function(sample_id, input_rds_path, base_plot_dir) {
  message("--- Processing Purkinje report: ", sample_id, " ---")
  on.exit(while (!is.null(dev.list())) dev.off(), add = TRUE)
  sample_plot_dir <- file.path(base_plot_dir, sample_id)
  if (!dir.exists(sample_plot_dir)) dir.create(sample_plot_dir, recursive = TRUE)
  output_stem <- paste0(sample_id, "_VZ_Purkinje")

  obj <- readRDS(input_rds_path)
  required_metadata <- c("VZ_subcluster", "consensus_label", "PCW")
  missing_metadata <- setdiff(required_metadata, colnames(obj[[]]))
  if (length(missing_metadata)) {
    stop(sample_id, " lacks required VZ plotting metadata: ", paste(missing_metadata, collapse = ", "))
  }
  if (!"Xenium" %in% names(obj@assays)) stop(sample_id, " lacks the Xenium assay.")
  DefaultAssay(obj) <- "Xenium"

  observed_labels <- unique(as.character(obj$VZ_subcluster))
  observed_labels <- observed_labels[!is.na(observed_labels) & nzchar(observed_labels)]
  unsupported_labels <- setdiff(observed_labels, vz_subcluster_order)
  missing_colors <- setdiff(observed_labels, names(vz_palette))
  if (length(unsupported_labels) || length(missing_colors)) {
    stop(sample_id, " has VZ labels not fully registered in the shared taxonomy.")
  }
  purkinje_order <- intersect(vz_subcluster_order, vz_dotplot_group_identities[["Purkinje"]])
  missing_report_colors <- setdiff(purkinje_order, names(purkinje_report_colors))
  if (length(missing_report_colors)) {
    stop("Purkinje report colors missing for: ", paste(missing_report_colors, collapse = ", "))
  }
  sample_purkinje_order <- intersect(purkinje_order, observed_labels)
  if (!length(sample_purkinje_order)) stop(sample_id, " contains no mapped Purkinje subclusters.")

  spatial_data <- prepare_spatial_plot_data(
    object = obj,
    cluster_column = "VZ_subcluster",
    cluster_order = vz_subcluster_order,
    sample_id = sample_id
  )
  p_global_report <- build_layered_spatial_plot(
    spatial_data = spatial_data,
    palette = purkinje_report_colors,
    title = paste(sample_id, "Purkinje Subclusters"),
    targets = sample_purkinje_order,
    background_size = 0.35,
    foreground_size = 1.3,
    rasterize = TRUE
  )
  p_facet_report <- build_faceted_spatial_rows(
    spatial_data = spatial_data,
    palette = purkinje_report_colors,
    row_groups = list(sample_purkinje_order),
    rasterize = TRUE,
    foreground_size = 1.6
  )

  purkinje_identity <- as.character(obj$VZ_subcluster)
  purkinje_identity[!purkinje_identity %in% sample_purkinje_order] <- ".not_plotted"
  obj$purkinje_subcluster_display <- factor(
    purkinje_identity,
    levels = c(rev(sample_purkinje_order), ".not_plotted")
  )
  Idents(obj) <- "purkinje_subcluster_display"
  purkinje_markers <- vz_compact_lineage_markers[["Purkinje"]]
  available_markers <- purkinje_markers[purkinje_markers %in% rownames(obj[["Xenium"]])]
  if (!length(available_markers)) {
    stop(sample_id, " Xenium assay lacks every requested Purkinje marker gene.")
  }
  p_dot <- workflow_dotplot(
    obj,
    features = list(Purkinje = available_markers),
    assay = "Xenium",
    idents = rev(sample_purkinje_order),
    cols = c("lightgrey", "red"),
    dot.scale = 6,
    cluster.idents = FALSE,
    scale = length(sample_purkinje_order) > 1L
  ) +
    RotatedAxis() +
    theme(
      axis.text.x = element_text(size = 12, face = "italic"),
      axis.text.y = element_text(size = 12, face = "plain")
    ) +
    ggtitle(paste0(sample_id, " Purkinje Markers (", length(available_markers), "/",
                   length(purkinje_markers), " assayed)"))
  p_dot <- patchwork::wrap_elements(full = workflow_dotplot_grob(
    p_dot, strip_colors = c(Purkinje = unname(cluster_colors[["Purkinje"]]))
  ))

  p_report <- build_purkinje_spatial_report_page(
    global_plot = p_global_report,
    faceted_plot = p_facet_report,
    marker_plot = p_dot,
    sample_id = sample_id
  )
  counts <- as.data.frame(table(
    sample_id = rep(sample_id, ncol(obj)),
    VZ_subcluster = factor(as.character(obj$VZ_subcluster), levels = sample_purkinje_order)
  ), stringsAsFactors = FALSE)
  counts <- counts[counts$Freq > 0L, , drop = FALSE]
  names(counts)[names(counts) == "Freq"] <- "cell_count"
  write.csv(counts, file.path(sample_plot_dir, paste0(output_stem, "_cluster_counts.csv")), row.names = FALSE)
  marker_availability <- data.frame(
    sample_id = sample_id,
    gene = purkinje_markers,
    assay_present = purkinje_markers %in% available_markers,
    stringsAsFactors = FALSE
  )
  write.csv(
    marker_availability,
    file.path(sample_plot_dir, paste0(output_stem, "_marker_availability.csv")),
    row.names = FALSE
  )
  save_spatial_report_pdf(
    p_report,
    file.path(sample_plot_dir, paste0(output_stem, "_Spatial_Report.pdf"))
  )
  message("Finished Purkinje report: ", sample_id)
  rm(obj, spatial_data, p_global_report, p_facet_report, p_dot, p_report, counts,
     marker_availability)
  gc()
}

options(bitmapType = "cairo")
