# Collision-aware, identity-colored boxed labels for UMAPs that display
# biological identities. Labels have a dark outline and no connector lines.
umap_identity_label_colors <- function(labels) {
  sources <- list()
  for (name in c("subcluster_palette", "cluster_colors")) {
    if (exists(name, inherits = TRUE)) sources[[length(sources) + 1L]] <- get(name, inherits = TRUE)
  }
  palette <- unlist(sources, use.names = TRUE)
  palette <- palette[!duplicated(names(palette))]
  colors <- unname(palette[match(labels, names(palette))])
  colors[is.na(colors) | !nzchar(colors)] <- "#333333"
  colors
}

add_nonoverlapping_umap_labels <- function(
    plot,
    object,
    group_by,
    reduction,
    seed,
    size = 4,
    box_padding = 0.35,
    point_padding = 0.1) {
  if (!requireNamespace("ggrepel", quietly = TRUE)) {
    stop("ggrepel is required to draw non-overlapping UMAP labels.")
  }
  if (!group_by %in% colnames(object[[]])) {
    stop("UMAP label column is missing: ", group_by)
  }
  if (!reduction %in% Seurat::Reductions(object)) {
    stop("UMAP reduction is missing: ", reduction)
  }
  embedding <- Seurat::Embeddings(object, reduction = reduction)
  if (ncol(embedding) < 2L || anyDuplicated(rownames(embedding)) || any(!nzchar(rownames(embedding)))) {
    stop("UMAP reduction must have unique, nonblank cell IDs and at least two dimensions: ", reduction)
  }
  metadata <- object[[]]
  reduction_cells <- rownames(embedding)
  missing_cells <- setdiff(reduction_cells, rownames(metadata))
  if (length(missing_cells)) {
    stop("UMAP reduction contains cells absent from metadata: ", paste(head(missing_cells, 10L), collapse = ", "))
  }
  # Sketch-based Seurat reductions contain only sketch cells, while object
  # metadata retains the full cohort. Subset labels by reduction cell IDs so
  # each coordinate has exactly one corresponding identity.
  coordinates <- as.data.frame(embedding[, 1:2, drop = FALSE])
  colnames(coordinates) <- c("label_x", "label_y")
  coordinates$label <- trimws(as.character(metadata[reduction_cells, group_by, drop = TRUE]))
  coordinates <- coordinates[!is.na(coordinates$label) & nzchar(coordinates$label), , drop = FALSE]
  if (!nrow(coordinates)) stop("No nonblank labels are available for UMAP annotation: ", group_by)
  label_locations <- stats::aggregate(
    coordinates[, c("label_x", "label_y"), drop = FALSE],
    by = list(label = coordinates$label),
    FUN = stats::median
  )
  label_locations$label_color <- umap_identity_label_colors(label_locations$label)
  plot + ggrepel::geom_label_repel(
    data = label_locations,
    ggplot2::aes(x = label_x, y = label_y, label = label),
    inherit.aes = FALSE,
    size = size,
    color = "black",
    fill = label_locations$label_color,
    fontface = "plain",
    label.size = 0.3,
    box.padding = box_padding,
    point.padding = point_padding,
    max.overlaps = Inf,
    segment.color = NA,
    max.iter = 30000,
    max.time = 10,
    seed = seed
  )
}
