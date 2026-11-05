# Collision-aware, identity-colored labels for UMAPs that display biological
# identities. Labels have no boxes or connector lines, so the identity color
# remains visible against the UMAP without obscuring nearby cells.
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
  coordinates <- as.data.frame(Seurat::Embeddings(object, reduction = reduction)[, 1:2, drop = FALSE])
  colnames(coordinates) <- c("label_x", "label_y")
  coordinates$label <- trimws(as.character(object[[group_by, drop = TRUE]]))
  coordinates <- coordinates[!is.na(coordinates$label) & nzchar(coordinates$label), , drop = FALSE]
  if (!nrow(coordinates)) stop("No nonblank labels are available for UMAP annotation: ", group_by)
  label_locations <- stats::aggregate(
    coordinates[, c("label_x", "label_y"), drop = FALSE],
    by = list(label = coordinates$label),
    FUN = stats::median
  )
  label_locations$label_color <- umap_identity_label_colors(label_locations$label)
  plot + ggrepel::geom_text_repel(
    data = label_locations,
    ggplot2::aes(x = label_x, y = label_y, label = label),
    inherit.aes = FALSE,
    size = size,
    color = label_locations$label_color,
    fontface = "bold",
    box.padding = box_padding,
    point.padding = point_padding,
    max.overlaps = Inf,
    segment.color = NA,
    max.iter = 30000,
    max.time = 10,
    seed = seed
  )
}
