# Collision-aware labels for UMAPs that display biological identities.
# Raw numeric-cluster diagnostics intentionally remain separate from this helper.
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
  plot + ggrepel::geom_label_repel(
    data = label_locations,
    ggplot2::aes(x = label_x, y = label_y, label = label),
    inherit.aes = FALSE,
    size = size,
    fill = "white",
    color = "black",
    label.padding = grid::unit(0.15, "lines"),
    label.r = grid::unit(0.12, "lines"),
    linewidth = 0.25,
    box.padding = box_padding,
    point.padding = point_padding,
    max.overlaps = Inf,
    segment.color = NA,
    seed = seed
  )
}
