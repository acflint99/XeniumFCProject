#!/usr/bin/env Rscript

# Read-only visual review of the same cells used by the RL subcluster Harmony audit.
rm(list = ls())

suppressPackageStartupMessages(library(here))
source(here("scripts", "R", "config.R"))
source(here("scripts", "R", "xenium_harmony_audit.R"))

config <- load_pipeline_config()
args <- commandArgs(trailingOnly = TRUE)
valid_options <- c("--dry-run", "--overwrite")
if (any(!args %in% valid_options)) {
  stop("Usage: xenium_rl_06e_harmony_manual_review.R [--dry-run|--overwrite]")
}
dry_run <- "--dry-run" %in% args
overwrite <- "--overwrite" %in% args
if (dry_run && overwrite) stop("--dry-run and --overwrite cannot be combined.")

output_root <- here(config$project$outputs_dir)
input_path <- file.path(
  output_root, "xenium", "rl", "06_subclusters", "rds", "Xenium_RL_subclusters.rds"
)
audit_dir <- file.path(
  output_root, "xenium", "rl", "06_subclusters", "tables", "harmony_subcluster_audit"
)
paired_path <- file.path(audit_dir, "Xenium_RL_Subcluster_Harmony_Audit_Paired_Metrics.csv")
output_dir <- file.path(
  output_root, "xenium", "rl", "06_subclusters", "plots", "harmony_manual_review"
)
overview_path <- file.path(output_dir, "Xenium_RL_Harmony_ManualReview_Overview.pdf")
marker_path <- file.path(output_dir, "Xenium_RL_Harmony_ManualReview_MarkerAtlas.pdf")
coordinates_path <- file.path(output_dir, "Xenium_RL_Harmony_ManualReview_Coordinates.csv.gz")
display_path <- file.path(output_dir, "Xenium_RL_Harmony_ManualReview_DisplayCells.csv")
manifest_path <- file.path(output_dir, "Xenium_RL_Harmony_ManualReview_Manifest.csv")
outputs <- c(overview_path, marker_path, coordinates_path, display_path, manifest_path)

if (dry_run) {
  compact_dry_run(
    "RL pre-/post-Harmony manual review",
    inputs = c(input_path, paired_path), outputs = outputs,
    checks = c(audit_cell_set = file.exists(paired_path))
  )
  quit(save = "no", status = if (all(file.exists(c(input_path, paired_path)))) 0L else 1L)
}

if (!file.exists(input_path) || !file.exists(paired_path)) {
  stop("Required manual-review input(s) are missing:\n- ", paste(c(input_path, paired_path)[!file.exists(c(input_path, paired_path))], collapse = "\n- "))
}
existing <- outputs[file.exists(outputs)]
if (length(existing) && !overwrite) {
  stop("Refusing to overwrite existing RL Harmony manual-review outputs:\n- ",
       paste(existing, collapse = "\n- "), "\nUse --overwrite only after reviewing them.")
}

suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
  library(patchwork)
})
source(here("scripts", "color_palette.R"))

audit_cells <- read.csv(paired_path, stringsAsFactors = FALSE, check.names = FALSE)
if (!all(c("cell_id", "sample_id", "subcluster_label") %in% names(audit_cells)) ||
    !nrow(audit_cells) || anyDuplicated(audit_cells$cell_id) ||
    anyNA(audit_cells$cell_id) || any(!nzchar(audit_cells$cell_id))) {
  stop("The paired Harmony-audit table lacks a unique, nonblank cell_id set.")
}

message("Loading RL subcluster object for read-only Harmony review...")
object <- readRDS(input_path)
required_metadata <- c("orig.ident", "PCW", "RL_subcluster")
missing_metadata <- setdiff(required_metadata, names(object[[]]))
if (length(missing_metadata)) stop("RL subcluster object lacks: ", paste(missing_metadata, collapse = ", "))
if (!all(c("pca", "harmony") %in% Reductions(object))) {
  stop("RL subcluster object must retain pca and harmony reductions for this review.")
}
if (!"Xenium" %in% Assays(object)) stop("RL subcluster object lacks the Xenium assay.")

review_cells <- audit_cells$cell_id
missing_cells <- setdiff(review_cells, colnames(object))
if (length(missing_cells)) stop("Harmony audit includes cells absent from the RL subcluster object: ", length(missing_cells))
metadata <- object[[]][review_cells, required_metadata, drop = FALSE]
if (!identical(rownames(metadata), review_cells)) stop("Review metadata does not align with audit cell order.")
metadata$PCW_numeric <- parse_pcw_numeric(metadata$PCW)
if (anyNA(metadata$PCW_numeric)) stop("Manual review cannot parse PCW for all audit cells.")
metadata$RL_subcluster <- as.character(metadata$RL_subcluster)
if (anyNA(metadata$RL_subcluster) || any(!metadata$RL_subcluster %in% names(rl_palette))) {
  stop("Manual review found missing or unregistered RL subcluster labels.")
}

dimensions <- as.integer(config$regional_subsets$post_qc_dimensions_observed)
neighbors <- as.integer(config$regional_subsets$umap_neighbors_post_qc)
min_dist <- config$regional_subsets$rl_umap_min_dist_post_qc
seed <- as.integer(config$runtime$random_seed)
if (anyNA(c(dimensions, neighbors, seed)) || dimensions < 2L || neighbors < 2L ||
    !is.numeric(min_dist) || length(min_dist) != 1L || !is.finite(min_dist)) {
  stop("Invalid shared RL UMAP settings in config.yml.")
}
pca <- Embeddings(object, "pca")[review_cells, seq_len(dimensions), drop = FALSE]
harmony <- Embeddings(object, "harmony")[review_cells, seq_len(dimensions), drop = FALSE]
if (any(!is.finite(pca)) || any(!is.finite(harmony))) stop("Audit coordinates are non-finite.")

message("Fitting read-only pre-Harmony UMAP on ", nrow(pca), " audited cells...")
pre_fit <- RunUMAP(
  pca, n.neighbors = neighbors, min.dist = min_dist, spread = 1,
  metric = "cosine", umap.method = "uwot", seed.use = seed, verbose = TRUE
)
pre_coords <- Embeddings(pre_fit)
message("Fitting read-only post-Harmony UMAP on the same audited cells...")
post_fit <- RunUMAP(
  harmony, n.neighbors = neighbors, min.dist = min_dist, spread = 1,
  metric = "cosine", umap.method = "uwot", seed.use = seed, verbose = TRUE
)
post_coords <- Embeddings(post_fit)
if (!identical(rownames(pre_coords), review_cells) || !identical(rownames(post_coords), review_cells)) {
  stop("Manual-review UMAP fitting changed audit cell order.")
}

# Use a deterministic, label-balanced display subset. Every audited cell is
# used in both UMAP fits; this only keeps the rendered PDF compact and legible.
set.seed(seed)
label_order <- rl_subcluster_order[rl_subcluster_order %in% unique(metadata$RL_subcluster)]
display_index <- unlist(lapply(label_order, function(label) {
  candidates <- which(metadata$RL_subcluster == label)
  if (length(candidates) > 1500L) candidates <- sample(candidates, 1500L)
  candidates
}), use.names = FALSE)
display_index <- sort(unique(display_index))
if (!length(display_index)) stop("No cells selected for manual-review display.")

marker_panels <- list(
  RL = c("CALCB", "SULF1"),
  UBC = c("EOMES", "CACNA2D1"),
  Granule = c("ATOH1", "MYCN", "SFRP1", "CNTN2", "GABRA6"),
  Other = c("MEIS2", "SLC1A3", "CALB1")
)
markers <- unique(unlist(marker_panels, use.names = FALSE))
available_markers <- intersect(markers, rownames(object[["Xenium"]]))
if (length(available_markers) < 8L) stop("Too few manual-review markers are present in the Xenium assay.")
if (!"data" %in% SeuratObject::Layers(object[["Xenium"]])) {
  stop("The Xenium data layer is required for the Harmony manual-review marker atlas.")
}
expression <- SeuratObject::LayerData(
  object[["Xenium"]], layer = "data", features = available_markers, cells = review_cells
)
if (!identical(colnames(expression), review_cells)) stop("Marker expression does not align with audit cell order.")
expression <- as.matrix(t(expression[, display_index, drop = FALSE]))
colnames(expression) <- available_markers
rm(object, pca, harmony, pre_fit, post_fit)
invisible(gc(full = TRUE))

display_metadata <- metadata[display_index, , drop = FALSE]
display_cells <- rownames(display_metadata)
display_frame <- function(coordinates) {
  data.frame(
    cell_id = display_cells,
    UMAP_1 = coordinates[display_index, 1],
    UMAP_2 = coordinates[display_index, 2],
    sample_id = as.character(display_metadata$orig.ident),
    PCW = display_metadata$PCW_numeric,
    RL_subcluster = factor(display_metadata$RL_subcluster, levels = label_order),
    stringsAsFactors = FALSE
  )
}
pre_frame <- display_frame(pre_coords)
post_frame <- display_frame(post_coords)
make_plot <- function(frame, color_column, title, continuous = FALSE, values = NULL) {
  d <- frame
  if (!is.null(values)) d$plot_value <- values
  mapped <- if (is.null(values)) color_column else "plot_value"
  plot <- ggplot(d, aes(x = UMAP_1, y = UMAP_2, color = .data[[mapped]])) +
    geom_point(size = 0.18, alpha = 0.65) + coord_equal() + theme_classic() +
    theme(plot.title = element_text(face = "bold", size = 11), legend.title = element_text(size = 9)) +
    labs(title = title, x = "UMAP 1", y = "UMAP 2", color = NULL)
  if (continuous) {
    plot + scale_color_gradientn(colors = grDevices::hcl.colors(9, "YlOrRd", rev = TRUE))
  } else if (identical(mapped, "RL_subcluster")) {
    plot + scale_color_manual(values = rl_palette, drop = FALSE)
  } else {
    plot + scale_color_hue()
  }
}

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
grDevices::pdf(overview_path, width = 14, height = 7, useDingbats = FALSE)
for (comparison in list(
  list(column = "sample_id", title = "Sample identity", continuous = FALSE),
  list(column = "RL_subcluster", title = "Approved RL subclusters", continuous = FALSE),
  list(column = "PCW", title = "PCW", continuous = TRUE)
)) {
  pre_plot <- make_plot(pre_frame, comparison$column, paste("Pre-Harmony:", comparison$title), comparison$continuous)
  post_plot <- make_plot(post_frame, comparison$column, paste("Post-Harmony:", comparison$title), comparison$continuous)
  print(pre_plot + post_plot + plot_annotation(
    title = "RL Harmony manual review: identical audited cells and UMAP settings"
  ))
}
grDevices::dev.off()

grDevices::pdf(marker_path, width = 14, height = 10, useDingbats = FALSE)
for (panel in names(marker_panels)) {
  panel_markers <- intersect(marker_panels[[panel]], available_markers)
  for (marker in panel_markers) {
    pre_plot <- make_plot(pre_frame, NULL, paste("Pre-Harmony:", marker), TRUE, expression[, marker])
    post_plot <- make_plot(post_frame, NULL, paste("Post-Harmony:", marker), TRUE, expression[, marker])
    print(pre_plot + post_plot + plot_annotation(
      title = paste0("RL Harmony manual review marker: ", marker, " [", panel, "]")
    ))
  }
}
grDevices::dev.off()

coordinates <- rbind(
  transform(pre_frame, embedding = "pre_pca"),
  transform(post_frame, embedding = "post_harmony")
)
coordinates_connection <- gzfile(coordinates_path, "wt")
tryCatch(
  write.csv(coordinates, coordinates_connection, row.names = FALSE),
  finally = close(coordinates_connection)
)
write.csv(data.frame(cell_id = display_cells, RL_subcluster = display_metadata$RL_subcluster), display_path, row.names = FALSE)
input_info <- file.info(input_path)
audit_info <- file.info(paired_path)
write.csv(data.frame(
  input_rds = normalizePath(input_path, mustWork = TRUE),
  input_rds_size = as.numeric(input_info$size),
  input_rds_mtime = as.numeric(input_info$mtime),
  paired_audit = normalizePath(paired_path, mustWork = TRUE),
  paired_audit_size = as.numeric(audit_info$size),
  paired_audit_mtime = as.numeric(audit_info$mtime),
  audit_cells_fitted = nrow(audit_cells),
  display_cells = length(display_cells),
  dimensions = dimensions,
  n_neighbors = neighbors,
  min_dist = min_dist,
  spread = 1,
  metric = "cosine",
  umap_method = "uwot",
  random_seed = seed,
  available_markers = paste(available_markers, collapse = "|"),
  analysis_objects_modified = FALSE,
  stringsAsFactors = FALSE
), manifest_path, row.names = FALSE)
if (any(!file.exists(outputs)) || any(file.info(outputs)$size <= 0)) {
  stop("RL Harmony manual review produced an incomplete output set.")
}
message("RL Harmony manual-review figures saved to: ", output_dir)
