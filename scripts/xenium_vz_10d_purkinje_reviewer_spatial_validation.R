#!/usr/bin/env Rscript
# Read-only reviewer-facing spatial validation of VZ Purkinje subclusters.
# Selects representative ages from the mapped RDS metadata and does not alter
# cells, labels, assays, RDS files, or prior report outputs.
rm(list = ls())
options(bitmapType = "cairo")

suppressPackageStartupMessages(library(here))
source(here("scripts", "R", "config.R"))
source(here("scripts", "color_palette.R"))
source(here("scripts", "R", "spatial_report_helpers.R"))

pc_groups <- c("Immature Purkinjes", "Purkinjes 1", "Purkinjes 2",
               "Purkinjes 3", "Purkinjes 4", "Maturing Purkinjes")
pc_colors <- vz_palette[pc_groups]
# Display-only marker pairs aligned to the current VZ cluster map. They do
# not change the annotated identities or any marker-based decision rule.
state_panels <- list(
  "Immature Purkinjes" = c("NREP", "DCX"),
  "Purkinjes 1" = c("PTGER3", "CNTNAP4"),
  "Purkinjes 2" = c("CDH13", "EBF1"),
  "Purkinjes 3" = c("TMEFF2", "TRPC3"),
  "Purkinjes 4" = c("CBLN1", "ZIC2"),
  "Maturing Purkinjes" = c("CALB1", "VSTM2L")
)
if (!identical(pc_groups, names(pc_colors)) ||
    !identical(pc_groups, names(state_panels))) {
  stop("Reviewer spatial panel groups, colors, and marker pairs must align.")
}
all_markers <- unique(unlist(state_panels, use.names = FALSE))
expression_colours <- c("#4A4A4A", "#6A1B9A", "#C23B9B", "#FFD166", "#FFFDE7")
expression_values <- c(0, 1e-12, 0.55, 0.82, 1)

args <- commandArgs(trailingOnly = TRUE)
valid_options <- c("--dry-run", "--overwrite")
if (any(!args %in% valid_options) || all(valid_options %in% args)) {
  stop("Usage: Rscript scripts/xenium_vz_10d_purkinje_reviewer_spatial_validation.R [--dry-run|--overwrite]")
}
dry_run <- "--dry-run" %in% args
overwrite <- "--overwrite" %in% args

config <- load_pipeline_config()
samples <- load_sample_manifest(config)
sample_ids <- as.character(samples$sample_id)
output_root <- here(config$project$outputs_dir)
input_paths <- file.path(output_root, "xenium", "vz", "07_mapped", "rds", paste0(sample_ids, "_VZ_QC_Subclusters.rds"))
output_dir <- file.path(output_root, "xenium", "vz", "10d_purkinje_reviewer_spatial_validation")
table_dir <- file.path(output_dir, "tables")
plot_dir <- file.path(output_dir, "plots")
output_paths <- c(
  file.path(table_dir, "Xenium_VZ_Purkinje_ReviewerSpatial_SelectedSamples.csv"),
  file.path(table_dir, "Xenium_VZ_Purkinje_ReviewerSpatial_GeneAvailability.csv"),
  file.path(table_dir, "Xenium_VZ_Purkinje_ReviewerSpatial_ScaleLimits.csv"),
  file.path(table_dir, "Xenium_VZ_Purkinje_ReviewerSpatial_Provenance.csv"),
  file.path(plot_dir, "Xenium_VZ_Purkinje_ReviewerSpatialValidation.pdf")
)
if (dry_run) {
  ok <- compact_dry_run("VZ Purkinje reviewer spatial validation (paths only; no RDS loading)",
                        inputs = input_paths, outputs = output_paths,
                        checks = c(cairo = capabilities("cairo")))
  quit(save = "no", status = if (ok) 0L else 1L)
}
needed <- c("Seurat", "SeuratObject", "Matrix", "ggplot2", "patchwork")
if (!all(vapply(needed, requireNamespace, quietly = TRUE, FUN.VALUE = logical(1)))) {
  stop("The project renv environment requires: ", paste(needed, collapse = ", "))
}
if (any(!file.exists(input_paths))) stop("Missing mapped VZ RDS file(s):\n- ", paste(input_paths[!file.exists(input_paths)], collapse = "\n- "))
existing_outputs <- output_paths[file.exists(output_paths)]
if (length(existing_outputs) && !overwrite) stop("Refusing to overwrite reviewer spatial-validation outputs:\n- ", paste(existing_outputs, collapse = "\n- "), "\nUse --overwrite only after review.")

matrix_layer <- function(object, assay, name) {
  available <- SeuratObject::Layers(object[[assay]])
  if (!name %in% available) stop("Assay ", assay, " lacks ", name, ". Available: ", paste(available, collapse = ", "))
  SeuratObject::LayerData(object[[assay]], layer = name)
}
pcw_number <- function(values) suppressWarnings(as.numeric(sub("^PCW", "", as.character(values), ignore.case = TRUE)))
spatial_coordinates <- function(object, sample_id) {
  xy <- Seurat::GetTissueCoordinates(object, type = "Xenium")
  required <- c("cell", "x", "y")
  if (!all(required %in% names(xy)) || anyDuplicated(xy$cell)) stop(sample_id, " has invalid Xenium spatial coordinates.")
  matches <- match(as.character(xy$cell), colnames(object))
  if (anyNA(matches)) stop(sample_id, " coordinate cells do not align to object cells.")
  data.frame(cell = as.character(xy$cell), plot_x = xy$y, plot_y = xy$x, object_index = matches, stringsAsFactors = FALSE)
}
make_gene_plot <- function(spatial_data, values, gene, limit, sample_id) {
  frame <- spatial_data
  frame$expression <- values[match(frame$cell, names(values))]
  if (anyNA(frame$expression)) stop(sample_id, " has unmatched ", gene, " expression values.")
  ggplot2::ggplot(frame, ggplot2::aes(plot_x, plot_y, colour = expression)) +
    spatial_point_layer(frame, ggplot2::aes(plot_x, plot_y, colour = expression), point_size = 0.65, rasterize = TRUE) +
    ggplot2::scale_colour_gradientn(colours = expression_colours, values = expression_values,
                                    limits = c(0, limit), oob = scales::squish, na.value = expression_colours[[1]], name = "Normalized\nexpression") +
    ggplot2::coord_fixed(expand = FALSE) + ggplot2::labs(title = gene) + spatial_black_theme() +
    ggplot2::theme(legend.position = "right", plot.title = ggplot2::element_text(size = 12, face = "italic"))
}
make_unavailable_plot <- function(gene, sample_id) {
  ggplot2::ggplot(data.frame(x = 0, y = 0), ggplot2::aes(x, y)) + ggplot2::geom_blank() +
    ggplot2::annotate("text", x = 0, y = 0, label = paste(gene, "not assayed\nin", sample_id), colour = "white", size = 5) +
    ggplot2::coord_fixed(xlim = c(-1, 1), ylim = c(-1, 1)) + ggplot2::labs(title = gene) + spatial_black_theme() +
    ggplot2::theme(legend.position = "none", plot.title = ggplot2::element_text(size = 12, face = "italic"))
}
make_subcluster_plot <- function(spatial_data, labels, target_group, sample_id, pcw, overview = FALSE) {
  frame <- spatial_data
  frame$label <- factor(labels[frame$object_index], levels = pc_groups)
  if (overview) {
    foreground <- frame[frame$label %in% pc_groups, , drop = FALSE]
    background <- frame[!frame$label %in% pc_groups, , drop = FALSE]
    p <- ggplot2::ggplot() +
      spatial_point_layer(background, ggplot2::aes(plot_x, plot_y), point_size = 0.3, color = "#505050", rasterize = TRUE) +
      spatial_point_layer(foreground, ggplot2::aes(plot_x, plot_y, color = label), point_size = 1.0, rasterize = TRUE) +
      ggplot2::scale_color_manual(values = pc_colors, drop = FALSE)
    title <- paste0(sample_id, " (", pcw, ")\nall PC subclusters")
  } else {
    foreground <- frame[frame$label == target_group, , drop = FALSE]
    background <- frame[frame$label != target_group | is.na(frame$label), , drop = FALSE]
    if (!nrow(foreground)) stop(sample_id, " lacks ", target_group, ".")
    p <- ggplot2::ggplot() +
      spatial_point_layer(background, ggplot2::aes(plot_x, plot_y), point_size = 0.3, color = "#505050", rasterize = TRUE) +
      spatial_point_layer(foreground, ggplot2::aes(plot_x, plot_y), point_size = 1.1, color = unname(pc_colors[[target_group]]), rasterize = TRUE)
    title <- paste0(sample_id, " (", pcw, ")\n", target_group, " (n=", nrow(foreground), ")")
  }
  p + ggplot2::coord_fixed(expand = FALSE) + ggplot2::labs(title = title) + spatial_black_theme() +
    ggplot2::theme(legend.position = if (overview) "right" else "none", plot.title = ggplot2::element_text(size = 10))
}

# Discover PCW and choose representative samples from the object metadata,
# rather than relying on a hard-coded sample-to-age mapping. Candidate samples
# must contain every approved PC group; ties favour complete marker coverage and
# then the largest smallest subcluster, for readable maps.
discovery <- list()
for (i in seq_along(input_paths)) {
  object <- readRDS(input_paths[[i]])
  required <- c("VZ_subcluster", "PCW")
  missing <- setdiff(required, colnames(object[[]]))
  if (length(missing)) stop(sample_ids[[i]], " lacks metadata: ", paste(missing, collapse = ", "))
  labels <- as.character(object$VZ_subcluster)
  assert_current_vz_purkinje_labels(labels)
  pcw <- unique(as.character(object$PCW[labels %in% pc_groups]))
  pcw <- pcw[!is.na(pcw) & nzchar(pcw)]
  if (length(pcw) != 1L || !is.finite(pcw_number(pcw))) stop(sample_ids[[i]], " has invalid PCW metadata among Purkinje cells.")
  group_counts <- table(factor(labels, levels = pc_groups))
  assayed <- if ("Xenium" %in% SeuratObject::Assays(object)) all_markers %in% rownames(object[["Xenium"]]) else rep(FALSE, length(all_markers))
  discovery[[i]] <- data.frame(sample_id = sample_ids[[i]], PCW = pcw[[1]], PCW_numeric = pcw_number(pcw),
                               all_groups_present = all(group_counts > 0), smallest_pc_subcluster = min(group_counts),
                               assayed_requested_markers = sum(assayed), stringsAsFactors = FALSE)
  rm(object); invisible(gc())
}
discovery <- do.call(rbind, discovery)
candidates <- discovery[discovery$all_groups_present, , drop = FALSE]
if (!nrow(candidates)) stop("No manifest sample contains all five approved Purkinje subclusters.")
available_ages <- sort(unique(candidates$PCW_numeric))
n_selected <- min(5L, length(available_ages))
desired_ages <- seq(min(available_ages), max(available_ages), length.out = n_selected)
target_ages <- unique(vapply(desired_ages, function(age) available_ages[[which.min(abs(available_ages - age))]], numeric(1)))
if (length(target_ages) != n_selected) stop("Could not select ", n_selected, " unique representative ages.")
selected <- do.call(rbind, lapply(target_ages, function(age) {
  candidates_at_age <- candidates[candidates$PCW_numeric == age, , drop = FALSE]
  candidates_at_age <- candidates_at_age[order(-candidates_at_age$assayed_requested_markers, -candidates_at_age$smallest_pc_subcluster, candidates_at_age$sample_id), , drop = FALSE]
  candidates_at_age[1, , drop = FALSE]
}))
# Preserve the age-spanning selection rule while allowing a documented,
# scientifically equivalent representative-sample substitution for display.
selection_overrides <- c(
  "GZFB328_1_X_G_6" = "GZFB328_1_X_G_3",
  "GZFB_20_X_G_10" = "GZFB_20_X_G_7"
)
for (original_sample in names(selection_overrides)) {
  selected_index <- which(selected$sample_id == original_sample)
  if (!length(selected_index)) next
  replacement_sample <- unname(selection_overrides[[original_sample]])
  replacement <- candidates[candidates$sample_id == replacement_sample, , drop = FALSE]
  if (nrow(replacement) != 1L) stop("Reviewer spatial-selection override ", replacement_sample, " is not an eligible sample containing all five Purkinje groups.")
  if (!identical(replacement$PCW_numeric[[1]], selected$PCW_numeric[[selected_index]])) {
    stop("Reviewer spatial-selection override ", replacement_sample, " does not match the selected PCW for ", original_sample, ".")
  }
  selected[selected_index, names(replacement)] <- replacement
}
selected$selection_rank <- seq_len(nrow(selected))
selected$selection_rule <- "Age-spanning sample; all five PC groups required; ties resolve by requested-marker coverage then smallest PC-subcluster size; documented same-PCW display overrides applied when configured."

# Compute a single display scale per gene across every selected sample so that a
# marker has directly comparable colour interpretation across rows.
positive_values <- stats::setNames(vector("list", length(all_markers)), all_markers)
gene_availability <- list()
for (sample_id in selected$sample_id) {
  object <- readRDS(input_paths[match(sample_id, sample_ids)])
  normalized <- matrix_layer(object, "Xenium", "data")
  for (gene in all_markers) {
    present <- gene %in% rownames(normalized)
    gene_availability[[length(gene_availability) + 1L]] <- data.frame(sample_id = sample_id, gene = gene, assayed = present, stringsAsFactors = FALSE)
    if (present) {
      values <- as.numeric(normalized[gene, , drop = TRUE])
      positive_values[[gene]] <- c(positive_values[[gene]], values[is.finite(values) & values > 0])
    }
  }
  rm(object, normalized); invisible(gc())
}
scale_limits <- vapply(all_markers, function(gene) {
  values <- positive_values[[gene]]
  if (!length(values)) NA_real_ else max(stats::quantile(values, probs = 0.99, names = FALSE), .Machine$double.eps)
}, numeric(1))
if (anyNA(scale_limits)) stop("No selected sample assays or expresses requested marker(s): ", paste(names(scale_limits)[is.na(scale_limits)], collapse = ", "))
scale_table <- data.frame(gene = names(scale_limits), display_max = unname(scale_limits), percentile = 0.99, stringsAsFactors = FALSE)

dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)
temporary_pdf <- tempfile(pattern = ".Xenium_VZ_Purkinje_ReviewerSpatialValidation_", tmpdir = plot_dir, fileext = ".pdf")
on.exit(unlink(temporary_pdf, force = TRUE), add = TRUE)
grDevices::cairo_pdf(temporary_pdf, width = 18, height = 23, onefile = TRUE)
for (panel_name in names(state_panels)) {
  marker_pair <- state_panels[[panel_name]]
  page_rows <- list()
  for (sample_id in selected$sample_id) {
    object <- readRDS(input_paths[match(sample_id, sample_ids)])
    labels <- as.character(object$VZ_subcluster)
    assert_current_vz_purkinje_labels(labels)
    pcw <- unique(as.character(object$PCW[labels %in% pc_groups]))
    coords <- spatial_coordinates(object, sample_id)
    normalized <- matrix_layer(object, "Xenium", "data")
    subcluster_plot <- make_subcluster_plot(coords, labels, panel_name, sample_id, pcw[[1]], overview = FALSE)
    gene_plots <- lapply(marker_pair, function(gene) {
      if (!gene %in% rownames(normalized)) return(make_unavailable_plot(gene, sample_id))
      values <- as.numeric(normalized[gene, coords$object_index, drop = TRUE])
      names(values) <- coords$cell
      make_gene_plot(coords, values, gene, scale_limits[[gene]], sample_id)
    })
    page_rows[[length(page_rows) + 1L]] <- patchwork::wrap_plots(c(list(subcluster_plot), gene_plots), ncol = 3)
    rm(object, normalized); invisible(gc())
  }
  page_title <- paste0(panel_name, ": spatial location and marker expression")
  page <- patchwork::wrap_plots(page_rows, ncol = 1) + patchwork::plot_annotation(
    title = page_title,
    subtitle = paste0("Five age-spanning Xenium samples. Grey = other cells; coloured points = requested PC subcluster. Expression scales are shared within each gene across selected samples.")
  )
  print(page)
}
grDevices::dev.off()
if (is.na(file.info(temporary_pdf)$size) || file.info(temporary_pdf)$size < 10000L) stop("Reviewer spatial-validation PDF is empty or implausibly small.")
write.csv(selected, output_paths[[1]], row.names = FALSE)
write.csv(do.call(rbind, gene_availability), output_paths[[2]], row.names = FALSE)
write.csv(scale_table, output_paths[[3]], row.names = FALSE)
write.csv(data.frame(created_at_utc = format(Sys.time(), tz = "UTC", usetz = TRUE), samples_in_manifest = length(sample_ids), representative_samples = nrow(selected), representative_ages = paste(selected$PCW, collapse = ";"), label_column = "VZ_subcluster", expression_assay = "Xenium", expression_layer = "data", state_panels = paste(names(state_panels), collapse = ";"), marker_pairs = paste(vapply(state_panels, paste, collapse = "+", character(1)), collapse = ";"), scale_rule = "99th percentile of nonzero normalized expression across selected samples, separately per gene", purpose = "Read-only reviewer-facing spatial validation; no changes to labels, RDS files, or QC.", stringsAsFactors = FALSE), output_paths[[4]], row.names = FALSE)
if (!file.rename(temporary_pdf, output_paths[[5]])) stop("Could not atomically place reviewer spatial-validation PDF.")
if (any(is.na(file.info(output_paths)$size) | file.info(output_paths)$size <= 0L)) stop("Incomplete reviewer spatial-validation output set.")
message("Completed Purkinje reviewer spatial validation: ", output_paths[[5]])
