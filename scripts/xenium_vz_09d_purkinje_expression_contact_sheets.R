#!/usr/bin/env Rscript
# Stage-09d: one PCW-ordered contact sheet per Purkinje marker with one shared legend.
rm(list = ls())
options(bitmapType = "cairo")

suppressPackageStartupMessages(library(here))
source(here("scripts", "R", "config.R"))
source(here("scripts", "R", "spatial_report_helpers.R"))
source(here("scripts", "xenium_vz_purkinje_expression_plot_sample.R"))

contact_sheet_pdf_name <- function(gene) {
  paste0("Xenium_VZ_Purkinje_", gene, "_AllSamples_SpatialFeature_ContactSheet.pdf")
}

combine_contact_sheets <- function(all_samples_dir, genes, dry_run, overwrite) {
  pdf_tools <- Sys.which(c("pdfinfo", "pdfunite"))
  missing_tools <- names(pdf_tools)[!nzchar(pdf_tools)]
  if (length(missing_tools)) {
    stop("Required Poppler command(s) are unavailable: ", paste(missing_tools, collapse = ", "))
  }
  input_paths <- file.path(all_samples_dir, vapply(genes, contact_sheet_pdf_name, character(1)))
  output_pdf <- file.path(
    all_samples_dir, "Xenium_VZ_Purkinje_AllGenes_AllSamples_SpatialFeature_ContactSheets.pdf"
  )
  output_manifest <- sub("\\.pdf$", "_manifest.csv", output_pdf)
  missing_inputs <- input_paths[!file.exists(input_paths)]
  if (length(missing_inputs)) {
    stop("Missing ", length(missing_inputs), " marker contact sheet(s):\n- ",
         paste(missing_inputs, collapse = "\n- "))
  }
  input_info <- file.info(input_paths)
  invalid_inputs <- input_paths[is.na(input_info$size) | input_info$size < 1000L]
  if (length(invalid_inputs)) {
    stop("Contact sheet(s) are empty or implausibly small:\n- ", paste(invalid_inputs, collapse = "\n- "))
  }
  input_pages <- vapply(input_paths, pdf_page_count, integer(1),
                        pdfinfo_command = pdf_tools[["pdfinfo"]])
  if (any(input_pages != 1L)) stop("Each marker contact sheet must contain exactly one page.")
  if (dry_run) {
    message("DRY-RUN PASS | Purkinje contact-sheet merge | inputs=", length(input_paths),
            " | pages=", length(input_paths), " | output=", output_pdf)
    return(invisible(NULL))
  }
  existing_outputs <- c(output_pdf, output_manifest)[file.exists(c(output_pdf, output_manifest))]
  if (length(existing_outputs) && !overwrite) {
    stop("Refusing to overwrite merged contact-sheet output(s):\n- ",
         paste(existing_outputs, collapse = "\n- "), "\nUse --overwrite only after review.")
  }
  dir.create(all_samples_dir, recursive = TRUE, showWarnings = FALSE)
  temporary_pdf <- tempfile(pattern = ".purkinje_contact_sheets_", tmpdir = all_samples_dir, fileext = ".pdf")
  temporary_manifest <- tempfile(pattern = ".purkinje_contact_sheets_", tmpdir = all_samples_dir, fileext = ".csv")
  on.exit(unlink(c(temporary_pdf, temporary_manifest), force = TRUE), add = TRUE)
  merge_output <- suppressWarnings(system2(
    pdf_tools[["pdfunite"]], args = c(shQuote(input_paths), shQuote(temporary_pdf)),
    stdout = TRUE, stderr = TRUE
  ))
  if (!is.null(attr(merge_output, "status")) && attr(merge_output, "status") != 0L) {
    stop("pdfunite failed for Purkinje contact sheets:\n", paste(merge_output, collapse = "\n"))
  }
  if (pdf_page_count(temporary_pdf, pdfinfo_command = pdf_tools[["pdfinfo"]]) != length(input_paths)) {
    stop("Merged Purkinje contact-sheet PDF has an unexpected page count.")
  }
  utils::write.csv(data.frame(
    page = seq_along(genes), gene = genes,
    input_pdf = normalizePath(input_paths, mustWork = TRUE),
    input_bytes = input_info$size,
    stringsAsFactors = FALSE
  ), temporary_manifest, row.names = FALSE)
  if (!file.rename(temporary_pdf, output_pdf) || !file.rename(temporary_manifest, output_manifest)) {
    stop("Could not atomically place merged Purkinje contact-sheet outputs.")
  }
  message("Created ", length(input_paths), "-page merged Purkinje contact-sheet PDF: ", output_pdf)
  invisible(c(output_pdf, output_manifest))
}

config <- load_pipeline_config()
samples <- load_sample_manifest(config)
page_map <- build_stage8_pcw_page_map(config, samples)
genes <- vz_compact_lineage_markers[["Purkinje"]]
args <- commandArgs(trailingOnly = TRUE)
if (identical(args, "--list")) {
  write.table(data.frame(task_id = seq_along(genes), gene = genes), row.names = FALSE,
              quote = FALSE, sep = "\t")
  quit(save = "no", status = 0L)
}
valid_options <- c("--dry-run", "--overwrite", "--combine")
unknown_options <- args[startsWith(args, "--") & !args %in% valid_options]
if (length(unknown_options)) stop("Unknown option(s): ", paste(unknown_options, collapse = ", "))
dry_run <- "--dry-run" %in% args
overwrite <- "--overwrite" %in% args
combine_reports <- "--combine" %in% args
if (dry_run && overwrite) stop("--dry-run and --overwrite cannot be combined.")
task_args <- args[!args %in% valid_options]
if (length(task_args) > 1L || (combine_reports && length(task_args))) {
  stop("Usage: Rscript scripts/xenium_vz_09d_purkinje_expression_contact_sheets.R [--list | --combine [--dry-run|--overwrite] | [--dry-run|--overwrite] TASK_ID]")
}
output_root <- here(config$project$outputs_dir)
output_base <- file.path(output_root, "xenium", "vz", "09c_purkinje_spatial_expression")
spatial_feature_dir <- file.path(output_base, "spatial_feature_pdfs")
all_samples_dir <- file.path(output_base, "all_samples_pdfs")
if (combine_reports) {
  combine_contact_sheets(all_samples_dir, genes, dry_run, overwrite)
  quit(save = "no", status = 0L)
}
task_value <- if (length(task_args)) task_args[[1]] else Sys.getenv("SLURM_ARRAY_TASK_ID", unset = "")
task_id <- suppressWarnings(as.integer(task_value))
if (is.na(task_id) || task_id < 1L || task_id > length(genes)) {
  stop("TASK_ID must be between 1 and ", length(genes), ". Use --list to inspect the mapping.")
}

gene <- genes[[task_id]]
scale_limits_path <- file.path(output_base, "Xenium_VZ_Purkinje_SpatialFeature_scale_limits.csv")
input_paths <- file.path(output_root, "xenium", "vz", "07_mapped", "rds",
                         paste0(page_map$sample_id, "_VZ_QC_Subclusters.rds"))
output_pdf <- file.path(all_samples_dir, contact_sheet_pdf_name(gene))
if (dry_run) {
  compact_dry_run(paste0("VZ Purkinje ", gene, " spatial-expression contact sheet; 41 PCW-ordered panels"),
                  inputs = c(input_paths, scale_limits_path), outputs = output_pdf)
  quit(save = "no", status = 0L)
}
if (file.exists(output_pdf) && !overwrite) {
  stop("Refusing to overwrite existing Purkinje contact sheet: ", output_pdf,
       "\nUse --overwrite only after review.")
}
dir.create(all_samples_dir, recursive = TRUE, showWarnings = FALSE)
scale_limit <- read_purkinje_expression_scale_limits(scale_limits_path, gene)[[gene]]

panel_theme <- ggplot2::theme(
  plot.background = ggplot2::element_rect(fill = "black", colour = NA),
  panel.background = ggplot2::element_rect(fill = "black", colour = NA),
  plot.title = ggplot2::element_text(colour = "white", hjust = 0.5, size = 9),
  legend.position = "none"
)
panel_width_in <- 6
panel_height_in <- 4.5
panel_dpi <- 160
render_panel <- function(path, sample_id, pcw, output_png) {
  object <- readRDS(path)
  if (!"Xenium" %in% names(object@assays)) stop(sample_id, " lacks the Xenium assay.")
  DefaultAssay(object) <- "Xenium"
  title <- paste0(sample_id, " (", pcw, ")")
  plot <- if (gene %in% rownames(object[["Xenium"]])) {
    Seurat::SpatialFeaturePlot(object, features = gene,
                               pt.size.factor = purkinje_spatial_expression_point_size) &
      ggplot2::scale_fill_gradientn(
        colours = purkinje_spatial_expression_colors,
        values = purkinje_spatial_expression_color_values,
        limits = c(0, scale_limit), oob = scales::squish,
        na.value = purkinje_spatial_expression_colors[[1]]
      ) &
      ggplot2::ggtitle(title) & panel_theme
  } else {
    build_unavailable_spatial_feature_plot(sample_id, gene) + ggplot2::ggtitle(title) +
      ggplot2::theme(plot.background = ggplot2::element_rect(fill = "black", colour = NA),
                     plot.title = ggplot2::element_text(colour = "white", hjust = 0.5, size = 9))
  }
  ggplot2::ggsave(output_png, plot, device = grDevices::png,
                  width = panel_width_in, height = panel_height_in, units = "in",
                  dpi = panel_dpi, bg = "black", limitsize = FALSE)
  if (!file.exists(output_png) || file.info(output_png)$size < 1000L) {
    stop("Rendered contact-sheet panel is empty or implausibly small: ", output_png)
  }
  rm(object, plot)
  gc()
}

panel_directory <- tempfile(pattern = paste0(".", gene, "_contact_panels_"), tmpdir = all_samples_dir)
if (!dir.create(panel_directory, recursive = TRUE)) {
  stop("Could not create temporary contact-sheet panel directory: ", panel_directory)
}
on.exit(unlink(panel_directory, recursive = TRUE, force = TRUE), add = TRUE)
panel_paths <- file.path(panel_directory, sprintf("panel_%02d.png", seq_along(input_paths)))
for (i in seq_along(input_paths)) {
  message("Rendering ", gene, " panel ", i, " of ", length(input_paths), ": ", page_map$sample_id[[i]])
  render_panel(input_paths[[i]], page_map$sample_id[[i]], page_map$PCW[[i]], panel_paths[[i]])
}

legend_plot <- ggplot2::ggplot(data.frame(x = 1, value = c(0, scale_limit)),
                               ggplot2::aes(x, value, fill = value)) +
  ggplot2::geom_tile() +
  ggplot2::scale_fill_gradientn(colours = purkinje_spatial_expression_colors,
                                values = purkinje_spatial_expression_color_values,
                                limits = c(0, scale_limit), oob = scales::squish,
                                name = paste0(gene, " normalized expression")) +
  ggplot2::theme_void() +
  ggplot2::theme(
    plot.background = ggplot2::element_rect(fill = "black", colour = NA),
    legend.position = "right",
    legend.background = ggplot2::element_rect(fill = "black", colour = NA),
    legend.key = ggplot2::element_rect(fill = "black", colour = NA),
    legend.title = ggplot2::element_text(colour = "white", size = 9),
    legend.text = ggplot2::element_text(colour = "white")
  )
legend_path <- file.path(panel_directory, "legend.png")
ggplot2::ggsave(legend_path, legend_plot, device = grDevices::png,
                width = panel_width_in, height = panel_height_in, units = "in",
                dpi = panel_dpi, bg = "black", limitsize = FALSE)
rm(legend_plot)
gc()
if (!file.exists(legend_path) || file.info(legend_path)$size < 1000L) {
  stop("Rendered contact-sheet legend is empty or implausibly small: ", legend_path)
}

temporary_pdf <- tempfile(pattern = paste0(".", gene, "_contact_sheet_"), tmpdir = all_samples_dir, fileext = ".pdf")
on.exit(unlink(temporary_pdf, force = TRUE), add = TRUE)
grDevices::cairo_pdf(temporary_pdf, width = 42, height = 30, onefile = TRUE, bg = "black")
device_open <- TRUE
on.exit(if (device_open) grDevices::dev.off(), add = TRUE)
grid::grid.newpage()
grid::grid.rect(gp = grid::gpar(fill = "black", col = NA))
grid::grid.text(
  paste0(gene, ": Purkinje spatial expression across samples (PCW order)"),
  x = 0.5, y = 0.985, gp = grid::gpar(col = "white", fontsize = 18)
)
all_tile_paths <- c(panel_paths, legend_path)
tile_columns <- 7L
tile_rows <- 6L
tile_bottom <- 0.02
tile_top <- 0.95
tile_height <- (tile_top - tile_bottom) / tile_rows
for (i in seq_along(all_tile_paths)) {
  row <- (i - 1L) %/% tile_columns
  column <- (i - 1L) %% tile_columns
  tile_image <- png::readPNG(all_tile_paths[[i]])
  grid::grid.raster(
    tile_image,
    x = grid::unit((column + 0.5) / tile_columns, "npc"),
    y = grid::unit(tile_top - (row + 0.5) * tile_height, "npc"),
    width = grid::unit(1 / tile_columns, "npc"),
    height = grid::unit(tile_height, "npc"),
    interpolate = TRUE
  )
  rm(tile_image)
}
grDevices::dev.off()
device_open <- FALSE
if (!file.exists(temporary_pdf) || file.info(temporary_pdf)$size < 1000L) {
  stop("Contact-sheet PDF is empty or implausibly small: ", temporary_pdf)
}
if (pdf_page_count(temporary_pdf) != 1L) stop("Contact-sheet PDF must contain exactly one page: ", temporary_pdf)
if (!file.rename(temporary_pdf, output_pdf)) stop("Could not atomically place contact sheet: ", output_pdf)
message("Created one-page, 41-sample PCW contact sheet: ", output_pdf)
