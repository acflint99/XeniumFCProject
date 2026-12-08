# Per-sample spatial gene-expression PDFs for the approved Purkinje marker panel.
suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
  library(here)
})

source(here("scripts", "color_palette.R"))
source(here("scripts", "R", "spatial_report_helpers.R"))

# Display-only spatial-expression styling. A small point size preserves local
# expression domains; zero is dark grey, low positive expression is purple,
# and high positive expression is yellow to white.
purkinje_spatial_expression_point_size <- 0.65
purkinje_spatial_expression_colors <- c(
  "#4A4A4A", "#6A1B9A", "#C23B9B", "#FFD166", "#FFFDE7"
)
# The second stop is effectively just above zero, ensuring true zeros remain
# grey while the low positive range begins purple on every shared gene scale.
purkinje_spatial_expression_color_values <- c(0, 1e-12, 0.55, 0.82, 1)

purkinje_expression_pdf_name <- function(sample_id, gene) {
  paste0(sample_id, "_VZ_Purkinje_", gene, "_SpatialFeature.pdf")
}

purkinje_expression_availability_name <- function(sample_id) {
  paste0(sample_id, "_VZ_Purkinje_SpatialFeature_marker_availability.csv")
}

read_purkinje_expression_scale_limits <- function(path, genes) {
  if (!file.exists(path)) stop("Purkinje spatial-expression scale limits not found: ", path)
  limits <- utils::read.csv(path, stringsAsFactors = FALSE, check.names = FALSE)
  required <- c("gene", "display_max")
  missing_columns <- setdiff(required, names(limits))
  if (length(missing_columns)) {
    stop("Purkinje spatial-expression scale limits lack: ", paste(missing_columns, collapse = ", "))
  }
  if (anyDuplicated(limits$gene)) stop("Purkinje spatial-expression scale limits contain duplicate genes.")
  limits <- limits[match(genes, limits$gene), , drop = FALSE]
  if (anyNA(limits$gene)) {
    stop("Purkinje spatial-expression scale limits omit: ",
         paste(genes[is.na(limits$gene)], collapse = ", "))
  }
  if (any(!is.finite(limits$display_max) | limits$display_max <= 0)) {
    stop("Purkinje spatial-expression scale limits must be finite and positive.")
  }
  stats::setNames(limits$display_max, limits$gene)
}

build_unavailable_spatial_feature_plot <- function(sample_id, gene) {
  ggplot2::ggplot(data.frame(x = 0, y = 0), ggplot2::aes(x, y)) +
    ggplot2::geom_blank() +
    ggplot2::annotate(
      "text", x = 0, y = 0,
      label = paste(gene, "not assayed in", sample_id), size = 6
    ) +
    ggplot2::coord_cartesian(xlim = c(-1, 1), ylim = c(-1, 1)) +
    ggplot2::labs(title = paste(sample_id, gene, "spatial expression")) +
    ggplot2::theme_void() +
    ggplot2::theme(plot.title = ggplot2::element_text(hjust = 0.5))
}

generate_purkinje_expression_spatial_pdfs <- function(sample_id, input_rds_path, output_dir,
                                                      scale_limits_path) {
  if (!file.exists(input_rds_path)) stop("VZ mapped input not found: ", input_rds_path)
  if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  genes <- vz_compact_lineage_markers[["Purkinje"]]
  scale_limits <- read_purkinje_expression_scale_limits(scale_limits_path, genes)
  output_paths <- file.path(output_dir, vapply(
    genes, function(gene) purkinje_expression_pdf_name(sample_id, gene), character(1)
  ))
  availability_path <- file.path(output_dir, purkinje_expression_availability_name(sample_id))

  obj <- readRDS(input_rds_path)
  if (!"Xenium" %in% names(obj@assays)) stop(sample_id, " lacks the Xenium assay.")
  if (!length(Seurat::Images(obj))) stop(sample_id, " has no spatial image/FOV.")
  DefaultAssay(obj) <- "Xenium"
  available_genes <- genes[genes %in% rownames(obj[["Xenium"]])]
  availability <- data.frame(
    sample_id = sample_id,
    gene = genes,
    assay_present = genes %in% available_genes,
    spatial_pdf = output_paths,
    stringsAsFactors = FALSE
  )

  temporary_paths <- vapply(
    genes,
    function(gene) tempfile(
      pattern = paste0(".", sample_id, "_", gene, "_"),
      tmpdir = output_dir, fileext = ".pdf"
    ),
    character(1)
  )
  on.exit(unlink(temporary_paths, force = TRUE), add = TRUE)
  temporary_availability <- tempfile(
    pattern = paste0(".", sample_id, "_availability_"), tmpdir = output_dir, fileext = ".csv"
  )
  on.exit(unlink(temporary_availability, force = TRUE), add = TRUE)

  for (i in seq_along(genes)) {
    gene <- genes[[i]]
    plot <- if (gene %in% available_genes) {
      Seurat::SpatialFeaturePlot(
        obj,
        features = gene,
        pt.size.factor = purkinje_spatial_expression_point_size
      ) &
        ggplot2::scale_fill_gradientn(
          colours = purkinje_spatial_expression_colors,
          values = purkinje_spatial_expression_color_values,
          limits = c(0, scale_limits[[gene]]),
          oob = scales::squish,
          na.value = purkinje_spatial_expression_colors[[1]]
        ) &
        ggplot2::ggtitle(paste(sample_id, gene, "spatial expression")) &
        ggplot2::theme(
          plot.title = ggplot2::element_text(hjust = 0.5),
          legend.position = "right"
        ) &
        ggplot2::theme(
          plot.background = ggplot2::element_rect(fill = "black", colour = NA),
          panel.background = ggplot2::element_rect(fill = "black", colour = NA),
          legend.background = ggplot2::element_rect(fill = "black", colour = NA),
          legend.key = ggplot2::element_rect(fill = "black", colour = NA),
          legend.title = ggplot2::element_text(colour = "white"),
          legend.text = ggplot2::element_text(colour = "white"),
          plot.title = ggplot2::element_text(colour = "white", hjust = 0.5)
        )
    } else {
      build_unavailable_spatial_feature_plot(sample_id, gene)
    }
    save_spatial_report_pdf(plot, temporary_paths[[i]], width = 10, height = 8)
  }

  temporary_info <- file.info(temporary_paths)
  # A deliberate text-only "not assayed" page can be much smaller than a full
  # spatial feature plot; the merge stage also validates every PDF's page count.
  invalid <- temporary_paths[is.na(temporary_info$size) | temporary_info$size < 1000L]
  if (length(invalid)) stop("Spatial feature PDF(s) are empty or implausibly small:\n- ",
                            paste(invalid, collapse = "\n- "))
  utils::write.csv(availability, temporary_availability, row.names = FALSE)
  if (!all(file.rename(c(temporary_paths, temporary_availability), c(output_paths, availability_path)))) {
    stop("Could not atomically place every Purkinje spatial-expression output for ", sample_id)
  }
  message("Created ", length(output_paths), " Purkinje spatial expression PDFs for ", sample_id,
          " (", sum(!availability$assay_present), " marker(s) not assayed).")
  invisible(c(output_paths, availability_path))
}
