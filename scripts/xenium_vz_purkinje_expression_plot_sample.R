# Per-sample spatial gene-expression PDFs for the approved Purkinje marker panel.
suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
  library(here)
})

source(here("scripts", "color_palette.R"))
source(here("scripts", "R", "spatial_report_helpers.R"))

purkinje_expression_pdf_name <- function(sample_id, gene) {
  paste0(sample_id, "_VZ_Purkinje_", gene, "_SpatialFeature.pdf")
}

generate_purkinje_expression_spatial_pdfs <- function(sample_id, input_rds_path, output_dir) {
  if (!file.exists(input_rds_path)) stop("VZ mapped input not found: ", input_rds_path)
  if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  genes <- vz_compact_lineage_markers[["Purkinje"]]
  output_paths <- file.path(output_dir, vapply(
    genes, purkinje_expression_pdf_name, character(1), sample_id = sample_id
  ))

  obj <- readRDS(input_rds_path)
  if (!"Xenium" %in% names(obj@assays)) stop(sample_id, " lacks the Xenium assay.")
  if (!length(Seurat::Images(obj))) stop(sample_id, " has no spatial image/FOV.")
  DefaultAssay(obj) <- "Xenium"
  missing_genes <- setdiff(genes, rownames(obj[["Xenium"]]))
  if (length(missing_genes)) {
    stop(sample_id, " Xenium assay lacks Purkinje marker gene(s): ",
         paste(missing_genes, collapse = ", "))
  }

  temporary_paths <- vapply(
    genes,
    function(gene) tempfile(
      pattern = paste0(".", sample_id, "_", gene, "_"),
      tmpdir = output_dir, fileext = ".pdf"
    ),
    character(1)
  )
  on.exit(unlink(temporary_paths, force = TRUE), add = TRUE)

  for (i in seq_along(genes)) {
    gene <- genes[[i]]
    plot <- Seurat::SpatialFeaturePlot(
      obj,
      features = gene,
      pt.size.factor = 1.5
    ) &
      ggplot2::ggtitle(paste(sample_id, gene, "spatial expression")) &
      ggplot2::theme(
        plot.title = ggplot2::element_text(hjust = 0.5),
        legend.position = "right"
      )
    save_spatial_report_pdf(plot, temporary_paths[[i]], width = 10, height = 8)
  }

  temporary_info <- file.info(temporary_paths)
  invalid <- temporary_paths[is.na(temporary_info$size) | temporary_info$size < 10000L]
  if (length(invalid)) stop("Spatial feature PDF(s) are empty or implausibly small:\n- ",
                            paste(invalid, collapse = "\n- "))
  if (!all(file.rename(temporary_paths, output_paths))) {
    stop("Could not atomically place every Purkinje spatial feature PDF for ", sample_id)
  }
  message("Created ", length(output_paths), " Purkinje spatial expression PDFs for ", sample_id)
  invisible(output_paths)
}
