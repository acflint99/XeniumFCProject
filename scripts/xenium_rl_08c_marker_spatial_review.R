#!/usr/bin/env Rscript

suppressPackageStartupMessages(library(here))
source(here("scripts", "R", "config.R"))
source(here("scripts", "R", "rl_analysis_variant.R"))
source(here("scripts", "R", "spatial_report_helpers.R"))

sample_ages <- c(GZFB_12_X_G_4 = 10, GZFB328_1_X_G_3 = 12,
                 GZFB_20_X_G_7 = 14, FB124_X_G = 17, GZFB_22_X_G_3 = 19)
# Approved raw cluster IDs and marker triplets for the resolution 0.8 review.
panels <- list(
  "19" = c("CALCB", "TPBG", "SLIT2"),
  "6" = c("TPBG", "OTX2", "RSPO3"),
  "18" = c("TNC", "PAX3", "FREM1"),
  "14" = c("TOP2A", "OTX2", "TPBG"),
  "3" = c("EOMES", "OTX2", "CACNA2D1"),
  "4" = c("EOMES", "NNAT", "RSPO3"),
  "0" = c("GRIA2", "PTPRM", "TRPC3"),
  "2" = c("RELN", "TRH", "CBLN1"),
  "10" = c("VSTM2L", "PARM1", "CBLN1"),
  "7" = c("SFRP1", "CXCR4", "NRN1"),
  "8" = c("SFRP1", "CXCR4", "MCM2"),
  "16" = c("PCNA", "CXCR4", "SFRP1"),
  "9" = c("ASIC1", "CDHR1", "INHBB"),
  "5" = c("PRPH", "GAP43", "CNTN2"),
  "13" = c("CNTN2", "GAP43", "TSPAN18"),
  "11" = c("GABRA6", "SEMA3C", "NEUROD1")
)
config <- load_pipeline_config()
sample_ids <- names(sample_ages)
stopifnot(all(sample_ids %in% load_sample_manifest(config)$sample_id))
branch <- rl_analysis_root(here(config$project$outputs_dir), "without_ecn")
inputs <- file.path(branch, "07_mapped", "rds", paste0(sample_ids, "_RL_QC_Subclusters.rds"))
evidence <- file.path(branch, "06_subclusters", "tables", "replicate_marker_evidence",
                      "Xenium_RL_Positive_Marker_Candidates.csv")
approval <- here("scripts", "reviews", "RL_variants", "without_ecn", "RL_subcluster_labels_Res0.8.csv")
destination <- file.path(branch, "08c_marker_spatial_review", "Xenium_RL_Marker_Spatial_Review.pdf")
args <- commandArgs(trailingOnly = TRUE)
if (length(args) && !identical(args, "--dry-run")) stop("Use --dry-run or no arguments.")
required <- c(inputs, evidence, approval)
if (length(args)) {
  ok <- compact_dry_run("RL marker spatial review (paths only)", required, destination)
  quit(save = "no", status = if (ok && !file.exists(destination)) 0L else 1L)
}
if (any(!file.exists(required))) stop("Missing inputs: ", paste(required[!file.exists(required)], collapse = ", "))
if (file.exists(destination)) stop("Existing PDF is protected: ", destination)
if (!capabilities("cairo") || !nzchar(Sys.which("pdfinfo"))) stop("Cairo and pdfinfo are required.")

approvals <- read.csv(approval, colClasses = "character")
if (anyDuplicated(approvals$cluster_id)) stop("Duplicate approval cluster IDs.")
approved <- approvals[match(names(panels), approvals$cluster_id), , drop = FALSE]
if (!isTRUE(all(toupper(approved$approved) == "TRUE")) ||
    anyNA(approved$subcluster_label) || anyDuplicated(approved$subcluster_label)) {
  stop("Missing or ambiguous approved label for a requested cluster.")
}
labels <- approved$subcluster_label
markers <- read.csv(evidence, colClasses = c(cluster = "character"))
keys <- paste(markers$cluster, markers$gene)
if (anyDuplicated(keys)) stop("Duplicate cluster-gene rows in marker evidence.")
support <- lapply(names(panels), function(id) {
  genes <- panels[[id]]
  rows <- markers[match(paste(id, genes), keys), , drop = FALSE]
  stopifnot(identical(rows$gene, genes), isTRUE(all(rows$direction_support_fraction > 0.5)),
            isTRUE(all(rows$median_sample_mean_log_expression_difference > 0)))
  setNames(paste0(rows$direction_support_n, "/", rows$n_eligible_samples), genes)
})
names(support) <- names(panels)
genes <- unique(unlist(panels, use.names = FALSE))

read_sample <- function(path, id) {
  message("Reading ", id)
  object <- readRDS(path)
  md <- object[[]]
  if (!all(c("PCW", "RL_subcluster") %in% names(md))) stop(id, " lacks mapped metadata.")
  ages <- unique(suppressWarnings(as.numeric(sub("^PCW", "", md$PCW, ignore.case = TRUE))))
  if (length(ages) != 1L || !isTRUE(ages == sample_ages[[id]])) stop(id, " has unexpected PCW.")
  spatial <- prepare_spatial_plot_data(object, "RL_subcluster", labels, id)
  ids <- colnames(object)
  if (anyDuplicated(ids) || !identical(rownames(md), ids) ||
      !setequal(ids, spatial$cell) || any(!is.finite(spatial$plot_x) | !is.finite(spatial$plot_y))) {
    stop(id, " has incomplete or invalid spatial coordinates or metadata.")
  }
  if (!"Xenium" %in% names(object@assays) ||
      !("data" %in% SeuratObject::Layers(object[["Xenium"]]))) stop(id, " lacks normalized Xenium data.")
  normalized <- SeuratObject::LayerData(object[["Xenium"]], layer = "data")
  if (!setequal(spatial$cell, colnames(normalized)) || anyDuplicated(colnames(normalized))) {
    stop(id, " normalized cell IDs do not match spatial coordinates.")
  }
  present <- intersect(genes, rownames(normalized))
  values <- as.matrix(normalized[present, spatial$cell, drop = FALSE])
  if (any(!is.finite(values) | values < 0)) stop(id, " has invalid normalized expression.")
  list(spatial = spatial, values = values)
}
samples <- setNames(vector("list", length(sample_ids)), sample_ids)
for (i in seq_along(samples)) {
  samples[[i]] <- read_sample(inputs[[i]], sample_ids[[i]])
  invisible(gc())
}
limits <- setNames(vapply(genes, function(gene) {
  nonzero <- unlist(lapply(samples, function(sample) {
    if (!gene %in% rownames(sample$values)) return(NULL)
    x <- sample$values[gene, ]
    x[x > 0]
  }), use.names = FALSE)
  if (!length(nonzero)) return(NA_real_)
  unname(stats::quantile(nonzero, 0.99))
}, numeric(1)), genes)

base_map <- function(spatial, title) {
  ggplot2::ggplot() +
    spatial_point_layer(spatial, ggplot2::aes(plot_x, plot_y),
                        point_size = 0.3, color = "#4A4A4A", rasterize = TRUE,
                        raster_pixels = c(900, 900)) +
    ggplot2::coord_fixed(xlim = range(spatial$plot_x), ylim = range(spatial$plot_y), expand = FALSE) +
    ggplot2::ggtitle(title) + spatial_black_theme()
}
marker_map <- function(sample, gene, replicate_support) {
  spatial <- sample$spatial
  available <- gene %in% rownames(sample$values)
  title <- paste0(gene, "  (", replicate_support, ")")
  if (available) {
    spatial$value <- sample$values[gene, ]
    foreground <- spatial[spatial$value > 0, , drop = FALSE]
  }
  if (!available || !nrow(foreground)) {
    state <- if (available) "no detected expression" else "not assayed"
    return(base_map(spatial, paste0(title, "\n", state)))
  }
  base_map(spatial, title) +
    spatial_point_layer(foreground, ggplot2::aes(plot_x, plot_y, colour = value),
                        point_size = 0.65, rasterize = TRUE, raster_pixels = c(900, 900)) +
    ggplot2::scale_colour_gradientn(
      colours = c("#7541A3", "#E653A0", "#FFB659", "#FFF4B7"),
      limits = c(0, limits[[gene]]), oob = scales::squish, name = NULL,
      guide = ggplot2::guide_colourbar(
        direction = "vertical", barheight = grid::unit(1, "cm"),
        label.theme = ggplot2::element_text(color = "white", size = 7)
      )
    ) +
    ggplot2::theme(legend.position = "right")
}
cluster_map <- function(spatial, label, id) {
  foreground <- spatial[which(spatial$cluster == label), , drop = FALSE]
  plot <- base_map(spatial, paste0(id, " (PCW", sample_ages[[id]], ")\nn = ", nrow(foreground)))
  if (!nrow(foreground)) return(plot)
  plot +
    spatial_point_layer(foreground, ggplot2::aes(plot_x, plot_y),
                        point_size = 0.8, color = "#39DFEF", rasterize = TRUE,
                        raster_pixels = c(900, 900))
}
render_report <- function() {
  dir.create(dirname(destination), showWarnings = FALSE, recursive = TRUE)
  temporary_pdf <- tempfile(".marker-review-", tmpdir = dirname(destination), fileext = ".pdf")
  on.exit(unlink(temporary_pdf), add = TRUE)
  grDevices::cairo_pdf(temporary_pdf, width = 22, height = 25, onefile = TRUE)
  tryCatch({
    for (i in seq_along(panels)) {
      label <- labels[[i]]
      message("Rendering ", label)
      plots <- unlist(lapply(seq_along(samples), function(j) {
        sample <- samples[[j]]
        c(list(cluster_map(sample$spatial, label, sample_ids[[j]])),
          lapply(panels[[i]], function(gene) {
            marker_map(sample, gene, support[[i]][[gene]])
          }))
      }), recursive = FALSE)
      print(patchwork::wrap_plots(plots, ncol = 4) + patchwork::plot_annotation(
        title = paste(label, "| spatial location and marker expression"),
        subtitle = paste("Rows: the five Purkinje review sections. Cyan: labeled subcluster.",
                         "Marker titles show supporting/eligible samples.",
                         "Normalized expression is scaled per gene across the five sections."),
        caption = sprintf("Cluster %s  |  Page %d of %d", names(panels)[[i]], i, length(panels))
      ))
      rm(plots)
      invisible(gc())
    }
  }, finally = grDevices::dev.off())
  if (pdf_page_count(temporary_pdf) != length(panels)) stop("Unexpected PDF page count.")
  if (!file.link(temporary_pdf, destination)) stop("Could not publish protected PDF: ", destination)
  message("Saved ", destination)
}
render_report()
