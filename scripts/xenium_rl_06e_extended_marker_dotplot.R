#!/usr/bin/env Rscript

suppressPackageStartupMessages(library(here))
source(here("scripts", "R", "config.R"))
source(here("scripts", "R", "rl_analysis_variant.R"))
source(here("scripts", "color_palette.R"))

config <- load_pipeline_config()
branch <- rl_analysis_root(here(config$project$outputs_dir), "without_ecn")
input <- file.path(branch, "06_subclusters", "rds", "Xenium_RL_subclusters.rds")
args <- commandArgs(trailingOnly = TRUE)
if (anyDuplicated(args) || any(!args %in% c("--condensed", "--broad-colors", "--dry-run"))) {
  stop("Use [--condensed] [--broad-colors] [--dry-run].")
}
condensed <- "--condensed" %in% args
panel_name <- if (condensed) "Condensed" else "Extended"
output_dir <- file.path(branch, if (condensed) "06e_condensed_marker_review" else "06e_extended_marker_review")
if ("--broad-colors" %in% args) output_dir <- paste0(output_dir, "_broad_colors")
outputs <- file.path(output_dir, paste0("Xenium_RL_", panel_name,
                                      "_Marker_", c("DotPlot.pdf", "Comparison.csv")))
if ("--dry-run" %in% args) {
  ok <- compact_dry_run(paste(panel_name, "RL marker DotPlot (paths only)"), input, outputs,
                        checks = c(destination_clear = !any(file.exists(outputs))))
  quit(save = "no", status = if (ok) 0L else 1L)
}
if (!file.exists(input)) stop("Missing annotated RL RDS: ", input)
if (any(file.exists(outputs))) stop("Existing review outputs are protected: ", output_dir)

markers <- list(
  RL = c("CALCB", "SULF1", "TPBG", "OTX2", "RSPO3", "GLRA1", "HEY1", "FREM1", "TNC", "PAX3"),
  UBC = c("EOMES", "CACNA2D1", "ZFHX4", "NNAT", "PTPRM", "TRPC3",
          "CBLN1", "FAT2", "LGR4", "TRH", "RELN", "PARM1"),
  Granule = c("ATOH1", "MYCN", "SFRP1", "CXCR4", "CDHR1", "INHBB",
              "PRPH", "CPNE9", "CNTN2", "GABRA6", "SEMA3C", "GABRB2"),
  "Cell cycle" = c("TOP2A", "MKI67", "CCNB1", "PCNA", "TYMS"),
  "Bergmann glia" = c("SLC1A3", "MEGF10", "SOX2", "BCAN"),
  Purkinje = c("VSTM2L", "NTF3", "CDH11", "CRHR1", "KCNC1", "RPRM", "CALB1", "FOXP4", "DAB1")
)
if (condensed) {
  markers <- list(
    RL = c("CALCB", "TPBG", "RSPO3", "HEY1", "FREM1"),
    UBC = c("EOMES", "CACNA2D1", "PTPRM", "TRPC3", "FAT2"),
    Granule = c("SFRP1", "CXCR4", "INHBB", "CNTN2", "PRPH", "GABRA6", "SEMA3C"),
    "Cell cycle" = c("TOP2A", "PCNA"),
    "Bergmann glia" = c("SLC1A3", "BCAN"),
    Purkinje = c("NTF3", "CDH11", "CALB1", "FOXP4")
  )
  stopifnot(length(unique(unlist(markers, use.names = FALSE))) == 25L)
}
families <- list(
  RL = c("RL VZ", "RL SVZ 1", "RL SVZ 2", "Cycling RL SVZ Progenitors"),
  UBC = c("Immature UBCs 1", "Immature UBCs 2", "Mature UBCs 1", "Mature UBCs 2", "Mature UBCs 3"),
  Granule = c("Prolif GCPs 1", "Prolif GCPs 2", "Cycling GCPs", "Differentiating GCs",
              "Migrating GCs 1", "Migrating GCs 2", "Mature GCs"),
  Other = c("Cycling Progenitors", "Bergmann Glia", "Late-born Purkinjes 1", "Maturing Purkinjes")
)
obj <- readRDS(input)
labels <- as.character(obj$RL_subcluster)
expected <- unlist(families, use.names = FALSE)
if (length(labels) != ncol(obj) || anyNA(labels) ||
    !setequal(unique(labels), c(expected, "Unresolved"))) {
  stop("The input labels do not match the approved eCN-excluded RL annotation.")
}
if (!"Xenium" %in% names(obj@assays) ||
    !"data" %in% SeuratObject::Layers(obj[["Xenium"]])) stop("Normalized Xenium data are required.")
missing <- setdiff(unlist(markers, use.names = FALSE), rownames(obj[["Xenium"]]))
if (length(missing)) {
  if (condensed) stop("Condensed marker genes missing from Xenium: ", paste(missing, collapse = ", "))
  message("Unassayed candidate genes omitted: ", paste(missing, collapse = ", "))
  markers <- lapply(markers, setdiff, y = missing)
}
if (any(lengths(markers) == 0L)) stop("A marker group has no assayed genes.")

obj <- SeuratObject::`Idents<-`(obj, value = factor(labels, levels = c(rev(expected), "Unresolved")))
plot <- workflow_dotplot(
  obj, features = markers, assay = "Xenium", idents = rev(expected),
  cluster.idents = FALSE, cols = c("grey92", "#B91C1C")
) +
  ggplot2::labs(title = paste("RL", tolower(panel_name), "marker review"),
                subtitle = "eCN-excluded cohort") +
  ggplot2::theme(
    axis.text.x = ggplot2::element_text(angle = 55, hjust = 1),
    strip.background = ggplot2::element_rect(fill = "white", colour = NA)
  )

strip_keys <- c(RL = "RL", UBC = "UBC", Granule = "Granule",
                "Cell cycle" = "Cycling Cells", "Bergmann glia" = "Glia",
                Purkinje = "Purkinje")
grDevices::pdf(file = NULL)
colored_plot <- tryCatch(
  workflow_dotplot_grob(
    plot, strip_colors = setNames(unname(cluster_colors[strip_keys]), names(strip_keys))
  ),
  finally = grDevices::dev.off()
)

data <- plot$data
family <- setNames(rep(names(families), lengths(families)), expected)
counts <- table(labels)
comparison <- data.frame(
  subcluster = as.character(data$id), gene = as.character(data$features.plot),
  marker_group = as.character(data$feature.groups),
  cells_in_subcluster = as.integer(counts[as.character(data$id)]),
  pct_detected = data$pct.exp, mean_expression = data$avg.exp,
  scaled_mean_expression = data$avg.exp.scaled
)
comparison$family <- unname(family[comparison$subcluster])
peer_groups <- split(seq_len(nrow(comparison)), list(comparison$family, comparison$gene), drop = TRUE)
comparison$highest_peer_detection <- NA_real_
comparison$highest_peer_subcluster <- NA_character_
for (rows in peer_groups) {
  for (row in rows) {
    peers <- setdiff(rows, row)
    best <- peers[which.max(comparison$pct_detected[peers])]
    comparison$highest_peer_detection[row] <- comparison$pct_detected[best]
    comparison$highest_peer_subcluster[row] <- comparison$subcluster[best]
  }
}
comparison$detection_gap_pp <- comparison$pct_detected - comparison$highest_peer_detection

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
temporary <- c(tempfile(tmpdir = output_dir, fileext = ".pdf"),
               tempfile(tmpdir = output_dir, fileext = ".csv"))
tryCatch({
  ggplot2::ggsave(temporary[[1]], colored_plot, device = grDevices::cairo_pdf,
                  width = max(16, 4 + 0.36 * sum(lengths(markers))), height = 10)
  write.csv(comparison, temporary[[2]], row.names = FALSE)
  if (any(is.na(file.size(temporary)) | file.size(temporary) == 0)) stop("Incomplete review outputs.")
  if (!all(file.link(temporary, outputs))) stop("Could not publish protected review outputs.")
}, finally = unlink(temporary))
message("Saved ", paste(outputs, collapse = "\n"))
