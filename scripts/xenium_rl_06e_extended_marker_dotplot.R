#!/usr/bin/env Rscript

suppressPackageStartupMessages(library(here))
source(here("scripts", "R", "config.R"))
source(here("scripts", "R", "rl_analysis_variant.R"))
source(here("scripts", "color_palette.R"))

config <- load_pipeline_config()
branch <- rl_analysis_root(here(config$project$outputs_dir), "without_ecn")
input <- file.path(branch, "06_subclusters", "rds", "Xenium_RL_subclusters.rds")
output_dir <- file.path(branch, "06e_extended_marker_review")
outputs <- file.path(output_dir, c("Xenium_RL_Extended_Marker_DotPlot.pdf",
                                  "Xenium_RL_Extended_Marker_Comparison.csv"))
args <- commandArgs(trailingOnly = TRUE)
if (identical(args, "--dry-run")) {
  ok <- compact_dry_run("Extended RL marker DotPlot (paths only)", input, outputs,
                        checks = c(destination_clear = !any(file.exists(outputs))))
  quit(save = "no", status = if (ok) 0L else 1L)
}
if (length(args)) stop("Use --dry-run or no arguments.")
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
  message("Unassayed candidate genes omitted: ", paste(missing, collapse = ", "))
  markers <- lapply(markers, setdiff, y = missing)
}
if (any(lengths(markers) == 0L)) stop("A marker group has no assayed genes.")

obj <- SeuratObject::`Idents<-`(obj, value = factor(labels, levels = c(rev(expected), "Unresolved")))
plot <- workflow_dotplot(
  obj, features = markers, assay = "Xenium", idents = rev(expected),
  cluster.idents = FALSE, cols = c("grey92", "#B91C1C")
) +
  ggplot2::labs(title = "RL extended marker review",
                subtitle = "eCN-excluded cohort | candidate markers grouped by program") +
  ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 55, hjust = 1))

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
  ggplot2::ggsave(temporary[[1]], plot, device = grDevices::cairo_pdf,
                  width = max(16, 4 + 0.36 * sum(lengths(markers))), height = 10)
  write.csv(comparison, temporary[[2]], row.names = FALSE)
  if (any(is.na(file.size(temporary)) | file.size(temporary) == 0)) stop("Incomplete review outputs.")
  if (!all(file.link(temporary, outputs))) stop("Could not publish protected review outputs.")
}, finally = unlink(temporary))
message("Saved ", paste(outputs, collapse = "\n"))
