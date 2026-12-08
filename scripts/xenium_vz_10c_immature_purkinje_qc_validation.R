#!/usr/bin/env Rscript
# Read-only validation of the Immature Purkinje population.  This does not
# change labels, cells, RDS files, QC thresholds, or spatial coordinates.
rm(list = ls())
options(bitmapType = "cairo")

suppressPackageStartupMessages(library(here))
source(here("scripts", "R", "config.R"))
source(here("scripts", "color_palette.R"))

pc_groups <- c("Early-born Purkinjes", "Immature Purkinjes", "Late-born Purkinjes 1", "Late-born Purkinjes 2", "Maturing Purkinjes")
target_group <- "Immature Purkinjes"
core_genes <- c("RORA", "PCP4", "CA8", "CALB1", "ITPR1", "SKOR2", "DAB1", "FOXP2")
immature_genes <- c("DCX", "STMN2", "TUBB2B", "TUBA1A", "GAP43", "ELAVL3", "NEUROD1", "NHLH1", "TUBB3", "RELN")

args <- commandArgs(trailingOnly = TRUE)
valid_options <- c("--dry-run", "--overwrite")
if (any(!args %in% valid_options) || all(valid_options %in% args)) {
  stop("Usage: Rscript scripts/xenium_vz_10c_immature_purkinje_qc_validation.R [--dry-run|--overwrite]")
}
dry_run <- "--dry-run" %in% args
overwrite <- "--overwrite" %in% args

config <- load_pipeline_config()
samples <- load_sample_manifest(config)
sample_ids <- as.character(samples$sample_id)
output_root <- here(config$project$outputs_dir)
input_paths <- file.path(output_root, "xenium", "vz", "07_mapped", "rds", paste0(sample_ids, "_VZ_QC_Subclusters.rds"))
output_dir <- file.path(output_root, "xenium", "vz", "10c_immature_purkinje_qc_validation")
table_dir <- file.path(output_dir, "tables")
plot_dir <- file.path(output_dir, "plots")
output_paths <- file.path(c(rep(table_dir, 6L), rep(plot_dir, 4L)), c(
  "Xenium_VZ_ImmaturePurkinje_QC_BySample.csv",
  "Xenium_VZ_ImmaturePurkinje_Coexpression_BySample.csv",
  "Xenium_VZ_ImmaturePurkinje_Representation_BySample.csv",
  "Xenium_VZ_ImmaturePurkinje_GeneAvailability.csv",
  "Xenium_VZ_ImmaturePurkinje_Summary.csv",
  "Xenium_VZ_ImmaturePurkinje_QCValidation_Provenance.csv",
  "Xenium_VZ_ImmaturePurkinje_QC_Comparison.pdf",
  "Xenium_VZ_ImmaturePurkinje_Coexpression.pdf",
  "Xenium_VZ_ImmaturePurkinje_Representation.pdf",
  "Xenium_VZ_ImmaturePurkinje_QCValidation_Report.pdf"
))
if (dry_run) {
  ok <- compact_dry_run("VZ Immature Purkinje QC validation (paths only; no RDS loading)",
                        inputs = input_paths, outputs = output_paths,
                        checks = c(cairo = capabilities("cairo")))
  quit(save = "no", status = if (ok) 0L else 1L)
}
needed <- c("Seurat", "SeuratObject", "Matrix", "ggplot2", "Cairo")
if (!all(vapply(needed, requireNamespace, quietly = TRUE, FUN.VALUE = logical(1)))) {
  stop("The project renv environment requires: ", paste(needed, collapse = ", "))
}
if (any(!file.exists(input_paths))) stop("Missing mapped VZ RDS file(s):\n- ", paste(input_paths[!file.exists(input_paths)], collapse = "\n- "))
existing_outputs <- output_paths[file.exists(output_paths)]
if (length(existing_outputs) && !overwrite) stop("Refusing to overwrite Immature-Purkinje validation outputs:\n- ", paste(existing_outputs, collapse = "\n- "), "\nUse --overwrite only after review.")

layer <- function(object, assay, name) {
  available <- SeuratObject::Layers(object[[assay]])
  if (!name %in% available) stop("Assay ", assay, " lacks ", name, ". Available: ", paste(available, collapse = ", "))
  SeuratObject::LayerData(object[[assay]], layer = name)
}
finite_median <- function(x) { x <- x[is.finite(x)]; if (length(x)) stats::median(x) else NA_real_ }
finite_mean <- function(x) { x <- x[is.finite(x)]; if (length(x)) mean(x) else NA_real_ }
within_sample_summary <- function(values, groups, sample_id, pcw, metric) {
  target <- values[groups == target_group]
  other <- values[groups != target_group]
  data.frame(sample_id = sample_id, PCW = pcw, metric = metric,
             target_cells = length(target), other_purkinje_cells = length(other),
             target_median = finite_median(target), other_purkinje_median = finite_median(other),
             target_minus_other_median = finite_median(target) - finite_median(other),
             target_mean = finite_mean(target), other_purkinje_mean = finite_mean(other),
             target_minus_other_mean = finite_mean(target) - finite_mean(other), stringsAsFactors = FALSE)
}

qc_rows <- list(); coexpression_rows <- list(); representation_rows <- list(); availability_rows <- list()
for (i in seq_along(input_paths)) {
  sample_id <- sample_ids[[i]]
  message("Validating Immature Purkinje QC: ", sample_id, " (", i, "/", length(input_paths), ")")
  object <- readRDS(input_paths[[i]])
  required <- c("VZ_subcluster", "PCW", "nCount_Xenium", "nFeature_Xenium", "percent_control")
  missing <- setdiff(required, colnames(object[[]]))
  if (length(missing)) stop(sample_id, " lacks required metadata: ", paste(missing, collapse = ", "))
  if (!"Xenium" %in% SeuratObject::Assays(object)) stop(sample_id, " lacks Xenium assay.")
  cells <- colnames(object)
  labels <- as.character(object$VZ_subcluster)
  pc_cells <- cells[labels %in% pc_groups]
  pc_labels <- labels[match(pc_cells, cells)]
  if (!any(pc_labels == target_group)) stop(sample_id, " contains no ", target_group, ".")
  pcw_values <- unique(as.character(object$PCW[match(pc_cells, cells)]))
  pcw_values <- pcw_values[!is.na(pcw_values) & nzchar(pcw_values)]
  if (length(pcw_values) != 1L) stop(sample_id, " has non-unique/blank PCW metadata among Purkinje cells.")
  metadata <- object[[]]
  for (metric in c("nCount_Xenium", "nFeature_Xenium", "percent_control")) {
    values <- as.numeric(metadata[pc_cells, metric])
    if (any(!is.finite(values))) stop(sample_id, " has non-finite ", metric, " values among Purkinje cells.")
    qc_rows[[length(qc_rows) + 1L]] <- within_sample_summary(values, pc_labels, sample_id, pcw_values[[1]], metric)
  }
  if ("cell_area" %in% colnames(metadata)) {
    values <- as.numeric(metadata[pc_cells, "cell_area"])
    if (all(is.finite(values))) qc_rows[[length(qc_rows) + 1L]] <- within_sample_summary(values, pc_labels, sample_id, pcw_values[[1]], "cell_area")
  }
  normalized <- layer(object, "Xenium", "data")
  raw_counts <- layer(object, "Xenium", "counts")
  available_core <- intersect(core_genes, rownames(normalized))
  available_immature <- intersect(immature_genes, rownames(normalized))
  availability_rows[[i]] <- rbind(
    data.frame(sample_id = sample_id, program = "Purkinje core", gene = core_genes, assayed = core_genes %in% available_core, stringsAsFactors = FALSE),
    data.frame(sample_id = sample_id, program = "Immature neuronal", gene = immature_genes, assayed = immature_genes %in% available_immature, stringsAsFactors = FALSE)
  )
  if (!length(available_core) || !length(available_immature)) stop(sample_id, " lacks assayed core or immature-program genes.")
  core_detected <- Matrix::colSums(raw_counts[available_core, pc_cells, drop = FALSE] > 0)
  immature_detected <- Matrix::colSums(raw_counts[available_immature, pc_cells, drop = FALSE] > 0)
  core_score <- Matrix::colMeans(normalized[available_core, pc_cells, drop = FALSE])
  immature_score <- Matrix::colMeans(normalized[available_immature, pc_cells, drop = FALSE])
  # Broad program detection is intentionally transparent rather than a new QC
  # cutoff: at least half of available core genes and at least two immature genes.
  core_required <- max(1L, ceiling(length(available_core) / 2))
  immature_required <- min(2L, length(available_immature))
  for (group in pc_groups[pc_groups %in% pc_labels]) {
    selected <- pc_labels == group
    coexpression_rows[[length(coexpression_rows) + 1L]] <- data.frame(
      sample_id = sample_id, PCW = pcw_values[[1]], VZ_subcluster = group, cells = sum(selected),
      assayed_core_genes = length(available_core), assayed_immature_genes = length(available_immature),
      core_genes_required = core_required, immature_genes_required = immature_required,
      median_core_genes_detected = finite_median(core_detected[selected]),
      median_immature_genes_detected = finite_median(immature_detected[selected]),
      median_core_program_score = finite_median(core_score[selected]),
      median_immature_program_score = finite_median(immature_score[selected]),
      fraction_broad_core = mean(core_detected[selected] >= core_required),
      fraction_immature_program_detected = mean(immature_detected[selected] >= immature_required),
      fraction_core_and_immature_coexpressing = mean(core_detected[selected] >= core_required & immature_detected[selected] >= immature_required),
      stringsAsFactors = FALSE)
  }
  representation_rows[[i]] <- data.frame(sample_id = sample_id, PCW = pcw_values[[1]],
                                          immature_cells = sum(pc_labels == target_group), total_purkinje_cells = length(pc_cells),
                                          immature_fraction_of_purkinje = mean(pc_labels == target_group), stringsAsFactors = FALSE)
  rm(object, normalized, raw_counts); invisible(gc())
}

qc_table <- do.call(rbind, qc_rows)
coexpression_table <- do.call(rbind, coexpression_rows)
representation_table <- do.call(rbind, representation_rows)
availability_table <- do.call(rbind, availability_rows)
if (!nrow(qc_table) || !nrow(coexpression_table) || !nrow(representation_table)) stop("Immature-Purkinje validation produced no analyzable rows.")
summary_table <- rbind(
  do.call(rbind, lapply(split(qc_table, qc_table$metric), function(frame) data.frame(
    check = "Within-sample QC comparison", measure = frame$metric[[1]], samples = nrow(frame),
    median_target_minus_other = finite_median(frame$target_minus_other_median),
    positive_difference_samples = sum(frame$target_minus_other_median > 0, na.rm = TRUE), stringsAsFactors = FALSE))),
  data.frame(check = "Same-cell coexpression", measure = "Immature PCs with broad core and immature program", samples = sum(coexpression_table$VZ_subcluster == target_group),
             median_target_minus_other = finite_median(coexpression_table$fraction_core_and_immature_coexpressing[coexpression_table$VZ_subcluster == target_group]),
             positive_difference_samples = NA_integer_, stringsAsFactors = FALSE),
  data.frame(check = "Sample and age representation", measure = "Fraction of Purkinje cells labelled Immature", samples = nrow(representation_table),
             median_target_minus_other = finite_median(representation_table$immature_fraction_of_purkinje), positive_difference_samples = NA_integer_, stringsAsFactors = FALSE)
)

qc_plot <- ggplot2::ggplot(qc_table, ggplot2::aes(metric, target_minus_other_median, colour = metric)) +
  ggplot2::geom_hline(yintercept = 0, linetype = 2) + ggplot2::geom_boxplot(outlier.shape = NA, alpha = 0.20) +
  ggplot2::geom_jitter(width = 0.12, alpha = 0.70) + ggplot2::scale_colour_brewer(palette = "Dark2", guide = "none") +
  ggplot2::labs(title = "Immature versus other Purkinje cells: within-sample QC", subtitle = "Positive values indicate a higher Immature-PC median within that sample; this is descriptive, not a new filtering rule.", x = NULL, y = "Immature minus other-PC median") +
  ggplot2::theme_classic(base_size = 12) + ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 25, hjust = 1))
coexpression_plot_frame <- coexpression_table[coexpression_table$VZ_subcluster == target_group, , drop = FALSE]
coexpression_plot_frame$PCW_numeric <- suppressWarnings(as.numeric(sub("^PCW", "", coexpression_plot_frame$PCW, ignore.case = TRUE)))
if (any(!is.finite(coexpression_plot_frame$PCW_numeric))) stop("Cannot plot same-cell coexpression: non-numeric PCW values.")
coexpression_plot <- ggplot2::ggplot(coexpression_plot_frame, ggplot2::aes(PCW_numeric, fraction_core_and_immature_coexpressing, size = cells, colour = median_core_program_score)) +
  ggplot2::geom_point(alpha = 0.85) + ggplot2::geom_text(ggplot2::aes(label = sample_id), size = 2.4, vjust = -0.8, check_overlap = TRUE) +
  ggplot2::scale_colour_viridis_c(name = "Median core-PC\nprogram score") + ggplot2::scale_y_continuous(labels = scales::percent, limits = c(0, 1)) +
  ggplot2::scale_x_continuous(breaks = sort(unique(coexpression_plot_frame$PCW_numeric)), labels = paste0("PCW", sort(unique(coexpression_plot_frame$PCW_numeric)))) +
  ggplot2::labs(title = "Same-cell core-PC and immature-program coexpression", subtitle = "Each point is one sample; a cell must detect at least half of assayed core genes and at least two immature-program genes.", x = NULL, y = "Immature PCs meeting both criteria", size = "Cells") +
  ggplot2::theme_classic(base_size = 12)
representation_table$PCW_numeric <- suppressWarnings(as.numeric(sub("^PCW", "", representation_table$PCW, ignore.case = TRUE)))
if (any(!is.finite(representation_table$PCW_numeric))) stop("Cannot plot Immature-Purkinje representation: non-numeric PCW values.")
representation_plot <- ggplot2::ggplot(representation_table, ggplot2::aes(PCW_numeric, immature_fraction_of_purkinje, size = total_purkinje_cells)) +
  ggplot2::geom_point(colour = vz_palette[[target_group]], alpha = 0.8) + ggplot2::geom_smooth(method = "loess", se = FALSE, colour = "grey25", linewidth = 0.7) +
  ggplot2::scale_x_continuous(breaks = sort(unique(representation_table$PCW_numeric)), labels = paste0("PCW", sort(unique(representation_table$PCW_numeric)))) +
  ggplot2::scale_y_continuous(labels = scales::percent) + ggplot2::labs(title = "Immature Purkinje representation by sample age", subtitle = "Each point is one sample; denominator is mapped Purkinje cells in that sample.", x = NULL, y = "Immature fraction of Purkinje cells", size = "Total PCs") +
  ggplot2::theme_classic(base_size = 12)

dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)
ggplot2::ggsave(output_paths[[7]], qc_plot, device = grDevices::cairo_pdf, width = 11, height = 6, limitsize = FALSE)
ggplot2::ggsave(output_paths[[8]], coexpression_plot, device = grDevices::cairo_pdf, width = 10, height = 7, limitsize = FALSE)
ggplot2::ggsave(output_paths[[9]], representation_plot, device = grDevices::cairo_pdf, width = 10, height = 6, limitsize = FALSE)
grDevices::cairo_pdf(output_paths[[10]], width = 11, height = 8.5, onefile = TRUE)
print(qc_plot); print(coexpression_plot); print(representation_plot)
grDevices::dev.off()
write.csv(qc_table, output_paths[[1]], row.names = FALSE)
write.csv(coexpression_table, output_paths[[2]], row.names = FALSE)
write.csv(representation_table, output_paths[[3]], row.names = FALSE)
write.csv(availability_table, output_paths[[4]], row.names = FALSE)
write.csv(summary_table, output_paths[[5]], row.names = FALSE)
write.csv(data.frame(created_at_utc = format(Sys.time(), tz = "UTC", usetz = TRUE), samples = length(sample_ids), input_rds_pattern = file.path(output_root, "xenium", "vz", "07_mapped", "rds", "*_VZ_QC_Subclusters.rds"), label_column = "VZ_subcluster", target_group = target_group, qc_metrics = "nCount_Xenium;nFeature_Xenium;percent_control;cell_area_if_available", core_program = paste(core_genes, collapse = ";"), immature_program = paste(immature_genes, collapse = ";"), broad_core_rule = "at least half of assayed core genes detected", immature_program_rule = "at least two assayed immature-program genes detected", purpose = "Read-only QC, same-cell coexpression, and sample/age representation checks; no new QC cutoff or relabeling.", stringsAsFactors = FALSE), output_paths[[6]], row.names = FALSE)
if (any(is.na(file.info(output_paths)$size) | file.info(output_paths)$size <= 0L)) stop("Incomplete Immature-Purkinje validation output set.")
message("Completed Immature Purkinje QC validation: ", output_dir)
