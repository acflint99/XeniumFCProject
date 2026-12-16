#!/usr/bin/env Rscript
# Read-only Purkinje identity guardrails. No labels, RDS files, or data change.
rm(list = ls())
options(bitmapType = "cairo")
suppressPackageStartupMessages(library(here))
source(here("scripts", "R", "config.R"))
source(here("scripts", "color_palette.R"))
pc_groups <- vz_dotplot_group_identities[["Purkinje"]]
program_sets <- list(
  "Purkinje core" = c("RORA", "PCP4", "CA8", "CALB1", "ITPR1", "SKOR2", "DAB1", "FOXP2"),
  "RL / granule-lineage contrast" = c("LMX1A", "WLS", "ATOH1", "SFRP1", "CXCR4", "MYCN", "PAX6", "EOMES", "OTX2", "RSPO3", "CBLN1", "ZIC2"),
  "Immature neuronal contrast" = c("DCX", "STMN2", "TUBB2B", "TUBA1A", "GAP43", "ELAVL3", "NEUROD1", "NHLH1", "TUBB3", "RELN")
)
# These are developmental/noncanonical markers that warrant an explicit
# same-cell identity check when they appear in a Purkinje subcluster. This is
# evidence for coexpression, not a relabeling rule.
confirmation_markers <- c("RELN", "CBLN1", "ZIC2", "PAX6", "NEUROD1", "ZIC4", "DCX", "STMN2", "TUBB2B")
args <- commandArgs(trailingOnly = TRUE)
valid_options <- c("--dry-run", "--overwrite")
if (any(!args %in% valid_options) || all(valid_options %in% args)) stop("Usage: Rscript scripts/xenium_vz_10b_purkinje_identity_guardrails.R [--dry-run|--overwrite]")
dry_run <- "--dry-run" %in% args
overwrite <- "--overwrite" %in% args
config <- load_pipeline_config()
sample_ids <- as.character(load_sample_manifest(config)$sample_id)
output_root <- here(config$project$outputs_dir)
input_paths <- file.path(output_root, "xenium", "vz", "07_mapped", "rds", paste0(sample_ids, "_VZ_QC_Subclusters.rds"))
output_dir <- file.path(output_root, "xenium", "vz", "10b_purkinje_identity_guardrails")
table_dir <- file.path(output_dir, "tables")
plot_dir <- file.path(output_dir, "plots")
output_paths <- c(
  gene_availability = file.path(table_dir, "Xenium_VZ_Purkinje_IdentityGuardrail_GeneAvailability.csv"),
  gene_evidence = file.path(table_dir, "Xenium_VZ_Purkinje_IdentityGuardrail_GeneEvidence.csv"),
  program_summary = file.path(table_dir, "Xenium_VZ_Purkinje_IdentityGuardrail_ProgramSummary.csv"),
  spatial_neighbor_context = file.path(table_dir, "Xenium_VZ_Purkinje_IdentityGuardrail_SpatialNeighborContext.csv"),
  summary = file.path(table_dir, "Xenium_VZ_Purkinje_IdentityGuardrail_Summary.csv"),
  core_coexpression = file.path(table_dir, "Xenium_VZ_Purkinje_IdentityGuardrail_CoreCoexpression.csv"),
  core_coexpression_summary = file.path(table_dir, "Xenium_VZ_Purkinje_IdentityGuardrail_CoreCoexpressionSummary.csv"),
  provenance = file.path(table_dir, "Xenium_VZ_Purkinje_IdentityGuardrail_Provenance.csv"),
  program_dotplot_pdf = file.path(plot_dir, "Xenium_VZ_Purkinje_IdentityGuardrail_ProgramDotPlot.pdf"),
  program_dotplot_tif = file.path(plot_dir, "Xenium_VZ_Purkinje_IdentityGuardrail_ProgramDotPlot.tif"),
  core_coexpression_dotplot_pdf = file.path(plot_dir, "Xenium_VZ_Purkinje_IdentityGuardrail_CoreCoexpressionDotPlot.pdf"),
  core_coexpression_dotplot_tif = file.path(plot_dir, "Xenium_VZ_Purkinje_IdentityGuardrail_CoreCoexpressionDotPlot.tif"),
  report = file.path(plot_dir, "Xenium_VZ_Purkinje_IdentityGuardrail_Report.pdf")
)
if (dry_run) { ok <- compact_dry_run("VZ Purkinje identity guardrails (paths only; no RDS loading)", inputs = input_paths, outputs = output_paths, checks = c(RANN = requireNamespace("RANN", quietly = TRUE), cairo = capabilities("cairo"))); quit(save = "no", status = if (ok) 0L else 1L) }
needed <- c("Seurat", "SeuratObject", "Matrix", "ggplot2", "RANN", "Cairo")
if (!all(vapply(needed, requireNamespace, quietly = TRUE, FUN.VALUE = logical(1)))) stop("The project renv environment requires: ", paste(needed, collapse = ", "))
if (any(!file.exists(input_paths))) stop("Missing mapped VZ RDS file(s):\n- ", paste(input_paths[!file.exists(input_paths)], collapse = "\n- "))
existing_outputs <- output_paths[file.exists(output_paths)]
if (length(existing_outputs) && !overwrite) stop("Refusing to overwrite Purkinje identity-guardrail outputs:\n- ", paste(existing_outputs, collapse = "\n- "), "\nUse --overwrite only after review.")
layer <- function(object, assay, name) { available <- SeuratObject::Layers(object[[assay]]); if (!name %in% available) stop("Assay ", assay, " lacks ", name, ". Available: ", paste(available, collapse = ", ")); SeuratObject::LayerData(object[[assay]], layer = name) }
median_or_na <- function(values) { values <- values[is.finite(values)]; if (length(values)) stats::median(values) else NA_real_ }
coordinates_for <- function(object) { xy <- tryCatch(Seurat::GetTissueCoordinates(object, type = "Xenium"), error = function(error) NULL); if (is.null(xy) || !all(c("cell", "x", "y") %in% names(xy)) || anyDuplicated(xy$cell)) return(NULL); xy <- xy[, c("cell", "x", "y"), drop = FALSE]; if (any(!is.finite(as.matrix(xy[, c("x", "y")]))) ) return(NULL); rownames(xy) <- as.character(xy$cell); xy }
availability <- list()
gene_evidence <- list()
program_summary <- list()
neighbor_context <- list()
core_coexpression <- list()
rl_labels <- unlist(config$regional_subsets$rl_broad_labels, use.names = FALSE)
for (i in seq_along(input_paths)) {
  sample_id <- sample_ids[[i]]
  message("Checking Purkinje identity guardrails: ", sample_id, " (", i, "/", length(input_paths), ")")
  object <- readRDS(input_paths[[i]])
  required <- c("VZ_subcluster", "consensus_label", "PCW")
  missing <- setdiff(required, colnames(object[[]]))
  if (length(missing)) stop(sample_id, " lacks metadata: ", paste(missing, collapse = ", "))
  if (!"Xenium" %in% SeuratObject::Assays(object)) stop(sample_id, " lacks Xenium assay.")
  all_cells <- colnames(object)
  labels <- as.character(object$VZ_subcluster)
  assert_current_vz_purkinje_labels(labels)
  pc_cells <- all_cells[labels %in% pc_groups]
  if (!length(pc_cells)) stop(sample_id, " contains no approved Purkinje cells.")
  pcw <- unique(as.character(object$PCW[match(pc_cells, all_cells)]))
  pcw <- pcw[!is.na(pcw) & nzchar(pcw)]
  if (length(pcw) != 1L) stop(sample_id, " has non-unique/blank PCW metadata among Purkinje cells.")
  observed_groups <- pc_groups[pc_groups %in% labels]
  normalized <- layer(object, "Xenium", "data")
  raw_counts <- layer(object, "Xenium", "counts")
  genes_available <- rownames(normalized)
  availability[[i]] <- data.frame(sample_id = sample_id, program = rep(names(program_sets), lengths(program_sets)), gene = unlist(program_sets, use.names = FALSE), assayed = unlist(program_sets, use.names = FALSE) %in% genes_available, stringsAsFactors = FALSE)
  rl_cells <- all_cells[as.character(object$consensus_label) %in% rl_labels]
  pc_label_by_cell <- stats::setNames(labels[match(pc_cells, all_cells)], pc_cells)
  core_genes <- intersect(program_sets[["Purkinje core"]], genes_available)
  if (!length(core_genes)) stop(sample_id, " lacks every configured core Purkinje gene needed for confirmation.")
  core_positive_min_genes <- min(2L, length(core_genes))
  core_detection_count <- Matrix::colSums(raw_counts[core_genes, pc_cells, drop = FALSE] > 0)
  core_score <- Matrix::colMeans(normalized[core_genes, pc_cells, drop = FALSE])
  names(core_detection_count) <- names(core_score) <- pc_cells
  for (program in names(program_sets)) {
    genes <- intersect(program_sets[[program]], genes_available)
    if (!length(genes)) next
    pc_score <- Matrix::colMeans(normalized[genes, pc_cells, drop = FALSE])
    pc_detection <- Matrix::colMeans(raw_counts[genes, pc_cells, drop = FALSE] > 0)
    names(pc_score) <- names(pc_detection) <- pc_cells
    rl_score <- if (length(rl_cells)) Matrix::colMeans(normalized[genes, rl_cells, drop = FALSE]) else numeric()
    for (group in observed_groups) {
      target_cells <- pc_cells[pc_label_by_cell == group]
      other_pc_cells <- setdiff(pc_cells, target_cells)
      program_summary[[length(program_summary) + 1L]] <- data.frame(sample_id = sample_id, PCW = pcw[[1]], VZ_subcluster = group, program = program, cells = length(target_cells), assayed_genes = length(genes), median_cell_program_score = median_or_na(pc_score[target_cells]), mean_cell_program_score = mean(pc_score[target_cells]), median_cell_detection_fraction = median_or_na(pc_detection[target_cells]), mean_cell_detection_fraction = mean(pc_detection[target_cells]), other_purkinje_mean_program_score = if (length(other_pc_cells)) mean(pc_score[other_pc_cells]) else NA_real_, rl_lineage_mean_program_score = if (length(rl_score)) mean(rl_score) else NA_real_, stringsAsFactors = FALSE)
      target_mean <- Matrix::rowMeans(normalized[genes, target_cells, drop = FALSE])
      target_detection <- Matrix::rowMeans(raw_counts[genes, target_cells, drop = FALSE] > 0)
      other_mean <- if (length(other_pc_cells)) Matrix::rowMeans(normalized[genes, other_pc_cells, drop = FALSE]) else rep(NA_real_, length(genes))
      rl_mean <- if (length(rl_cells)) Matrix::rowMeans(normalized[genes, rl_cells, drop = FALSE]) else rep(NA_real_, length(genes))
      gene_evidence[[length(gene_evidence) + 1L]] <- data.frame(sample_id = sample_id, PCW = pcw[[1]], VZ_subcluster = group, program = program, gene = genes, target_cells = length(target_cells), other_purkinje_cells = length(other_pc_cells), rl_lineage_cells = length(rl_cells), target_mean_normalized_expression = as.numeric(target_mean), target_minus_other_purkinje = as.numeric(target_mean - other_mean), target_minus_rl_lineage = as.numeric(target_mean - rl_mean), target_detection_fraction = as.numeric(target_detection), stringsAsFactors = FALSE)
    }
  }
  for (gene in intersect(confirmation_markers, genes_available)) {
    for (group in observed_groups) {
      target_cells <- pc_cells[pc_label_by_cell == group]
      marker_positive <- as.numeric(raw_counts[gene, target_cells, drop = TRUE] > 0)
      core_positive <- core_detection_count[target_cells] >= core_positive_min_genes
      marker_positive_count <- sum(marker_positive > 0)
      marker_negative_count <- sum(marker_positive == 0)
      core_in_marker_positive <- if (marker_positive_count) mean(core_positive[marker_positive > 0]) else NA_real_
      core_in_marker_negative <- if (marker_negative_count) mean(core_positive[marker_positive == 0]) else NA_real_
      score_in_marker_positive <- if (marker_positive_count) mean(core_score[target_cells][marker_positive > 0]) else NA_real_
      score_in_marker_negative <- if (marker_negative_count) mean(core_score[target_cells][marker_positive == 0]) else NA_real_
      core_coexpression[[length(core_coexpression) + 1L]] <- data.frame(sample_id = sample_id, PCW = pcw[[1]], VZ_subcluster = group, marker_gene = gene, target_cells = length(target_cells), core_genes_assayed = length(core_genes), minimum_detected_core_genes = core_positive_min_genes, marker_positive_cells = marker_positive_count, marker_negative_cells = marker_negative_count, marker_detection_fraction = mean(marker_positive > 0), core_retaining_fraction_marker_positive = core_in_marker_positive, core_retaining_fraction_marker_negative = core_in_marker_negative, core_retaining_fraction_difference = core_in_marker_positive - core_in_marker_negative, mean_core_score_marker_positive = score_in_marker_positive, mean_core_score_marker_negative = score_in_marker_negative, mean_core_score_difference = score_in_marker_positive - score_in_marker_negative, stringsAsFactors = FALSE)
    }
  }
  xy <- coordinates_for(object)
  context_rows <- data.frame(sample_id = sample_id, PCW = pcw[[1]], VZ_subcluster = observed_groups, cells = as.integer(table(factor(pc_label_by_cell, levels = observed_groups))), stringsAsFactors = FALSE)
  if (is.null(xy) || nrow(xy) < 2L) {
    context_rows$spatial_coordinates_available <- FALSE
    context_rows$k_neighbors <- NA_integer_
    context_rows$mean_rl_lineage_neighbor_fraction <- NA_real_
    context_rows$whole_section_rl_lineage_fraction <- NA_real_
    context_rows$excess_rl_lineage_neighbor_fraction <- NA_real_
  } else {
    coordinate_cells <- intersect(all_cells, rownames(xy))
    xy <- xy[coordinate_cells, c("x", "y"), drop = FALSE]
    consensus <- as.character(object$consensus_label[match(coordinate_cells, all_cells)])
    pc_coordinate_index <- which(coordinate_cells %in% pc_cells)
    k <- min(20L, nrow(xy) - 1L)
    if (!length(pc_coordinate_index) || k < 1L) stop(sample_id, " lacks sufficient spatial coordinates for neighborhood context.")
    nn <- RANN::nn2(as.matrix(xy), query = as.matrix(xy), k = k + 1L)$nn.idx
    local_rl_fraction <- vapply(pc_coordinate_index, function(row) { neighbors <- nn[row, ]; neighbors <- neighbors[neighbors != row][seq_len(k)]; mean(consensus[neighbors] %in% rl_labels) }, numeric(1))
    coordinate_pc_labels <- pc_label_by_cell[coordinate_cells[pc_coordinate_index]]
    context_rows$spatial_coordinates_available <- TRUE
    context_rows$k_neighbors <- k
    context_rows$mean_rl_lineage_neighbor_fraction <- vapply(observed_groups, function(group) median_or_na(local_rl_fraction[coordinate_pc_labels == group]), numeric(1))
    context_rows$whole_section_rl_lineage_fraction <- mean(consensus %in% rl_labels)
    context_rows$excess_rl_lineage_neighbor_fraction <- context_rows$mean_rl_lineage_neighbor_fraction - context_rows$whole_section_rl_lineage_fraction
  }
  neighbor_context[[length(neighbor_context) + 1L]] <- context_rows
  rm(object, normalized, raw_counts)
  invisible(gc())
}
availability <- do.call(rbind, availability)
gene_evidence <- do.call(rbind, gene_evidence)
program_summary <- do.call(rbind, program_summary)
neighbor_context <- do.call(rbind, neighbor_context)
core_coexpression <- do.call(rbind, core_coexpression)
if (!nrow(program_summary)) stop("No Purkinje identity-guardrail program summaries were generated.")
if (!nrow(core_coexpression)) stop("None of the configured developmental confirmation markers is assayed.")
summary_table <- do.call(rbind, lapply(split(program_summary, interaction(program_summary$VZ_subcluster, program_summary$program, drop = TRUE)), function(frame) data.frame(VZ_subcluster = frame$VZ_subcluster[[1]], program = frame$program[[1]], samples_tested = length(unique(frame$sample_id)), median_sample_program_score = median_or_na(frame$median_cell_program_score), median_sample_detection_fraction = median_or_na(frame$median_cell_detection_fraction), median_target_minus_other_purkinje = median_or_na(frame$mean_cell_program_score - frame$other_purkinje_mean_program_score), median_target_minus_rl_lineage = median_or_na(frame$mean_cell_program_score - frame$rl_lineage_mean_program_score), stringsAsFactors = FALSE)))
summary_table <- summary_table[order(match(summary_table$VZ_subcluster, pc_groups), match(summary_table$program, names(program_sets))), , drop = FALSE]
core_coexpression_summary <- do.call(rbind, lapply(split(core_coexpression, interaction(core_coexpression$VZ_subcluster, core_coexpression$marker_gene, drop = TRUE)), function(frame) data.frame(VZ_subcluster = frame$VZ_subcluster[[1]], marker_gene = frame$marker_gene[[1]], samples_tested = length(unique(frame$sample_id)), samples_with_marker_positive_cells = sum(frame$marker_positive_cells > 0), median_marker_detection_fraction = median_or_na(frame$marker_detection_fraction), median_core_retaining_fraction_marker_positive = median_or_na(frame$core_retaining_fraction_marker_positive), median_core_retaining_fraction_difference = median_or_na(frame$core_retaining_fraction_difference), median_mean_core_score_difference = median_or_na(frame$mean_core_score_difference), stringsAsFactors = FALSE)))
core_coexpression_summary <- core_coexpression_summary[order(match(core_coexpression_summary$VZ_subcluster, pc_groups), match(core_coexpression_summary$marker_gene, confirmation_markers)), , drop = FALSE]
plot_frame <- summary_table
plot_frame$VZ_subcluster <- factor(plot_frame$VZ_subcluster, levels = rev(pc_groups))
plot_frame$program <- factor(plot_frame$program, levels = names(program_sets))
program_plot <- ggplot2::ggplot(plot_frame, ggplot2::aes(program, VZ_subcluster)) + ggplot2::geom_point(ggplot2::aes(size = median_sample_detection_fraction, colour = median_target_minus_other_purkinje)) + ggplot2::scale_size_continuous(name = "Median per-sample\ndetection fraction", range = c(1, 8), limits = c(0, 1), labels = scales::percent) + ggplot2::scale_colour_gradient2(low = "#6A3D9A", mid = "grey90", high = "#1B9E77", midpoint = 0, name = "Target minus other PCs\n(normalized expression)") + ggplot2::labs(title = "Purkinje identity guardrails", subtitle = "Core-Purkinje retention and cross-lineage programs; descriptive, sample-aware evidence.", x = NULL, y = NULL) + ggplot2::theme_classic(base_size = 12) + ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 25, hjust = 1), legend.position = "top")
coexpression_plot_frame <- core_coexpression_summary
coexpression_plot_frame$VZ_subcluster <- factor(coexpression_plot_frame$VZ_subcluster, levels = rev(pc_groups))
coexpression_plot_frame$marker_gene <- factor(coexpression_plot_frame$marker_gene, levels = confirmation_markers)
core_coexpression_plot <- ggplot2::ggplot(coexpression_plot_frame, ggplot2::aes(marker_gene, VZ_subcluster)) + ggplot2::geom_point(ggplot2::aes(size = median_core_retaining_fraction_marker_positive, colour = median_mean_core_score_difference)) + ggplot2::scale_size_continuous(name = "Median core-retaining fraction\namong marker-positive PCs", range = c(1, 8), limits = c(0, 1), labels = scales::percent) + ggplot2::scale_colour_gradient2(low = "#6A3D9A", mid = "grey90", high = "#1B9E77", midpoint = 0, name = "Marker-positive minus\nmarker-negative core score") + ggplot2::labs(title = "Same-cell core-Purkinje confirmation", subtitle = "A core-retaining cell has at least two detected core Purkinje genes; comparisons are within sample and subcluster.", x = "Developmental / noncanonical marker", y = NULL) + ggplot2::theme_classic(base_size = 12) + ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 25, hjust = 1), legend.position = "top")
neighbor_plot <- ggplot2::ggplot(neighbor_context[neighbor_context$spatial_coordinates_available, , drop = FALSE], ggplot2::aes(VZ_subcluster, excess_rl_lineage_neighbor_fraction, colour = VZ_subcluster)) + ggplot2::geom_hline(yintercept = 0, linetype = 2) + ggplot2::geom_boxplot(outlier.shape = NA, alpha = 0.20) + ggplot2::geom_jitter(width = 0.12, alpha = 0.70) + ggplot2::scale_colour_manual(values = vz_palette[pc_groups], guide = "none") + ggplot2::labs(title = "Local RL/granule-lineage neighborhood context", subtitle = "Above zero: more RL/granule-lineage neighbors than the whole-section composition.", x = NULL, y = "Excess RL-lineage neighbor fraction") + ggplot2::theme_classic(base_size = 12) + ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 30, hjust = 1))
dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)
ggplot2::ggsave(output_paths[["program_dotplot_pdf"]], program_plot, device = grDevices::cairo_pdf, width = 12, height = 5, limitsize = FALSE)
Cairo::CairoTIFF(output_paths[["program_dotplot_tif"]], width = 12, height = 5, units = "in", res = 600); print(program_plot); grDevices::dev.off()
ggplot2::ggsave(output_paths[["core_coexpression_dotplot_pdf"]], core_coexpression_plot, device = grDevices::cairo_pdf, width = 14, height = 5, limitsize = FALSE)
Cairo::CairoTIFF(output_paths[["core_coexpression_dotplot_tif"]], width = 14, height = 5, units = "in", res = 600); print(core_coexpression_plot); grDevices::dev.off()
grDevices::cairo_pdf(output_paths[["report"]], width = 14, height = 9, onefile = TRUE)
print(program_plot)
if (any(neighbor_context$spatial_coordinates_available)) print(neighbor_plot)
print(core_coexpression_plot)
grDevices::dev.off()
write.csv(availability, output_paths[["gene_availability"]], row.names = FALSE)
write.csv(gene_evidence, output_paths[["gene_evidence"]], row.names = FALSE)
write.csv(program_summary, output_paths[["program_summary"]], row.names = FALSE)
write.csv(neighbor_context, output_paths[["spatial_neighbor_context"]], row.names = FALSE)
write.csv(summary_table, output_paths[["summary"]], row.names = FALSE)
write.csv(core_coexpression, output_paths[["core_coexpression"]], row.names = FALSE)
write.csv(core_coexpression_summary, output_paths[["core_coexpression_summary"]], row.names = FALSE)
write.csv(data.frame(created_at_utc = format(Sys.time(), tz = "UTC", usetz = TRUE), samples = length(sample_ids), input_rds_pattern = file.path(output_root, "xenium", "vz", "07_mapped", "rds", "*_VZ_QC_Subclusters.rds"), label_column = "VZ_subcluster", reference_label_column = "consensus_label", assay = "Xenium", expression_layer = "data", detection_layer = "counts", core_purkinje_genes = paste(program_sets[["Purkinje core"]], collapse = ";"), confirmation_markers = paste(confirmation_markers, collapse = ";"), core_confirmation_rule = "At least two detected core Purkinje genes, or all assayed core genes when fewer than two are assayed.", spatial_neighbor_k = 20L, purpose = "Read-only evidence checks; not relabeling or contamination adjudication.", stringsAsFactors = FALSE), output_paths[["provenance"]], row.names = FALSE)
if (any(is.na(file.info(output_paths)$size) | file.info(output_paths)$size <= 0L)) stop("Incomplete Purkinje identity-guardrail output set.")
message("Completed Purkinje identity guardrails: ", output_dir)
