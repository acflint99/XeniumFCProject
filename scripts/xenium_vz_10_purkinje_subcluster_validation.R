#!/usr/bin/env Rscript
# Stage-10: sample-aware validation of the approved Purkinje subclusters.
# Reads each mapped VZ sample independently and never modifies an RDS, labels,
# clustering, normalization, or spatial coordinates.
rm(list = ls())
options(bitmapType = "cairo")

suppressPackageStartupMessages(library(here))
source(here("scripts", "R", "config.R"))
source(here("scripts", "color_palette.R"))

pc_groups <- intersect(vz_subcluster_order, vz_dotplot_group_identities[["Purkinje"]])
# The expanded panel combines the existing production panel with conserved PC
# identity and developmental-patterning candidates from developmental atlases.
# Availability is evaluated sample-by-sample; absent panel genes are recorded,
# never imputed, and never used as evidence against a subcluster.
marker_sets <- list(
  "Purkinje core" = c("RORA", "PCP4", "CA8", "CALB1", "ITPR1", "SKOR2", "DAB1", "FOXP2"),
  "Published Purkinje patterning / local candidates" = c("PTGER3", "FOXP1", "FOXP4", "EBF1", "EBF2", "EN1", "NDNF", "TRPC3", "TMEFF2", "ETV1", "RORB"),
  "Differentiation / connectivity" = c("PCDH10", "EPHA4", "AJAP1", "NXPH4", "NELL1", "VSTM2L", "CNTNAP4", "KCNC3", "NEFL", "BCL11A", "NPTX2", "RFTN1"),
  "Immature neuronal state" = c("DCX", "STMN2", "TUBB2B", "STMN1", "NREP"),
  "Additional post-QC candidates" = c("POSTN", "MAB21L2", "KITLG", "COL4A2", "CDH13", "PRMT8", "SCG2"),
  "Cluster 22 differential markers; UBC overlap" = c("CBLN1", "RELN", "ZIC2"),
  "Cycling state" = c("TOP2A", "CENPF", "TPX2", "CCNB1")
)
# Three non-repeated display genes per group, prioritizing published PC or
# developmental-state evidence and then sample-consistent local enrichment.
# Display assignment does not imply exclusive expression or a one-to-one match
# to a published subtype. DCX/STMN2 and cycling genes are not PC-specific.
canonical_candidates <- list(
  "Immature Purkinjes" = c("DCX", "STMN2", "NREP"),
  "Purkinjes 1" = c("ITPR1", "FOXP4", "FOXP1"),
  "Purkinjes 2" = c("EBF1", "EPHA4", "PCDH10"),
  "Purkinjes 3" = c("ETV1", "TRPC3", "NELL1"),
  # Strongest depth-matched cluster-22 signals in the final label review.
  # These overlap UBC expression and do not establish Purkinje specificity.
  "Purkinjes 4" = c("CBLN1", "RELN", "ZIC2"),
  "Maturing Purkinjes" = c("CALB1", "EBF2", "VSTM2L"),
  "Cycling Purkinjes" = c("TOP2A", "CENPF", "TPX2")
)
stopifnot(identical(pc_groups, names(canonical_candidates)), all(lengths(canonical_candidates) == 3L))
candidate_evidence <- c(
  DCX = "published_neuronal_state", STMN2 = "published_neuronal_state", NREP = "local_candidate",
  ITPR1 = "published_PC", FOXP4 = "published_PC_patterning", FOXP1 = "published_PC_patterning",
  EBF1 = "published_PC_patterning", EPHA4 = "published_PC_patterning", PCDH10 = "published_PC_patterning",
  ETV1 = "published_PC_patterning", TRPC3 = "published_PC_maturation", NELL1 = "local_candidate",
  CBLN1 = "local_cluster22_UBC_overlap", RELN = "local_cluster22_UBC_overlap",
  ZIC2 = "local_cluster22_UBC_overlap",
  CALB1 = "published_PC_maturation", EBF2 = "published_PC_patterning", VSTM2L = "local_candidate",
  TOP2A = "published_cell_cycle", CENPF = "published_cell_cycle", TPX2 = "published_cell_cycle"
)
marker_genes <- unique(unlist(marker_sets, use.names = FALSE))
canonical_genes <- unique(unlist(canonical_candidates, use.names = FALSE))
canonical_gene_order <- unlist(canonical_candidates, use.names = FALSE)
canonical_gene_groups <- rep(names(canonical_candidates), lengths(canonical_candidates))
names(canonical_gene_groups) <- canonical_gene_order
# The expanded review panel keeps every marker, but orders them as core identity
# followed by the published panel, then local candidates.
expanded_gene_order <- unique(c(marker_sets[["Purkinje core"]], canonical_gene_order, marker_genes))
if (!all(canonical_genes %in% marker_genes) || anyDuplicated(canonical_gene_order)) {
  stop("Candidate markers must be unique and included in the expanded Purkinje panel.")
}
if (!setequal(names(candidate_evidence), canonical_gene_order)) stop("Candidate evidence must cover each display gene exactly once.")

args <- commandArgs(trailingOnly = TRUE)
valid_options <- c("--dry-run", "--overwrite")
if (any(!args %in% valid_options) || all(valid_options %in% args)) {
  stop("Usage: Rscript scripts/xenium_vz_10_purkinje_subcluster_validation.R [--dry-run|--overwrite]")
}
dry_run <- "--dry-run" %in% args
overwrite <- "--overwrite" %in% args

config <- load_pipeline_config()
samples <- load_sample_manifest(config)
sample_ids <- as.character(samples$sample_id)
output_root <- here(config$project$outputs_dir)
input_paths <- file.path(output_root, "xenium", "vz", "07_mapped", "rds", paste0(sample_ids, "_VZ_QC_Subclusters.rds"))
output_dir <- file.path(output_root, "xenium", "vz", "10_purkinje_subcluster_validation")
table_dir <- file.path(output_dir, "tables")
plot_dir <- file.path(output_dir, "plots")
output_paths <- file.path(c(table_dir, table_dir, table_dir, table_dir, table_dir, table_dir, table_dir, table_dir, plot_dir, plot_dir, plot_dir, plot_dir, plot_dir), c(
  "Xenium_VZ_Purkinje_ExpandedMarker_Availability.csv",
  "Xenium_VZ_Purkinje_SampleClusterCounts.csv",
  "Xenium_VZ_Purkinje_SampleMarkerEnrichment.csv",
  "Xenium_VZ_Purkinje_MarkerConsistency.csv",
  "Xenium_VZ_Purkinje_SpatialHomophily.csv",
  "Xenium_VZ_Purkinje_SubclusterValidationSummary.csv",
  "Xenium_VZ_Purkinje_CanonicalCandidate_Validation.csv",
  "Xenium_VZ_Purkinje_SubclusterValidation_Provenance.csv",
  "Xenium_VZ_Purkinje_ExpandedMarker_DotPlot.pdf",
  "Xenium_VZ_Purkinje_ExpandedMarker_DotPlot.tif",
  "Xenium_VZ_Purkinje_CanonicalCandidate_DotPlot.pdf",
  "Xenium_VZ_Purkinje_CanonicalCandidate_DotPlot.tif",
  "Xenium_VZ_Purkinje_SubclusterValidation_Report.pdf"
))
output_paths <- c(output_paths, file.path(plot_dir, "Xenium_VZ_Purkinje_SampleConsistency_DotPlot.pdf"))
if (dry_run) {
  ok <- compact_dry_run("VZ Purkinje subcluster validation (paths only; no RDS loading)",
                        inputs = input_paths, outputs = output_paths,
                        checks = c(RANN = requireNamespace("RANN", quietly = TRUE), cairo = capabilities("cairo")))
  quit(save = "no", status = if (ok) 0L else 1L)
}
if (!requireNamespace("Seurat", quietly = TRUE) || !requireNamespace("SeuratObject", quietly = TRUE) ||
    !requireNamespace("Matrix", quietly = TRUE) || !requireNamespace("ggplot2", quietly = TRUE) ||
    !requireNamespace("RANN", quietly = TRUE) || !requireNamespace("Cairo", quietly = TRUE)) {
  stop("The project renv environment requires Seurat, SeuratObject, Matrix, ggplot2, RANN, and Cairo for this validation.")
}
if (any(!file.exists(input_paths))) stop("Missing mapped VZ input RDS file(s):\n- ", paste(input_paths[!file.exists(input_paths)], collapse = "\n- "))
existing_outputs <- output_paths[file.exists(output_paths)]
if (length(existing_outputs) && !overwrite) stop("Refusing to overwrite Purkinje validation outputs:\n- ", paste(existing_outputs, collapse = "\n- "), "\nUse --overwrite only after review.")

matrix_layer <- function(object, assay, layer) {
  available <- SeuratObject::Layers(object[[assay]])
  if (!layer %in% available) stop("Assay ", assay, " lacks required ", layer, " layer. Available: ", paste(available, collapse = ", "))
  SeuratObject::LayerData(object[[assay]], layer = layer)
}
extract_coordinates <- function(object, cells) {
  coordinates <- tryCatch(Seurat::GetTissueCoordinates(object, type = "Xenium"), error = function(error) NULL)
  if (is.null(coordinates) || !all(c("cell", "x", "y") %in% colnames(coordinates))) return(NULL)
  if (anyDuplicated(coordinates$cell)) stop("Spatial coordinates duplicate cell IDs.")
  coordinates <- coordinates[match(intersect(cells, as.character(coordinates$cell)), coordinates$cell), c("cell", "x", "y"), drop = FALSE]
  rownames(coordinates) <- as.character(coordinates$cell)
  coordinates <- coordinates[, c("x", "y"), drop = FALSE]
  if (!nrow(coordinates) || any(!is.finite(as.matrix(coordinates)))) return(NULL)
  coordinates
}
spatial_homophily <- function(coordinates, labels, sample_id) {
  if (is.null(coordinates) || nrow(coordinates) < 12L) return(data.frame())
  labels <- as.character(labels[rownames(coordinates)])
  k <- min(10L, nrow(coordinates) - 1L)
  neighbors <- RANN::nn2(data = as.matrix(coordinates), query = as.matrix(coordinates), k = k + 1L)$nn.idx[, -1L, drop = FALSE]
  proportions <- table(labels) / length(labels)
  values <- vapply(seq_along(labels), function(index) mean(labels[neighbors[index, ]] == labels[[index]]), numeric(1))
  do.call(rbind, lapply(pc_groups, function(group) {
    selected <- labels == group
    if (!any(selected)) return(NULL)
    data.frame(sample_id = sample_id, VZ_subcluster = group, cells = sum(selected),
               k_neighbors = k, mean_same_label_neighbor_fraction = mean(values[selected]),
               within_sample_label_fraction = unname(proportions[[group]]),
               excess_same_label_neighbor_fraction = mean(values[selected]) - unname(proportions[[group]]),
               stringsAsFactors = FALSE)
  }))
}

availability <- list(); counts <- list(); enrichment <- list(); homophily <- list()
for (i in seq_along(input_paths)) {
  sample_id <- sample_ids[[i]]
  message("Validating Purkinje subclusters: ", sample_id, " (", i, "/", length(input_paths), ")")
  object <- readRDS(input_paths[[i]])
  required <- c("VZ_subcluster", "orig.ident", "PCW")
  missing <- setdiff(required, colnames(object[[]]))
  if (length(missing)) stop(sample_id, " lacks metadata: ", paste(missing, collapse = ", "))
  if (!"Xenium" %in% Seurat::Assays(object)) stop(sample_id, " lacks Xenium assay.")
  object_orig_idents <- sort(unique(as.character(object$orig.ident)))
  observed_orig_idents <- ifelse(is.na(object_orig_idents), "<NA>", object_orig_idents)
  if (length(object_orig_idents) != 1L || is.na(object_orig_idents[[1]]) ||
      !nzchar(object_orig_idents[[1]])) {
    stop(sample_id, " has invalid orig.ident metadata: ",
         paste(observed_orig_idents, collapse = ", "), ".")
  }
  # Stage 7 maps labels back to standalone whole-tissue RDS files.  Their file
  # name and the mapping manifest are the authoritative sample mapping; older
  # source files retain Seurat's legacy project name in orig.ident.  A known
  # manifest sample ID that disagrees with this file is a true mismatch.
  object_orig_ident <- object_orig_idents[[1]]
  orig_ident_status <- if (identical(object_orig_ident, sample_id)) {
    "matches_manifest"
  } else if (object_orig_ident %in% sample_ids) {
    stop(sample_id, " has orig.ident for a different manifest sample: ", object_orig_ident, ".")
  } else {
    "legacy_non_manifest_identifier"
  }
  labels <- as.character(object$VZ_subcluster)
  assert_current_vz_purkinje_labels(labels)
  pc_cells <- colnames(object)[labels %in% pc_groups]
  if (!length(pc_cells)) stop(sample_id, " contains no approved Purkinje cells.")
  observed_groups <- pc_groups[pc_groups %in% labels]
  pcw_values <- unique(as.character(object$PCW[pc_cells]))
  if (length(pcw_values) != 1L || !nzchar(pcw_values)) stop(sample_id, " has non-unique/blank PCW metadata.")
  availability[[i]] <- data.frame(sample_id = sample_id, gene = marker_genes,
                                  marker_category = rep(names(marker_sets), lengths(marker_sets)),
                                  present = marker_genes %in% rownames(object[["Xenium"]]), stringsAsFactors = FALSE)
  group_counts <- table(factor(labels[match(pc_cells, colnames(object))], levels = pc_groups))
  counts[[i]] <- data.frame(sample_id = sample_id, object_orig_ident = object_orig_ident,
                            orig_ident_status = orig_ident_status, PCW = pcw_values, VZ_subcluster = pc_groups,
                            cells = as.integer(group_counts), total_purkinje_cells = length(pc_cells),
                            fraction_of_purkinje_cells = as.numeric(group_counts) / length(pc_cells), stringsAsFactors = FALSE)
  assay <- "Xenium"
  normalized <- matrix_layer(object, assay, "data")
  raw_counts <- matrix_layer(object, assay, "counts")
  genes <- Reduce(intersect, list(marker_genes, rownames(normalized), rownames(raw_counts)))
  if (!length(genes)) stop(sample_id, " has no panel genes in both Xenium layers.")
  availability[[i]]$present_in_both_layers <- marker_genes %in% genes
  for (layer in list(normalized, raw_counts)) {
    if (!all(pc_cells %in% colnames(layer))) stop(sample_id, " lacks Purkinje cells in a Xenium layer.")
  }
  pc_labels <- labels[match(pc_cells, colnames(object))]
  for (group in observed_groups) {
    target <- pc_cells[pc_labels == group]
    background <- setdiff(pc_cells, target)
    target_mean <- Matrix::rowMeans(normalized[genes, target, drop = FALSE])
    target_detection <- Matrix::rowMeans(raw_counts[genes, target, drop = FALSE] > 0)
    background_mean <- background_detection <- rep(NA_real_, length(genes))
    if (length(background)) {
      background_mean <- Matrix::rowMeans(normalized[genes, background, drop = FALSE])
      background_detection <- Matrix::rowMeans(raw_counts[genes, background, drop = FALSE] > 0)
    }
    if (any(!is.finite(c(target_mean, target_detection))) ||
        (length(background) && any(!is.finite(c(background_mean, background_detection))))) {
      stop(sample_id, " has non-finite marker summaries for ", group, ".")
    }
    enrichment[[length(enrichment) + 1L]] <- data.frame(
      sample_id = sample_id, PCW = pcw_values, VZ_subcluster = group, gene = genes,
      target_cells = length(target), background_purkinje_cells = length(background),
      target_mean_normalized_expression = as.numeric(target_mean), background_mean_normalized_expression = as.numeric(background_mean),
      mean_expression_difference = as.numeric(target_mean - background_mean),
      target_detection_fraction = as.numeric(target_detection), background_detection_fraction = as.numeric(background_detection),
      detection_fraction_difference = as.numeric(target_detection - background_detection), stringsAsFactors = FALSE)
  }
  coordinates <- extract_coordinates(object, pc_cells)
  homophily[[i]] <- spatial_homophily(coordinates, stats::setNames(pc_labels, pc_cells), sample_id)
  rm(object, normalized, raw_counts); invisible(gc())
}

availability <- do.call(rbind, availability)
counts <- do.call(rbind, counts)
enrichment <- do.call(rbind, enrichment)
nonempty_homophily <- Filter(function(x) is.data.frame(x) && nrow(x) > 0L, homophily)
homophily <- if (length(nonempty_homophily)) do.call(rbind, nonempty_homophily) else data.frame()
if (!nrow(enrichment)) stop("No marker enrichment rows were generated.")
missing_groups <- setdiff(pc_groups, unique(enrichment$VZ_subcluster))
if (length(missing_groups)) stop("Mapped inputs lack expected Purkinje subclusters: ", paste(missing_groups, collapse = ", "))
contrast <- enrichment[enrichment$background_purkinje_cells > 0L, , drop = FALSE]
if (!nrow(contrast)) stop("No within-sample Purkinje contrasts are available.")
consistency <- do.call(rbind, lapply(split(contrast, interaction(contrast$VZ_subcluster, contrast$gene, drop = TRUE)), function(frame) {
  positive <- frame$mean_expression_difference > 0
  negative <- frame$mean_expression_difference < 0
  n <- nrow(frame)
  nonzero <- sum(positive | negative)
  p <- if (nonzero) 2 * stats::pbinom(min(sum(positive), sum(negative)), size = nonzero, prob = 0.5) else NA_real_
  data.frame(VZ_subcluster = frame$VZ_subcluster[[1]], gene = frame$gene[[1]],
             marker_category = availability$marker_category[match(frame$gene[[1]], availability$gene)],
             samples_tested = n, nonzero_effect_samples = nonzero,
             positive_effect_samples = sum(positive), positive_effect_fraction = mean(positive),
             median_mean_expression_difference = stats::median(frame$mean_expression_difference),
             median_detection_fraction_difference = stats::median(frame$detection_fraction_difference),
             median_target_detection_fraction = stats::median(frame$target_detection_fraction),
             sample_level_sign_test_p = min(1, p), stringsAsFactors = FALSE)
}))
consistency$sample_level_sign_test_p_adj <- ave(consistency$sample_level_sign_test_p, consistency$VZ_subcluster,
                                                 FUN = function(x) stats::p.adjust(x, method = "BH"))
consistency$evidence_rank <- with(consistency, positive_effect_fraction * pmax(median_mean_expression_difference, 0) * (1 + pmax(median_detection_fraction_difference, 0)))
consistency <- consistency[order(match(consistency$VZ_subcluster, pc_groups), -consistency$evidence_rank, consistency$gene), , drop = FALSE]
canonical_summary <- consistency[consistency$gene %in% canonical_genes, , drop = FALSE]
canonical_summary$reference_candidate_for <- vapply(canonical_summary$gene, function(gene) paste(names(canonical_candidates)[vapply(canonical_candidates, function(x) gene %in% x, logical(1))], collapse = ";"), character(1))
canonical_summary$candidate_evidence <- unname(candidate_evidence[canonical_summary$gene])
median_or_na <- function(values) {
  values <- values[is.finite(values)]
  if (length(values)) stats::median(values) else NA_real_
}
homophily_summary <- data.frame(
  VZ_subcluster = pc_groups,
  mean_same_label_neighbor_fraction = vapply(pc_groups, function(group) {
    median_or_na(homophily$mean_same_label_neighbor_fraction[homophily$VZ_subcluster == group])
  }, numeric(1)),
  excess_same_label_neighbor_fraction = vapply(pc_groups, function(group) {
    median_or_na(homophily$excess_same_label_neighbor_fraction[homophily$VZ_subcluster == group])
  }, numeric(1)),
  stringsAsFactors = FALSE
)
summary_table <- data.frame(
  VZ_subcluster = pc_groups,
  cells = vapply(pc_groups, function(group) {
    sum(counts$cells[counts$VZ_subcluster == group], na.rm = TRUE)
  }, numeric(1)),
  samples_with_subcluster = vapply(pc_groups, function(group) {
    length(unique(counts$sample_id[counts$VZ_subcluster == group & counts$cells > 0]))
  }, integer(1)),
  stringsAsFactors = FALSE
)
summary_table <- merge(summary_table, homophily_summary, by = "VZ_subcluster", all.x = TRUE, sort = FALSE)
summary_table <- summary_table[match(pc_groups, summary_table$VZ_subcluster), , drop = FALSE]

make_dotplot <- function(frame, title, subtitle, gene_order = NULL, gene_groups = NULL) {
  aggregate_frame <- do.call(rbind, lapply(split(frame, interaction(frame$VZ_subcluster, frame$gene, drop = TRUE)), function(x) {
    data.frame(VZ_subcluster = x$VZ_subcluster[[1]], gene = x$gene[[1]],
               avg_expression = weighted.mean(x$target_mean_normalized_expression, x$target_cells),
               pct_expression = weighted.mean(x$target_detection_fraction, x$target_cells), stringsAsFactors = FALSE)
  }))
  aggregate_frame$VZ_subcluster <- factor(aggregate_frame$VZ_subcluster, levels = rev(pc_groups))
  if (is.null(gene_order)) gene_order <- unique(frame$gene)
  missing_genes <- setdiff(unique(aggregate_frame$gene), gene_order)
  if (length(missing_genes)) stop("DotPlot gene order omits: ", paste(missing_genes, collapse = ", "))
  aggregate_frame$gene <- factor(aggregate_frame$gene, levels = gene_order)
  aggregate_frame$scaled_expression <- ave(aggregate_frame$avg_expression, aggregate_frame$gene, FUN = function(x) {
    if (length(unique(x)) < 2L || stats::sd(x) == 0) rep(0, length(x)) else pmax(-2.5, pmin(2.5, as.numeric(scale(x))))
  })
  if (!is.null(gene_groups)) {
    if (is.null(names(gene_groups)) || !all(gene_order %in% names(gene_groups))) stop("DotPlot gene groups must be a named vector covering the requested gene order.")
    aggregate_frame$candidate_group <- factor(unname(gene_groups[as.character(aggregate_frame$gene)]), levels = pc_groups)
  }
  plot <- ggplot2::ggplot(aggregate_frame, ggplot2::aes(gene, VZ_subcluster)) +
    ggplot2::geom_point(ggplot2::aes(size = pct_expression, colour = scaled_expression)) +
    ggplot2::scale_size_continuous(name = "Percent expressed", range = c(0, 7), labels = scales::percent) +
    ggplot2::scale_colour_gradient2(low = "grey85", mid = "#F8766D", high = "red", midpoint = 0, limits = c(-2.5, 2.5), name = "Average expression\n(gene-wise scaled)") +
    ggplot2::labs(title = title, subtitle = subtitle, x = NULL, y = NULL) +
    ggplot2::theme_classic(base_size = 12) + ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1), legend.position = "top")
  if (!is.null(gene_groups)) {
    plot <- plot + ggplot2::facet_grid(. ~ candidate_group, scales = "free_x", space = "free_x") +
      ggplot2::theme(strip.background = ggplot2::element_rect(fill = "grey92", colour = "grey45"), strip.text.x = ggplot2::element_text(face = "bold"), panel.spacing.x = grid::unit(0.22, "lines"))
  }
  plot
}
expanded_plot <- make_dotplot(enrichment[enrichment$gene %in% marker_genes, , drop = FALSE],
                              "Expanded Purkinje marker review panel", "Cell-weighted expression across samples. Colors compare subclusters within each gene.",
                              gene_order = expanded_gene_order)
canonical_plot <- make_dotplot(enrichment[enrichment$gene %in% canonical_genes, , drop = FALSE],
                               "Purkinje subcluster marker review", "Three non-repeated genes per group; published evidence prioritized. Display assignment does not imply exclusive expression.",
                               gene_order = canonical_gene_order, gene_groups = canonical_gene_groups)
sample_plot_data <- canonical_summary
if (!nrow(sample_plot_data)) stop("No candidate markers have within-sample contrasts.")
sample_plot_data$gene <- factor(sample_plot_data$gene, levels = canonical_gene_order)
sample_plot_data$VZ_subcluster <- factor(sample_plot_data$VZ_subcluster, levels = rev(pc_groups))
sample_plot_data$candidate_group <- factor(
  unname(canonical_gene_groups[as.character(sample_plot_data$gene)]), levels = pc_groups
)
consistency_plot <- ggplot2::ggplot(sample_plot_data, ggplot2::aes(gene, VZ_subcluster)) +
  ggplot2::geom_point(ggplot2::aes(size = samples_tested, colour = positive_effect_fraction)) +
  ggplot2::facet_grid(. ~ candidate_group, scales = "free_x", space = "free_x") +
  ggplot2::scale_size_area(name = "Samples compared", max_size = 7) +
  ggplot2::scale_colour_gradient2(
    low = "#2166AC", mid = "grey90", high = "#B2182B",
    midpoint = 0.5, limits = c(0, 1), labels = scales::percent,
    name = "Samples with higher\nexpression in target"
  ) +
  ggplot2::labs(
    title = "Purkinje marker consistency across samples",
    subtitle = "Each sample compares the row's subcluster with all other Purkinje cells in that sample. Ties count as no increase.",
    x = NULL, y = NULL
  ) +
  ggplot2::theme_classic(base_size = 12) +
  ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1), legend.position = "top")
abundance_frame <- counts[is.finite(counts$cells) & counts$cells > 0L &
                            is.finite(counts$fraction_of_purkinje_cells), , drop = FALSE]
if (!nrow(abundance_frame)) stop("No positive, finite Purkinje subcluster counts are available for the age-composition plot.")
abundance_frame$PCW_numeric <- suppressWarnings(as.numeric(sub("^PCW", "", as.character(abundance_frame$PCW), ignore.case = TRUE)))
if (any(!is.finite(abundance_frame$PCW_numeric))) {
  stop("Cannot plot Purkinje abundance by age; PCW values are not numeric PCW labels: ",
       paste(sort(unique(abundance_frame$PCW[!is.finite(abundance_frame$PCW_numeric)])), collapse = ", "))
}
# Pooling is deliberately done after sample-level counting. Each bar therefore
# represents the composition of all mapped Purkinje cells from one PCW, not a
# dot-level display of individual samples.
abundance_by_age <- stats::aggregate(cells ~ PCW_numeric + VZ_subcluster, data = abundance_frame, FUN = sum)
age_totals <- stats::aggregate(cells ~ PCW_numeric, data = abundance_by_age, FUN = sum)
names(age_totals)[[2]] <- "total_purkinje_cells"
abundance_by_age <- merge(abundance_by_age, age_totals, by = "PCW_numeric", all.x = TRUE, sort = FALSE)
abundance_by_age$fraction_of_purkinje_cells <- abundance_by_age$cells / abundance_by_age$total_purkinje_cells
samples_per_age <- stats::aggregate(sample_id ~ PCW_numeric, data = abundance_frame[abundance_frame$cells > 0, , drop = FALSE], FUN = function(x) length(unique(x)))
names(samples_per_age)[[2]] <- "samples"
abundance_by_age <- merge(abundance_by_age, samples_per_age, by = "PCW_numeric", all.x = TRUE, sort = FALSE)
abundance_by_age$PCW_label <- factor(paste0("PCW", abundance_by_age$PCW_numeric, "\n(n=", abundance_by_age$samples, ")"), levels = paste0("PCW", sort(unique(abundance_by_age$PCW_numeric)), "\n(n=", samples_per_age$samples[match(sort(unique(abundance_by_age$PCW_numeric)), samples_per_age$PCW_numeric)], ")"))
abundance_plot <- ggplot2::ggplot(abundance_by_age, ggplot2::aes(PCW_label, fraction_of_purkinje_cells, fill = VZ_subcluster)) +
  ggplot2::geom_col(width = 0.82, colour = "white", linewidth = 0.15) +
  ggplot2::scale_fill_manual(values = vz_palette[pc_groups], breaks = pc_groups) +
  ggplot2::scale_y_continuous(labels = scales::percent) +
  ggplot2::labs(title = "Purkinje subcluster composition by age",
                subtitle = "Each stacked bar pools mapped Purkinje cells across samples at that PCW; n is the number of samples contributing.",
                x = "Post-conception week", y = "Fraction of pooled Purkinje cells", fill = NULL) +
  ggplot2::theme_classic(base_size = 12) +
  ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 0, hjust = 0.5))
homophily_plot <- ggplot2::ggplot(homophily, ggplot2::aes(VZ_subcluster, excess_same_label_neighbor_fraction, colour = VZ_subcluster)) +
  ggplot2::geom_hline(yintercept = 0, linetype = 2) + ggplot2::geom_boxplot(outlier.shape = NA, alpha = 0.25) + ggplot2::geom_jitter(width = 0.12, alpha = 0.7) +
  ggplot2::scale_colour_manual(values = vz_palette[pc_groups], guide = "none") + ggplot2::labs(title = "Spatial label homophily within each sample", subtitle = "Ten nearest Purkinje neighbors; values above zero exceed random mixing at the observed sample composition.", x = NULL, y = "Excess same-label neighbor fraction") + ggplot2::theme_classic(base_size = 12) + ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 30, hjust = 1))

dir.create(table_dir, recursive = TRUE, showWarnings = FALSE); dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)
ggplot2::ggsave(output_paths[[9]], expanded_plot, device = grDevices::cairo_pdf, width = 18, height = 6, limitsize = FALSE)
Cairo::CairoTIFF(output_paths[[10]], width = 18, height = 6, units = "in", res = 600); print(expanded_plot); grDevices::dev.off()
ggplot2::ggsave(output_paths[[11]], canonical_plot, device = grDevices::cairo_pdf, width = 18, height = 6, limitsize = FALSE)
Cairo::CairoTIFF(output_paths[[12]], width = 18, height = 6, units = "in", res = 600); print(canonical_plot); grDevices::dev.off()
grDevices::cairo_pdf(output_paths[[13]], width = 14, height = 9, onefile = TRUE)
print(expanded_plot); print(canonical_plot); print(consistency_plot); print(abundance_plot); if (nrow(homophily)) print(homophily_plot); grDevices::dev.off()
ggplot2::ggsave(output_paths[[14]], consistency_plot, device = grDevices::cairo_pdf, width = 18, height = 6)
write.csv(availability, output_paths[[1]], row.names = FALSE)
write.csv(counts, output_paths[[2]], row.names = FALSE)
write.csv(enrichment, output_paths[[3]], row.names = FALSE)
write.csv(consistency, output_paths[[4]], row.names = FALSE)
write.csv(homophily, output_paths[[5]], row.names = FALSE)
write.csv(summary_table, output_paths[[6]], row.names = FALSE)
write.csv(canonical_summary, output_paths[[7]], row.names = FALSE)
write.csv(data.frame(
  created_at_utc = format(Sys.time(), tz = "UTC", usetz = TRUE), samples = length(sample_ids),
  input_rds_pattern = file.path(output_root, "xenium", "vz", "07_mapped", "rds", "*_VZ_QC_Subclusters.rds"),
  label_column = "VZ_subcluster", assay = "Xenium", expression_layer = "data", detection_layer = "counts",
  inference_unit = "sample", marker_test = "within-sample target versus other Purkinje cells; two-sided sign test across samples with nonzero differences",
  candidate_markers = "Three non-repeated genes per group, prioritizing published Purkinje or state evidence followed by sample-consistent local candidates; evidence class recorded in CanonicalCandidate_Validation.csv",
  spatial_metric = "mean fraction of ten nearest Purkinje neighbors with same label minus observed within-sample label fraction",
  marker_sources = "Sepp et al. Nature 2024 (doi:10.1038/s41586-023-06884-x); human fetal cerebellum atlases (doi:10.1038/s41421-024-00656-1); Wizeman et al. eLife 2019 (doi:10.7554/eLife.42385)",
  stringsAsFactors = FALSE), output_paths[[8]], row.names = FALSE)
if (any(is.na(file.info(output_paths)$size) | file.info(output_paths)$size <= 0L)) stop("Incomplete Purkinje validation output set.")
message("Completed Purkinje subcluster validation: ", output_dir)
