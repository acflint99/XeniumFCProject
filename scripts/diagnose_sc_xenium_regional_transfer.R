#!/usr/bin/env Rscript
# Read-only diagnostics for cell-level versus cluster-consensus Xenium
# regional-subcluster transfer. No labels or input RDS files are changed.

args <- commandArgs(trailingOnly = TRUE)
usage <- paste(
  "Usage: Rscript --max-ppsize=500000 scripts/diagnose_sc_xenium_regional_transfer.R",
  "       --region=VZ|RL [--dry-run]",
  "",
  "Writes cell/cluster label-composition, confidence, and missing-label score",
  "diagnostics for the selected cluster-consensus result.", sep = "\n"
)
if ("--help" %in% args) { cat(usage, "\n"); quit(save = "no") }
region_arg <- args[startsWith(args, "--region=")]
valid <- args == "--dry-run" | startsWith(args, "--region=")
if (length(region_arg) != 1L || any(!valid)) stop(usage)
region <- toupper(sub("^--region=", "", region_arg))
if (!region %in% c("VZ", "RL")) stop(usage)
dry_run <- "--dry-run" %in% args

suppressPackageStartupMessages(library(here))
source(here("scripts", "R", "config.R"))
config <- load_pipeline_config()
region_key <- tolower(region)
resolution_text <- if (region == "VZ") "0.8" else "0.6"
input <- here("outputs", "references", "zluo_fetal_sc", "rds",
              paste0("02_xenium5k_xenium_", region_key,
                     "_subclusters_cluster_consensus_res", resolution_text, ".rds"))
out_dir <- here("outputs", "references", "zluo_fetal_sc", "regional", region_key,
                paste0("cluster_consensus_res", resolution_text), "optimization_diagnostics")
prefix <- paste0("xenium_", region_key, "_subcluster_")
prediction_column <- paste0(prefix, "predicted.id")
score_max_column <- paste0(prefix, "prediction.score.max")
weighted_column <- paste0(prefix, "cluster_weighted")
cluster_column <- paste0(prefix, "cluster_id")
static_outputs <- file.path(out_dir, c(
  paste0("ZluoSC_", region, "_cell_to_cluster_label_composition.csv"),
  paste0("ZluoSC_", region, "_cluster_transfer_quality.csv"),
  paste0("ZluoSC_", region, "_label_coverage.csv"),
  paste0("ZluoSC_", region, "_cluster_label_composition_heatmap.tif"),
  paste0("ZluoSC_", region, "_cluster_label_composition_heatmap.pdf"),
  paste0("ZluoSC_", region, "_max_score_UMAP.tif"),
  paste0("ZluoSC_", region, "_max_score_UMAP.pdf"),
  paste0("ZluoSC_", region, "_top2_margin_UMAP.tif"),
  paste0("ZluoSC_", region, "_top2_margin_UMAP.pdf"),
  paste0("ZluoSC_", region, "_optimization_diagnostic_manifest.csv")
))
cat("Region:", region, "\nInput:", input, "\nOutput directory:", out_dir, "\n")
if (!file.exists(input)) stop("Final cluster-consensus input is missing: ", input)
if (dir.exists(out_dir) || any(file.exists(static_outputs))) {
  stop("Refusing to overwrite existing optimization diagnostics: ", out_dir)
}
if (dry_run) {
  cat("Dry run successful: input path exists; no RDS was loaded.\nExpected fixed outputs:\n",
      paste(static_outputs, collapse = "\n"), "\n", sep = "")
  quit(save = "no")
}

suppressPackageStartupMessages({ library(Seurat); library(Cairo); library(ggplot2) })
object <- readRDS(input)
if (!inherits(object, "Seurat") || !"RNA" %in% Assays(object)) stop("Input must be a Seurat object with RNA assay.")
if (anyDuplicated(Cells(object)) || !identical(rownames(object[[]]), Cells(object))) stop("Input has duplicate cell IDs or misaligned metadata.")
required <- c(prediction_column, score_max_column, weighted_column, cluster_column)
missing <- setdiff(required, colnames(object[[]]))
if (length(missing)) stop("Input lacks required transfer metadata: ", paste(missing, collapse = ", "))
if (!"umap_harmony" %in% Reductions(object)) stop("Input lacks the reprocessed Harmony UMAP.")
umap <- Embeddings(object, "umap_harmony")
if (!identical(rownames(umap), Cells(object)) || ncol(umap) < 2L || any(!is.finite(umap[, 1:2]))) stop("Harmony UMAP coordinates are invalid or misaligned.")
score_columns <- grep(paste0("^", prefix, "prediction\\.score\\."), colnames(object[[]]), value = TRUE)
score_columns <- setdiff(score_columns, score_max_column)
if (length(score_columns) < 2L) stop("Input has fewer than two transfer class-score columns.")
score_matrix <- as.matrix(object[[]][, score_columns, drop = FALSE])
storage.mode(score_matrix) <- "double"
if (any(!is.finite(score_matrix))) stop("Transfer class scores contain non-finite values.")
predicted <- trimws(as.character(object[[prediction_column, drop = TRUE]]))
weighted <- trimws(as.character(object[[weighted_column, drop = TRUE]]))
cluster_ids <- as.character(object[[cluster_column, drop = TRUE]])
score_max <- as.numeric(object[[score_max_column, drop = TRUE]])
if (anyNA(predicted) || any(!nzchar(predicted)) || anyNA(weighted) || any(!nzchar(weighted)) ||
    anyNA(cluster_ids) || any(!nzchar(cluster_ids)) || any(!is.finite(score_max))) {
  stop("Predicted labels, consensus labels, cluster IDs, or maximum scores are invalid.")
}
score_keys <- sub(paste0("^", prefix, "prediction\\.score\\."), "", score_columns)
raw_labels <- sort(unique(predicted))
raw_keys <- make.names(raw_labels)
if (anyDuplicated(raw_keys)) stop("Predicted labels cannot be uniquely mapped to score columns.")
score_labels <- unname(setNames(raw_labels, raw_keys)[score_keys])
score_labels[is.na(score_labels)] <- gsub("\\.", " ", score_keys[is.na(score_labels)])
colnames(score_matrix) <- score_labels
if (anyDuplicated(colnames(score_matrix))) stop("Transfer score columns map to duplicate labels.")
threshold <- as.numeric(config$label_transfer$prediction_score_threshold)
if (length(threshold) != 1L || !is.finite(threshold) || threshold <= 0 || threshold >= 1) stop("Invalid configured prediction-score threshold.")

ordered_clusters <- unique(cluster_ids)
cluster_numbers <- suppressWarnings(as.numeric(ordered_clusters))
ordered_clusters <- ordered_clusters[order(is.na(cluster_numbers), cluster_numbers, ordered_clusters)]
all_labels <- sort(unique(c(raw_labels, colnames(score_matrix), weighted)))
composition <- as.data.frame(table(cluster = factor(cluster_ids, levels = ordered_clusters),
                                   predicted_label = factor(predicted, levels = all_labels)), stringsAsFactors = FALSE)
names(composition)[[3]] <- "cells"
cluster_sizes <- table(factor(cluster_ids, levels = ordered_clusters))
composition$cluster_cells <- as.integer(cluster_sizes[as.character(composition$cluster)])
composition$cell_fraction <- composition$cells / composition$cluster_cells
composition <- composition[composition$cells > 0L, , drop = FALSE]

cluster_rows <- vector("list", length(ordered_clusters))
for (i in seq_along(ordered_clusters)) {
  cluster_id <- ordered_clusters[[i]]
  cells <- which(cluster_ids == cluster_id)
  mean_scores <- colMeans(score_matrix[cells, , drop = FALSE])
  ranked <- order(mean_scores, decreasing = TRUE)
  score_winner <- names(mean_scores)[ranked[[1]]]
  score_runner_up <- names(mean_scores)[ranked[[2]]]
  votes <- sort(table(predicted[cells]), decreasing = TRUE)
  vote_winner <- names(votes)[[1]]
  cluster_rows[[i]] <- data.frame(
    region = region, resolution = as.numeric(resolution_text), cluster = cluster_id,
    cells = length(cells), consensus_label = unique(weighted[cells]),
    cell_vote_winner = vote_winner, cell_vote_winner_fraction = unname(votes[[1]] / length(cells)),
    score_winner = score_winner, score_winner_mean = unname(mean_scores[[score_winner]]),
    score_runner_up = score_runner_up, score_runner_up_mean = unname(mean_scores[[score_runner_up]]),
    top2_mean_score_margin = unname(mean_scores[[score_winner]] - mean_scores[[score_runner_up]]),
    mean_prediction_score_max = mean(score_max[cells]), median_prediction_score_max = median(score_max[cells]),
    fraction_cells_score_ge_threshold = mean(score_max[cells] >= threshold),
    labels_with_cell_fraction_ge_0_10 = sum(votes / length(cells) >= 0.10),
    labels_with_cell_fraction_ge_0_20 = sum(votes / length(cells) >= 0.20),
    prediction_score_threshold = threshold, stringsAsFactors = FALSE
  )
}
cluster_quality <- do.call(rbind, cluster_rows)
if (any(lengths(lapply(split(weighted, cluster_ids), unique)) != 1L)) stop("A selected cluster has inconsistent consensus labels.")
cell_counts <- table(factor(predicted, levels = all_labels))
consensus_counts <- table(factor(weighted, levels = all_labels))
coverage <- data.frame(
  label = all_labels,
  cell_level_cells = as.integer(cell_counts),
  cell_level_fraction = as.numeric(cell_counts) / length(predicted),
  clusters_with_cell_prediction = vapply(all_labels, function(label) sum(composition$predicted_label == label), integer(1)),
  clusters_with_at_least_10pct = vapply(all_labels, function(label) sum(composition$predicted_label == label & composition$cell_fraction >= 0.10), integer(1)),
  clusters_with_at_least_20pct = vapply(all_labels, function(label) sum(composition$predicted_label == label & composition$cell_fraction >= 0.20), integer(1)),
  consensus_cells = as.integer(consensus_counts),
  present_as_cluster_consensus = as.integer(consensus_counts) > 0L,
  stringsAsFactors = FALSE
)
coverage$cell_level_but_not_consensus <- coverage$cell_level_cells > 0L & !coverage$present_as_cluster_consensus

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
write.csv(composition, static_outputs[[1]], row.names = FALSE)
write.csv(cluster_quality, static_outputs[[2]], row.names = FALSE)
write.csv(coverage, static_outputs[[3]], row.names = FALSE)
composition_plot <- ggplot(composition, aes(x = predicted_label, y = factor(cluster, levels = rev(ordered_clusters)), fill = cell_fraction)) +
  geom_tile(color = "white", linewidth = 0.15) +
  scale_fill_viridis_c(limits = c(0, 1), name = "Cell fraction") +
  labs(title = paste0("Single-cell ", region, ": per-cluster Xenium cell-label composition"),
       subtitle = "Rows are selected single-cell clusters; columns are cell-level Xenium predictions",
       x = "Cell-level Xenium prediction", y = "Selected single-cell cluster") +
  theme_classic(base_size = 11) + theme(axis.text.x = element_text(angle = 45, hjust = 1))
heatmap_width <- max(12, 5 + 0.45 * length(all_labels))
heatmap_height <- max(8, 3 + 0.38 * length(ordered_clusters))
Cairo::CairoTIFF(static_outputs[[4]], width = heatmap_width, height = heatmap_height, units = "in", res = 600)
tryCatch(print(composition_plot), finally = grDevices::dev.off())
ggsave(static_outputs[[5]], plot = composition_plot, width = heatmap_width, height = heatmap_height,
       device = grDevices::cairo_pdf, limitsize = FALSE)

score_ranked <- score_matrix
score_ranked[cbind(seq_len(nrow(score_ranked)), max.col(score_ranked, ties.method = "first"))] <- -Inf
top2_margin <- score_max - apply(score_ranked, 1L, max)
if (any(!is.finite(top2_margin)) || any(top2_margin < -1e-8)) stop("Invalid top-two score margins.")
object$regional_transfer_top2_margin <- top2_margin
save_feature <- function(feature, title, tiff_path, pdf_path) {
  plot <- FeaturePlot(object, features = feature, reduction = "umap_harmony", raster = TRUE,
                      cols = c("grey92", "#B2182B"), order = TRUE) +
    labs(title = title, x = "Harmony UMAP 1", y = "Harmony UMAP 2") + theme_classic(base_size = 12)
  Cairo::CairoTIFF(tiff_path, width = 10, height = 8, units = "in", res = 600)
  tryCatch(print(plot), finally = grDevices::dev.off())
  ggsave(pdf_path, plot = plot, width = 10, height = 8, device = grDevices::cairo_pdf)
}
save_feature(score_max_column, paste0(region, " maximum transfer score"), static_outputs[[6]], static_outputs[[7]])
save_feature("regional_transfer_top2_margin", paste0(region, " transfer top-two score margin"), static_outputs[[8]], static_outputs[[9]])

missing_labels <- coverage$label[coverage$cell_level_but_not_consensus]
missing_score_outputs <- character()
for (label in missing_labels) {
  score_index <- match(label, colnames(score_matrix))
  if (is.na(score_index)) next
  score_column <- score_columns[[score_index]]
  safe_label <- gsub("[^A-Za-z0-9]+", "_", label)
  paths <- file.path(out_dir, paste0("ZluoSC_", region, "_missingConsensus_", safe_label, "_score_UMAP.", c("tif", "pdf")))
  save_feature(score_column, paste0(region, " score for cell-level label absent from cluster consensus: ", label), paths[[1]], paths[[2]])
  missing_score_outputs <- c(missing_score_outputs, paths)
}
manifest <- data.frame(
  filename = basename(c(static_outputs, missing_score_outputs)), input_rds = normalizePath(input),
  region = region, selected_resolution = as.numeric(resolution_text), threshold = threshold,
  stringsAsFactors = FALSE
)
write.csv(manifest, static_outputs[[10]], row.names = FALSE)
cat("Wrote ", region, " transfer optimization diagnostics to: ", out_dir,
    "\nCell-level labels absent from hard cluster consensus: ",
    if (length(missing_labels)) paste(missing_labels, collapse = "; ") else "none", "\n", sep = "")
