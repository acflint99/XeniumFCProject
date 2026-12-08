#!/usr/bin/env Rscript
# Apply reviewed, cluster-level Xenium regional-subcluster consensus labels to
# a single-cell object. The input RDS is never changed or replaced.

args <- commandArgs(trailingOnly = TRUE)
usage <- paste(
  "Usage: Rscript --max-ppsize=500000 scripts/review_sc_xenium_regional_cluster_consensus.R",
  "       --region=VZ|RL --resolution=0.2|0.4|0.5|0.6|0.8|1.0|1.2 [--dry-run]",
  "",
  "Writes one new RDS with cluster-majority and score-weighted consensus labels.",
  "The selected resolution must already exist in the reprocessed regional object.", sep = "\n"
)
if ("--help" %in% args) { cat(usage, "\n"); quit(save = "no") }
option <- function(name) {
  hit <- args[startsWith(args, paste0(name, "="))]
  if (length(hit) != 1L) stop("Specify exactly one ", name, ".\n", usage)
  value <- sub(paste0("^", name, "="), "", hit)
  if (!nzchar(value)) stop("Empty option: ", name)
  value
}
region <- toupper(option("--region"))
if (!region %in% c("VZ", "RL")) stop(usage)
resolution_text <- option("--resolution")
resolution <- suppressWarnings(as.numeric(resolution_text))
candidate_resolutions <- c(0.2, 0.4, 0.5, 0.6, 0.8, 1.0, 1.2)
if (length(resolution) != 1L || !is.finite(resolution) || !resolution %in% candidate_resolutions) stop(usage)
dry_run <- "--dry-run" %in% args
valid <- args == "--dry-run" | startsWith(args, "--region=") | startsWith(args, "--resolution=")
if (any(!valid)) stop(usage)

suppressPackageStartupMessages(library(here))
source(here("scripts", "R", "config.R"))
config <- load_pipeline_config()
region_key <- tolower(region)
input <- here("outputs", "references", "zluo_fetal_sc", "rds",
              paste0("02_xenium5k_xenium_", region_key, "_subclusters.rds"))
output_rds <- here("outputs", "references", "zluo_fetal_sc", "rds",
                   paste0("02_xenium5k_xenium_", region_key,
                          "_subclusters_cluster_consensus_res", resolution_text, ".rds"))
out_dir <- here("outputs", "references", "zluo_fetal_sc", "regional", region_key,
                paste0("cluster_consensus_res", resolution_text))
prefix <- paste0("xenium_", region_key, "_subcluster_")
cluster_column <- paste0("RNA_snn_res.", resolution)
prediction_column <- paste0(prefix, "predicted.id")
score_max_column <- paste0(prefix, "prediction.score.max")
weighted_column <- paste0(prefix, "cluster_weighted")
majority_column <- paste0(prefix, "cluster_majority")
cluster_id_column <- paste0(prefix, "cluster_id")
summary_path <- file.path(out_dir, paste0("ZluoSC_", region, "_XeniumSubcluster_cluster_consensus_res", resolution_text, ".csv"))
weighted_plot_paths <- file.path(out_dir, paste0("ZluoSC_", region, "_XeniumSubcluster_cluster_weighted_res", resolution_text, c(".tif", ".pdf")))
cluster_plot_paths <- file.path(out_dir, paste0("ZluoSC_", region, "_clusters_res", resolution_text, c(".tif", ".pdf")))
manifest_path <- file.path(out_dir, paste0("ZluoSC_", region, "_XeniumSubcluster_cluster_consensus_res", resolution_text, "_manifest.csv"))
outputs <- c(output_rds, summary_path, weighted_plot_paths, cluster_plot_paths, manifest_path)
cat("Region:", region, "\nResolution:", resolution_text, "\nInput:", input, "\nOutput RDS:", output_rds, "\n")
if (!file.exists(input)) stop("Regional transfer input is missing: ", input)
if (any(file.exists(outputs)) || dir.exists(out_dir)) {
  existing <- c(outputs[file.exists(outputs)], if (dir.exists(out_dir)) out_dir)
  stop("Refusing to overwrite existing consensus output(s):\n- ", paste(existing, collapse = "\n- "))
}
if (dry_run) {
  cat("Dry run successful: input path exists; no RDS was loaded.\nExpected outputs:\n", paste(outputs, collapse = "\n"), "\n", sep = "")
  quit(save = "no")
}

suppressPackageStartupMessages({ library(Seurat); library(Cairo); library(ggplot2) })
object <- readRDS(input)
if (!inherits(object, "Seurat") || !"RNA" %in% Assays(object)) stop("Regional transfer input must be a Seurat object with an RNA assay.")
if (anyDuplicated(Cells(object)) || !identical(rownames(object[[]]), Cells(object))) stop("Regional transfer input has duplicate cell IDs or misaligned metadata.")
required <- c(cluster_column, prediction_column, score_max_column)
missing <- setdiff(required, colnames(object[[]]))
if (length(missing)) stop("Input lacks required cluster/prediction columns: ", paste(missing, collapse = ", "))
if (!"umap_harmony" %in% Reductions(object)) stop("Input lacks the reprocessed Harmony UMAP.")
umap <- Embeddings(object, "umap_harmony")
if (!identical(rownames(umap), Cells(object)) || ncol(umap) < 2L || any(!is.finite(umap[, 1:2]))) stop("Harmony UMAP coordinates are invalid or misaligned.")
score_columns <- grep(paste0("^", prefix, "prediction\\.score\\."), colnames(object[[]]), value = TRUE)
score_columns <- setdiff(score_columns, score_max_column)
if (length(score_columns) < 2L) stop("Input has fewer than two regional subcluster score columns.")
score_matrix <- as.matrix(object[[]][, score_columns, drop = FALSE])
storage.mode(score_matrix) <- "double"
if (any(!is.finite(score_matrix))) stop("Regional score matrix contains non-finite values.")
predicted <- trimws(as.character(object[[prediction_column, drop = TRUE]]))
score_max <- as.numeric(object[[score_max_column, drop = TRUE]])
if (anyNA(predicted) || any(!nzchar(predicted)) || any(!is.finite(score_max))) stop("Regional predicted labels or maximum scores are invalid.")
score_keys <- sub(paste0("^", prefix, "prediction\\.score\\."), "", score_columns)
raw_labels <- sort(unique(predicted))
raw_keys <- make.names(raw_labels)
if (anyDuplicated(raw_keys)) stop("Predicted labels cannot be uniquely matched to score-column names.")
score_display <- unname(setNames(raw_labels, raw_keys)[score_keys])
score_display[is.na(score_display)] <- gsub("\\.", " ", score_keys[is.na(score_display)])
colnames(score_matrix) <- score_display
if (anyDuplicated(colnames(score_matrix))) stop("Regional score columns map to duplicate display labels.")
threshold <- as.numeric(config$label_transfer$prediction_score_threshold)
if (length(threshold) != 1L || !is.finite(threshold) || threshold <= 0 || threshold >= 1) stop("Configured prediction-score threshold must be between zero and one.")

cluster_ids <- as.character(object[[cluster_column, drop = TRUE]])
if (anyNA(cluster_ids) || any(!nzchar(cluster_ids))) stop("Blank cluster IDs in ", cluster_column)
ordered_ids <- unique(cluster_ids)
numeric_ids <- suppressWarnings(as.numeric(ordered_ids))
ordered_ids <- ordered_ids[order(is.na(numeric_ids), numeric_ids, ordered_ids)]
weighted_labels <- majority_labels <- character(length(cluster_ids))
cluster_rows <- vector("list", length(ordered_ids))
for (i in seq_along(ordered_ids)) {
  cluster_id <- ordered_ids[[i]]
  cells <- which(cluster_ids == cluster_id)
  mean_scores <- colMeans(score_matrix[cells, , drop = FALSE])
  ranked <- order(mean_scores, decreasing = TRUE)
  winner <- names(mean_scores)[ranked[[1]]]
  runner_up <- names(mean_scores)[ranked[[2]]]
  votes <- sort(table(predicted[cells]), decreasing = TRUE)
  majority <- names(votes)[[1]]
  weighted_label <- if (mean_scores[[winner]] >= threshold) winner else "Unknown"
  majority_label <- if (mean(score_max[cells]) >= threshold) majority else "Unknown"
  weighted_labels[cells] <- weighted_label
  majority_labels[cells] <- majority_label
  cluster_rows[[i]] <- data.frame(region = region, resolution = resolution, cluster_column = cluster_column,
    cluster = cluster_id, cells = length(cells), cluster_weighted_label = weighted_label,
    cluster_majority_label = majority_label, weighted_winner_before_threshold = winner,
    weighted_winner_mean_score = unname(mean_scores[[winner]]), runner_up_mean_score_label = runner_up,
    runner_up_mean_score = unname(mean_scores[[runner_up]]), top2_mean_score_margin = unname(mean_scores[[winner]] - mean_scores[[runner_up]]),
    majority_winner_before_threshold = majority, majority_fraction = unname(votes[[1]] / length(cells)),
    weighted_winner_cell_fraction = mean(predicted[cells] == winner), mean_prediction_score_max = mean(score_max[cells]),
    median_prediction_score_max = median(score_max[cells]), fraction_cells_score_ge_threshold = mean(score_max[cells] >= threshold),
    prediction_score_threshold = threshold, stringsAsFactors = FALSE)
}
cluster_summary <- do.call(rbind, cluster_rows)
metadata <- data.frame(selected_cluster = factor(cluster_ids, levels = ordered_ids),
  cluster_weighted = factor(weighted_labels, levels = sort(unique(weighted_labels))),
  cluster_majority = factor(majority_labels, levels = sort(unique(majority_labels))),
  row.names = Cells(object), stringsAsFactors = FALSE)
names(metadata) <- c(cluster_id_column, weighted_column, majority_column)
object <- AddMetaData(object, metadata)
object@misc[[paste0(prefix, "cluster_consensus")]] <- list(source_rds = normalizePath(input), region = region,
  selected_resolution = resolution, selected_cluster_column = cluster_column, prediction_column = prediction_column,
  score_max_column = score_max_column, score_columns = score_columns, weighted_column = weighted_column,
  majority_column = majority_column, prediction_score_threshold = threshold, cells = ncol(object),
  clusters = length(ordered_ids), created_at = format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z"))
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
save_plot <- function(plot, paths) {
  Cairo::CairoTIFF(paths[[1]], width = 12, height = 10, units = "in", res = 600)
  tryCatch(print(plot), finally = grDevices::dev.off())
  ggsave(paths[[2]], plot = plot, width = 12, height = 10, device = grDevices::cairo_pdf, limitsize = FALSE)
}
plot_weighted <- DimPlot(object, reduction = "umap_harmony", group.by = weighted_column, raster = TRUE, pt.size = 0.3, alpha = 0.8) +
  ggtitle(paste0("Single-cell ", region, ": Xenium subcluster weighted consensus, resolution ", resolution_text)) +
  theme_classic(base_size = 12) + theme(plot.title = element_text(hjust = 0.5, face = "bold"))
plot_clusters <- DimPlot(object, reduction = "umap_harmony", group.by = cluster_id_column, label = TRUE, label.box = TRUE,
  raster = TRUE, pt.size = 0.3, alpha = 0.8) + ggtitle(paste0("Single-cell ", region, " clustering, resolution ", resolution_text)) +
  theme_classic(base_size = 12) + theme(plot.title = element_text(hjust = 0.5, face = "bold"))
save_plot(plot_weighted, weighted_plot_paths)
save_plot(plot_clusters, cluster_plot_paths)
write.csv(cluster_summary, summary_path, row.names = FALSE)
manifest <- data.frame(filename = basename(outputs), input_rds = normalizePath(input), output_rds = normalizePath(output_rds, mustWork = FALSE),
  region = region, resolution = resolution, threshold = threshold,
  note = c("Final RDS with selected cluster-level majority and score-weighted labels", "Per-cluster consensus metrics",
    "Weighted-consensus Harmony UMAP", "Weighted-consensus Harmony UMAP", "Selected-cluster Harmony UMAP",
    "Selected-cluster Harmony UMAP", "Consensus output manifest"), stringsAsFactors = FALSE)
write.csv(manifest, manifest_path, row.names = FALSE)
saveRDS(object, output_rds)
cat("Wrote final ", region, " cluster-consensus RDS: ", output_rds,
    "\nWrote cluster-consensus summary: ", summary_path, "\n", sep = "")
