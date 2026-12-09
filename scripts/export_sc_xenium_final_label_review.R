#!/usr/bin/env Rscript
# Read-only review-package export for final Xenium-informed single-cell labels.
# Every branch is exported independently so distinct clusters are never pooled
# merely because they share a final display label.

args <- commandArgs(trailingOnly = TRUE)
usage <- paste(
  "Usage: Rscript --max-ppsize=500000 scripts/export_sc_xenium_final_label_review.R",
  "       --lineage=NAME [--dry-run] [--overwrite]",
  "Valid lineages: VZ_PURKINJE, VZ_GLIA_PROGENITOR, VZ_GABA, RL_GC_RL, RL_UBC.",
  sep = "\n"
)
if ("--help" %in% args) { cat(usage, "\n"); quit(save = "no") }
option <- function(name) {
  hits <- args[startsWith(args, paste0(name, "="))]
  if (length(hits) != 1L) stop(usage)
  sub(paste0("^", name, "="), "", hits)
}
valid <- args %in% c("--dry-run", "--overwrite") | startsWith(args, "--lineage=")
if (any(!valid)) stop(usage)
lineage <- toupper(option("--lineage"))
dry_run <- "--dry-run" %in% args
overwrite <- "--overwrite" %in% args

suppressPackageStartupMessages(library(here))
source(here("scripts", "R", "config.R"))
source(here("scripts", "R", "sc_xenium_lineage_contracts.R"))
contract <- sc_xenium_lineage_contract(lineage)
config <- load_pipeline_config()
key <- tolower(lineage)
resolution <- switch(lineage,
  VZ_PURKINJE = "0.8", VZ_GLIA_PROGENITOR = "0.8", VZ_GABA = "0.8",
  RL_GC_RL = "0.4", RL_UBC = "0.4"
)

final_input <- here("outputs", "references", "zluo_fetal_sc", "final_subcluster_labels", "rds", "02_allgenes_final_subcluster_labels.rds")
branch_input <- here("outputs", "references", "zluo_fetal_sc", "lineage_refinement", key, "rds",
                     paste0("02_xenium5k_xenium_", key, "_subclusters_cluster_consensus_res", resolution, "_marker_annotated.rds"))
reference_input <- if (contract$region == "VZ") {
  here("outputs", "xenium", "vz", "06_subclusters", "rds", "Xenium_VZ_subclusters.rds")
} else {
  here("outputs", "xenium", "rl", "06_subclusters", "rds", "Xenium_RL_subclusters.rds")
}
out_dir <- here("outputs", "references", "zluo_fetal_sc", "final_subcluster_label_review", key)
stem <- paste0("ZluoSC_", lineage, "_FinalLabelReview")
outputs <- file.path(out_dir, c(
  paste0(stem, "_cluster_label_map.csv"),
  paste0(stem, "_final_label_counts_by_source.tsv"),
  paste0(stem, "_sc_top30_markers_by_cluster.csv"),
  paste0(stem, "_sc_top30_markers_by_final_label.csv"),
  paste0(stem, "_sc_canonical_marker_summary.csv"),
  paste0(stem, "_xenium_reference_top30_markers.csv"),
  paste0(stem, "_transfer_confidence_by_cluster.csv"),
  paste0(stem, "_transfer_score_means_by_cluster.csv"),
  paste0(stem, "_FinalLabels_UMAP.pdf"),
  paste0(stem, "_OriginalClusters_UMAP.pdf"),
  paste0(stem, "_CanonicalMarkers_DotPlot.pdf"),
  paste0(stem, "_manifest.csv")
))
inputs <- c(final_input = final_input, branch_input = branch_input, reference_input = reference_input)
cat("Lineage:", lineage, "\nFinal all-gene object:", final_input,
    "\nBranch object:", branch_input, "\nXenium reference:", reference_input,
    "\nReview package:", out_dir, "\n", sep = "")
if (any(!file.exists(inputs))) stop("Missing required input(s): ", paste(inputs[!file.exists(inputs)], collapse = ", "))
if ((dir.exists(out_dir) || any(file.exists(outputs))) && !overwrite) stop("Refusing to overwrite existing review package: ", out_dir)
if (dry_run) {
  cat("Dry run successful: all input paths exist; no RDS object was loaded.\nExpected outputs:\n",
      paste(outputs, collapse = "\n"), "\n", sep = "")
  quit(save = "no")
}
stage_dir <- paste0(out_dir, ".staging_", Sys.getpid())
if (dir.exists(stage_dir)) stop("Unexpected pre-existing staging directory: ", stage_dir)
dir.create(stage_dir, recursive = TRUE, showWarnings = FALSE)
on.exit(if (dir.exists(stage_dir)) unlink(stage_dir, recursive = TRUE, force = TRUE), add = TRUE)
# From this point forward all artifacts are created in staging. `outputs`
# deliberately becomes the staging path vector; its basenames remain the
# promised visible filenames and are published only after complete success.
outputs <- file.path(stage_dir, basename(outputs))

suppressPackageStartupMessages({ library(Seurat); library(Matrix); library(dplyr); library(ggplot2) })
source(here("scripts", "R", "subcluster_review_markers.R"))
validate <- function(object, name, assay) {
  if (!inherits(object, "Seurat") || !assay %in% Assays(object) || anyDuplicated(Cells(object)) || !identical(rownames(object[[]]), Cells(object))) {
    stop(name, " must be an aligned Seurat object containing assay ", assay, ".")
  }
}
write_tsv <- function(x, path) write.table(x, path, row.names = FALSE, quote = FALSE, sep = "\t")
get_data <- function(object, assay) {
  layers <- Layers(object[[assay]])
  layer <- if ("data" %in% layers) "data" else if ("counts" %in% layers) "counts" else stop("Assay ", assay, " has neither data nor counts layer.")
  GetAssayData(object, assay = assay, layer = layer)
}

final <- readRDS(final_input)
validate(final, "Final all-gene object", "RNA")
required_final <- c("xenium_final_subcluster_label", "xenium_final_label_source", "xenium_final_lineage_branch")
if (length(missing <- setdiff(required_final, colnames(final[[]])))) stop("Final all-gene object lacks: ", paste(missing, collapse = ", "))
branch_cells <- Cells(final)[as.character(final$xenium_final_lineage_branch) == lineage]
if (!length(branch_cells)) stop("Final all-gene object contains no cells for ", lineage, ".")
final <- subset(final, cells = branch_cells)
labels <- trimws(as.character(final$xenium_final_subcluster_label))
sources <- trimws(as.character(final$xenium_final_label_source))
if (anyNA(labels) || any(!nzchar(labels)) || anyNA(sources) || any(!nzchar(sources))) stop("Final label/source metadata is invalid.")

branch <- readRDS(branch_input)
validate(branch, "Marker-annotated branch object", "RNA")
prefix <- paste0("xenium_", key, "_")
cluster_column <- paste0(prefix, "cluster_id")
annotation_column <- paste0(prefix, "cluster_marker_annotation")
prediction_column <- paste0(prefix, "predicted.id")
score_max_column <- paste0(prefix, "prediction.score.max")
required_branch <- c(cluster_column, annotation_column, prediction_column, score_max_column)
if (length(missing <- setdiff(required_branch, colnames(branch[[]])))) stop("Branch object lacks: ", paste(missing, collapse = ", "))
if (!setequal(Cells(branch), Cells(final))) stop("Final all-gene branch cells and marker-annotated branch cells do not exactly match.")
branch_meta <- branch[[]][, required_branch, drop = FALSE]
branch_meta$cell_id <- rownames(branch_meta)
branch_meta$final_label <- labels[match(branch_meta$cell_id, Cells(final))]
branch_meta$final_source <- sources[match(branch_meta$cell_id, Cells(final))]
if (anyNA(branch_meta$final_label) || anyNA(branch_meta$final_source)) stop("Unable to join branch metadata to final all-gene labels.")
if (any(trimws(as.character(branch_meta[[annotation_column]])) != branch_meta$final_label)) stop("Final labels do not agree with marker-annotated branch labels.")
cluster_id <- as.character(branch_meta[[cluster_column]])
if (anyNA(cluster_id) || any(!nzchar(cluster_id))) stop("Branch cluster IDs are invalid.")

cluster_map <- branch_meta |>
  mutate(cluster_id = as.character(.data[[cluster_column]])) |>
  count(cluster_id, final_label, final_source, name = "cells") |>
  arrange(suppressWarnings(as.numeric(cluster_id)), cluster_id, desc(cells))
if (any(table(cluster_map$cluster_id) != 1L)) stop("A single retained branch cluster maps to multiple final labels; review separately before export.")
write.csv(cluster_map, outputs[[1]], row.names = FALSE)
counts <- branch_meta |>
  count(final_label, final_source, name = "cells") |>
  arrange(desc(cells), final_label)
write_tsv(counts, outputs[[2]])

# Cell-level score columns are preserved in the branch RDS.  Export both the
# mean score of every candidate label and the winner/runner-up margin per kept
# single-cell cluster, making poor or ambiguous transfers visible.
score_columns <- grep(paste0("^", prefix, "prediction[.]score[.]"), colnames(branch[[]]), value = TRUE)
if (length(score_columns) < 2L) stop("Branch object has fewer than two transfer-score columns.")
scores <- as.matrix(branch[[]][, score_columns, drop = FALSE])
storage.mode(scores) <- "double"
if (any(!is.finite(scores))) stop("Branch transfer-score columns contain non-finite values.")
score_names <- sub(paste0("^", prefix, "prediction[.]score[.]"), "", score_columns)
score_names <- gsub("[.]", " ", score_names)
colnames(scores) <- score_names
score_means <- do.call(rbind, lapply(sort(unique(cluster_id)), function(id) {
  keep <- which(cluster_id == id)
  data.frame(cluster_id = id, final_label = unique(branch_meta$final_label[keep]),
             final_source = unique(branch_meta$final_source[keep]), cells = length(keep),
             predicted_label = colnames(scores), mean_prediction_score = colMeans(scores[keep, , drop = FALSE]),
             stringsAsFactors = FALSE)
}))
write.csv(score_means, outputs[[8]], row.names = FALSE)
threshold <- as.numeric(config$label_transfer$prediction_score_threshold)
confidence <- do.call(rbind, lapply(sort(unique(cluster_id)), function(id) {
  keep <- which(cluster_id == id)
  means <- colMeans(scores[keep, , drop = FALSE]); ranked <- order(means, decreasing = TRUE)
  max_scores <- as.numeric(branch_meta[[score_max_column]][keep])
  data.frame(cluster_id = id, final_label = unique(branch_meta$final_label[keep]),
             final_source = unique(branch_meta$final_source[keep]), cells = length(keep),
             cell_prediction_mode = names(sort(table(as.character(branch_meta[[prediction_column]][keep])), decreasing = TRUE))[[1]],
             score_winner = names(means)[ranked[[1]]], score_winner_mean = means[ranked[[1]]],
             score_runner_up = names(means)[ranked[[2]]], score_runner_up_mean = means[ranked[[2]]],
             top2_mean_score_margin = means[ranked[[1]]] - means[ranked[[2]]],
             mean_prediction_score_max = mean(max_scores), median_prediction_score_max = median(max_scores),
             fraction_cells_score_ge_threshold = mean(max_scores >= threshold), stringsAsFactors = FALSE)
}))
write.csv(confidence, outputs[[7]], row.names = FALSE)

# Export single-cell markers both by retained cluster and by final label.  The
# branch-level table prevents two distinct clusters from being hidden by one
# shared label.  Each identity is downsampled reproducibly for feasibility.
set.seed(as.integer(config$runtime$random_seed))
final$review_cluster_id <- factor(cluster_id[match(Cells(final), branch_meta$cell_id)], levels = sort(unique(cluster_id)))
if (anyNA(final$review_cluster_id)) stop("Final all-gene branch subset has cells without a retained branch cluster ID.")
Idents(final) <- "review_cluster_id"
marker_object <- subset(final, downsample = 500)
marker_object$review_final_label <- factor(as.character(marker_object$xenium_final_subcluster_label), levels = unique(cluster_map$final_label))
Idents(marker_object) <- "review_cluster_id"
markers_by_cluster <- FindAllMarkers(marker_object, only.pos = TRUE, min.pct = .10, logfc.threshold = .10,
                                     max.cells.per.ident = 500, random.seed = as.integer(config$runtime$random_seed), verbose = FALSE)
if (!nrow(markers_by_cluster)) stop("No positive markers found by retained branch cluster.")
markers_by_cluster <- markers_by_cluster |>
  group_by(cluster) |> slice_max(n = 30, order_by = avg_log2FC, with_ties = FALSE) |> ungroup() |>
  left_join(cluster_map |> transmute(cluster = cluster_id, final_label, final_source, cells_in_cluster = cells), by = "cluster")
write.csv(markers_by_cluster, outputs[[3]], row.names = FALSE)
Idents(marker_object) <- "review_final_label"
markers_by_label <- FindAllMarkers(marker_object, only.pos = TRUE, min.pct = .10, logfc.threshold = .10,
                                   max.cells.per.ident = 500, random.seed = as.integer(config$runtime$random_seed), verbose = FALSE)
if (!nrow(markers_by_label)) stop("No positive markers found by final label.")
markers_by_label <- markers_by_label |>
  group_by(cluster) |> slice_max(n = 30, order_by = avg_log2FC, with_ties = FALSE) |> ungroup() |>
  rename(final_label = cluster)
write.csv(markers_by_label, outputs[[4]], row.names = FALSE)

# Canonical panel summaries are calculated directly from the all-gene RNA data
# and report both average log-normalized expression and percent-positive cells.
canonical_sets <- if (contract$region == "VZ") vz_focused_review_markers else rl_focused_review_markers
if ("Erythroid*" %in% unique(labels)) canonical_sets$Erythroid <- c("GYPA", "HBG1", "HBZ", "SLC4A1")
if ("Brainstem*" %in% unique(labels)) canonical_sets$Brainstem <- c("HOXB4", "PRDM6", "MAB21L2", "SOX8", "CNTN2", "HEY1")
canonical <- stack(canonical_sets)
names(canonical) <- c("gene", "marker_group")
canonical <- unique(canonical[canonical$gene %in% rownames(final[["RNA"]]), , drop = FALSE])
if (!nrow(canonical)) stop("No canonical review markers occur in final RNA assay.")
expression <- get_data(final, "RNA")[canonical$gene, , drop = FALSE]
canonical_summary <- do.call(rbind, lapply(sort(unique(labels)), function(label) {
  cells <- which(labels == label)
  data.frame(final_label = label, cells = length(cells), canonical,
             average_expression = as.numeric(Matrix::rowMeans(expression[, cells, drop = FALSE])),
             pct_expressing = as.numeric(Matrix::rowMeans(expression[, cells, drop = FALSE] > 0)) * 100,
             stringsAsFactors = FALSE)
}))
write.csv(canonical_summary, outputs[[5]], row.names = FALSE)

# Original regional Xenium markers provide a direct reference-to-query review.
reference <- readRDS(reference_input)
validate(reference, "Xenium regional reference", "Xenium")
reference_labels <- trimws(as.character(reference[[contract$reference_label_column, drop = TRUE]]))
keep_reference <- Cells(reference)[reference_labels %in% contract$reference_labels]
if (!length(keep_reference)) stop("No reference cells match the lineage contract.")
reference <- subset(reference, cells = keep_reference)
reference_labels <- trimws(as.character(reference[[contract$reference_label_column, drop = TRUE]]))
Idents(reference) <- reference_labels
set.seed(as.integer(config$runtime$random_seed))
reference_markers <- FindAllMarkers(subset(reference, downsample = 500), assay = "Xenium", only.pos = TRUE,
                                    min.pct = .10, logfc.threshold = .10, max.cells.per.ident = 500,
                                    random.seed = as.integer(config$runtime$random_seed), verbose = FALSE)
if (!nrow(reference_markers)) stop("No positive Xenium reference markers were found.")
reference_markers <- reference_markers |>
  group_by(cluster) |> slice_max(n = 30, order_by = avg_log2FC, with_ties = FALSE) |> ungroup() |>
  rename(reference_label = cluster)
write.csv(reference_markers, outputs[[6]], row.names = FALSE)

# Readable PDF figures complement the tables and retain the original cluster
# IDs separately from final labels.
reduction <- if ("umap" %in% Reductions(final)) "umap" else if ("umap_harmony" %in% Reductions(final)) "umap_harmony" else stop("Final all-gene object lacks UMAP reduction.")
final$review_final_label <- factor(labels, levels = unique(cluster_map$final_label))
final$review_cluster_id <- factor(cluster_id[match(Cells(final), branch_meta$cell_id)], levels = sort(unique(cluster_id)))
p_final <- DimPlot(final, reduction = reduction, group.by = "review_final_label", raster = TRUE, pt.size = .65, alpha = 1) +
  ggtitle(paste0("Single-cell ", lineage, ": final Xenium-informed labels")) + theme_classic(base_size = 12) + theme(plot.title = element_text(hjust = .5, face = "bold"))
p_cluster <- DimPlot(final, reduction = reduction, group.by = "review_cluster_id", raster = TRUE, pt.size = .65, alpha = 1, label = TRUE, repel = TRUE) +
  ggtitle(paste0("Single-cell ", lineage, ": retained clusters before label grouping")) + theme_classic(base_size = 12) + theme(plot.title = element_text(hjust = .5, face = "bold"))
ggsave(outputs[[9]], p_final, width = 13, height = 10, device = grDevices::cairo_pdf, limitsize = FALSE)
ggsave(outputs[[10]], p_cluster, width = 13, height = 10, device = grDevices::cairo_pdf, limitsize = FALSE)
available_sets <- split(canonical$gene, canonical$marker_group)
dot_object <- marker_object
dot_object$review_final_label <- factor(as.character(dot_object$review_final_label), levels = rev(levels(marker_object$review_final_label)))
Idents(dot_object) <- "review_final_label"
p_dot <- workflow_dotplot(dot_object, features = available_sets, assay = "RNA", cols = c("grey90", "red"), cluster.idents = FALSE) +
  RotatedAxis() + scale_y_discrete(limits = rev(levels(marker_object$review_final_label)), drop = FALSE) +
  ggtitle(paste0("Canonical Xenium subcluster markers: ", lineage)) + theme_classic(base_size = 10)
ggsave(outputs[[11]], p_dot, width = max(14, 3 + .32 * length(unique(canonical$gene))), height = max(8, 4 + .4 * length(unique(labels))), device = grDevices::cairo_pdf, limitsize = FALSE)

manifest <- data.frame(filename = basename(outputs), lineage = lineage, resolution = resolution,
                       final_allgene_input = normalizePath(final_input), branch_input = normalizePath(branch_input),
                       xenium_reference_input = normalizePath(reference_input), random_seed = as.integer(config$runtime$random_seed),
                       marker_cells_per_identity = 500, stringsAsFactors = FALSE)
write.csv(manifest, outputs[[12]], row.names = FALSE)

# Publish only after every expected artifact was written successfully.
if (!all(file.exists(outputs))) stop("Failed to create the complete review package.")
if (dir.exists(out_dir)) unlink(out_dir, recursive = TRUE, force = TRUE)
if (!file.rename(stage_dir, out_dir)) stop("Unable to publish review package.")
cat("Wrote final-label review package for ", lineage, " to: ", out_dir, "\n", sep = "")
