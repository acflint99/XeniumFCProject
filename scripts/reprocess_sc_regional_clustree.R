#!/usr/bin/env Rscript
# Reprocess broad-label-selected single-cell VZ/RL subsets with the active
# Xenium regional workflow and render a Clustree for resolution review.
# Expected HPC runtime: 0.5-3 h/task, low confidence (subset size/I-O driven).

args <- commandArgs(trailingOnly = TRUE)
usage <- paste(
  "Usage: Rscript --max-ppsize=500000 scripts/reprocess_sc_regional_clustree.R --region=VZ|RL [--repeats=5] [--fraction=0.8] [--dry-run]",
  "",
  "Selects cells by transferred Xenium broad label; runs LogNormalize, 2,000",
  "variable features, scaling, 30-PC PCA, sample_id Harmony, Harmony UMAP/neighbors,",
  "and Louvain clustering at 0.2,0.4,0.5,0.6,0.8,1.0,1.2. No resolution is chosen automatically.",
  sep = "\n"
)
if ("--help" %in% args) { cat(usage, "\n"); quit(save = "no") }
option <- function(name, default) {
  hit <- args[startsWith(args, paste0(name, "="))]
  if (length(hit) > 1L) stop("Repeated option: ", name)
  if (!length(hit)) return(default)
  sub(paste0("^", name, "="), "", hit)
}
region_arg <- args[startsWith(args, "--region=")]
valid_args <- args == "--dry-run" | startsWith(args, "--region=") |
  startsWith(args, "--repeats=") | startsWith(args, "--fraction=")
if (length(region_arg) != 1L || any(!valid_args)) stop(usage)
region <- toupper(sub("^--region=", "", region_arg))
if (!region %in% c("VZ", "RL")) stop(usage)
dry_run <- "--dry-run" %in% args
repeats <- suppressWarnings(as.integer(option("--repeats", "5")))
fraction <- suppressWarnings(as.numeric(option("--fraction", "0.8")))
if (length(repeats) != 1L || is.na(repeats) || repeats < 2L || repeats > 100L) {
  stop("--repeats must be an integer from 2 to 100.")
}
if (length(fraction) != 1L || !is.finite(fraction) || fraction <= 0 || fraction >= 1) {
  stop("--fraction must be strictly between 0 and 1.")
}

suppressPackageStartupMessages(library(here))
source(here("scripts", "R", "config.R"))
config <- load_pipeline_config()
region_key <- tolower(region)
input_path <- here("outputs", "references", "zluo_fetal_sc", "rds", "02_xenium5k_xenium_broad_labels.rds")
root <- here("outputs", "references", "zluo_fetal_sc", "regional", region_key)
rds_path <- file.path(root, "rds", paste0("02_xenium5k_", region_key, "_reprocessed_clustree.rds"))
plot_dir <- file.path(root, "plots")
table_dir <- file.path(root, "tables")
resolutions <- c(0.2, 0.4, 0.5, 0.6, 0.8, 1.0, 1.2)
umap_paths <- file.path(plot_dir, paste0("ZluoSC_", region, "_UMAP_Res_", resolutions, ".tif"))
clustree_paths <- file.path(plot_dir, c(
  paste0("ZluoSC_", region, "_Clustree.pdf"),
  paste0("ZluoSC_", region, "_Clustree.tif")
))
cluster_counts_path <- file.path(table_dir, paste0("ZluoSC_", region, "_cluster_counts_by_resolution.csv"))
stability_paths <- c(
  file.path(plot_dir, paste0("ZluoSC_", region, "_ClusterStability.pdf")),
  file.path(table_dir, paste0("ZluoSC_", region, "_cluster_recovery_by_repeat.csv")),
  file.path(table_dir, paste0("ZluoSC_", region, "_cluster_stability_by_resolution.csv"))
)
output_paths <- c(rds_path, umap_paths, clustree_paths, cluster_counts_path, stability_paths)
cat("Region:", region, "\nInput:", input_path, "\nOutput RDS:", rds_path, "\n")
if (!file.exists(input_path)) stop("Broad-transfer input is missing: ", input_path)
if (dry_run) {
  cat("Dry run successful: input path exists; no RDS was loaded.\n")
  quit(save = "no")
}
existing <- output_paths[file.exists(output_paths)]
if (length(existing)) stop("Refusing to overwrite existing output(s):\n- ", paste(existing, collapse = "\n- "))

suppressPackageStartupMessages({
  library(Seurat)
  library(harmony)
  library(Cairo)
  library(ggplot2)
  library(dplyr)
})
for (package_name in c("clustree", "ggraph")) {
  if (!requireNamespace(package_name, quietly = TRUE)) stop("Missing project dependency: ", package_name)
}
source(here("scripts", "R", "regional_cluster_stability.R"))
set.seed(as.integer(config$runtime$random_seed))
object <- readRDS(input_path)
if (!inherits(object, "Seurat") || !"RNA" %in% Assays(object)) stop("Input must be a Seurat object with RNA assay.")
DefaultAssay(object) <- "RNA"
required_metadata <- c("xenium_predicted.id", "sample_id")
missing_metadata <- setdiff(required_metadata, colnames(object[[]]))
if (length(missing_metadata)) stop("Input lacks required metadata: ", paste(missing_metadata, collapse = ", "))
if (anyDuplicated(Cells(object)) || !identical(rownames(object[[]]), Cells(object))) {
  stop("Input has duplicate cell IDs or misaligned metadata.")
}
broad_labels <- unlist(
  if (region == "VZ") config$regional_subsets$vz_broad_labels else config$regional_subsets$rl_broad_labels,
  use.names = FALSE
)
keep <- Cells(object)[as.character(object$xenium_predicted.id) %in% broad_labels]
if (!length(keep)) stop("No cells match the configured ", region, " broad labels: ", paste(broad_labels, collapse = ", "))
object <- subset(object, cells = keep)
if (length(unique(as.character(object$sample_id))) < 2L) {
  stop("Regional single-cell subset has fewer than two sample_id values; Harmony cannot be meaningfully run.")
}
if (anyNA(object$sample_id) || any(!nzchar(trimws(as.character(object$sample_id))))) {
  stop("Regional single-cell subset has missing or blank sample_id values.")
}

# Match the active Xenium regional integration workflow; no prior reductions or
# graphs are reused after subsetting. LogNormalize is cell-wise and preserves
# the existing raw counts while recomputing normalized data for this subset.
object <- NormalizeData(object, normalization.method = "LogNormalize", scale.factor = 10000, verbose = FALSE)
object <- FindVariableFeatures(object, selection.method = "vst", nfeatures = 2000, verbose = FALSE)
object <- ScaleData(object, features = VariableFeatures(object), verbose = FALSE)
dimensions <- as.integer(config$regional_subsets$post_qc_dimensions_observed)
umap_neighbors <- as.integer(config$regional_subsets$umap_neighbors_post_qc)
neighbor_k <- as.integer(config$regional_subsets$neighbor_k_post_qc)
if (anyNA(c(dimensions, umap_neighbors, neighbor_k)) || dimensions < 2L ||
    umap_neighbors < 2L || neighbor_k < 2L) {
  stop("Invalid configured regional dimensions, UMAP neighbors, or graph k.")
}
object[["pca"]] <- NULL
object <- RunPCA(object, features = VariableFeatures(object), npcs = dimensions,
                 seed.use = as.integer(config$runtime$random_seed), verbose = FALSE)
object[["harmony"]] <- NULL
object <- RunHarmony(object, group.by.vars = "sample_id", dims.use = seq_len(dimensions),
                     reduction.save = "harmony", verbose = FALSE)
object[["umap_harmony"]] <- NULL
object <- RunUMAP(object, reduction = "harmony", dims = seq_len(dimensions), n.neighbors = umap_neighbors,
                  reduction.name = "umap_harmony",
                  seed.use = as.integer(config$runtime$random_seed), verbose = FALSE)
object <- FindNeighbors(object, reduction = "harmony", dims = seq_len(dimensions),
                        k.param = neighbor_k, verbose = FALSE)
object <- FindClusters(object, resolution = resolutions, algorithm = 1, verbose = FALSE)
assay_prefix <- DefaultAssay(object)
resolution_columns <- paste0(assay_prefix, "_snn_res.", resolutions)
missing_columns <- setdiff(resolution_columns, colnames(object[[]]))
if (length(missing_columns)) stop("Missing expected resolution columns: ", paste(missing_columns, collapse = ", "))

dir.create(dirname(rds_path), recursive = TRUE, showWarnings = FALSE)
dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)
for (i in seq_along(resolutions)) {
  resolution <- resolutions[[i]]
  column <- resolution_columns[[i]]
  values <- as.character(object[[column, drop = TRUE]])
  levels_ordered <- as.character(sort(unique(as.numeric(values))))
  object[[column]] <- factor(values, levels = levels_ordered)
  plot <- DimPlot(object, reduction = "umap_harmony", group.by = column, label = TRUE,
                  label.box = TRUE, label.size = 4, raster = TRUE, pt.size = 0.4, alpha = 0.8) +
    ggtitle(paste0("Single-cell ", region, " subset: Harmony UMAP, resolution ", resolution)) +
    theme_classic() + theme(plot.title = element_text(hjust = 0.5, face = "bold"))
  Cairo::CairoTIFF(umap_paths[[i]], width = 10, height = 8, units = "in", res = 600)
  tryCatch(print(plot), finally = grDevices::dev.off())
}
assignments <- object[[]][, resolution_columns, drop = FALSE]
tree <- regional_stability_tree(assignments, prefix = paste0(assay_prefix, "_snn_res.")) +
  ggplot2::ggtitle(paste0("Single-cell ", region, " subset: clustering resolution tree"))
ggplot2::ggsave(clustree_paths[[1]], tree, width = 12, height = 9, device = grDevices::cairo_pdf)
Cairo::CairoTIFF(clustree_paths[[2]], width = 12, height = 9, units = "in", res = 600)
tryCatch(print(tree), finally = grDevices::dev.off())
cluster_counts <- do.call(rbind, lapply(resolution_columns, function(column) {
  counts <- as.data.frame(table(cluster = object[[column, drop = TRUE]]), stringsAsFactors = FALSE)
  names(counts)[[2]] <- "cells"
  counts$resolution_column <- column
  counts
}))
write.csv(cluster_counts, cluster_counts_path, row.names = FALSE)

# Match the active Xenium resolution-review diagnostic: strata-preserving cell
# subsampling, graph reconstruction in the fixed full-data Harmony space, and
# best-match Jaccard recovery for every cluster/resolution. This assesses graph
# and partition robustness, not biological replication or label-transfer score.
sample_ids <- as.character(object$sample_id)
labels <- lapply(object[[]][, resolution_columns, drop = FALSE], as.character)
names(labels) <- resolution_columns
embedding <- Embeddings(object, reduction = "harmony")[, seq_len(dimensions), drop = FALSE]
recovery <- vector("list", repeats * length(resolutions))
index <- 0L
for (repeat_id in seq_len(repeats)) {
  seed <- as.integer(config$runtime$random_seed) + repeat_id
  retained <- regional_stability_sample(sample_ids, fraction = fraction, seed = seed)
  if (length(retained) <= neighbor_k || length(retained) == length(sample_ids)) {
    stop("Regional stability subset is too small for graph construction, or retained every cell.")
  }
  message("Regional stability ", region, ": repeat ", repeat_id, "/", repeats,
          "; retained cells=", length(retained))
  graph <- Seurat::FindNeighbors(
    embedding[retained, , drop = FALSE], k.param = neighbor_k,
    compute.SNN = TRUE, return.neighbor = FALSE, verbose = FALSE
  )$snn
  if (is.null(graph) || !identical(rownames(graph), Cells(object)[retained])) {
    stop("Stability graph cell order changed during neighbor construction.")
  }
  for (i in seq_along(resolutions)) {
    clustered <- Seurat::FindClusters(
      graph, resolution = resolutions[[i]], algorithm = 1, random.seed = seed, verbose = FALSE
    )
    recovered <- as.character(clustered[[1]])
    if (!identical(rownames(clustered), Cells(object)[retained])) {
      stop("Stability clustering cell order changed.")
    }
    index <- index + 1L
    result <- regional_stability_jaccard(
      labels[[i]][retained], recovered, sort(unique(labels[[i]]))
    )
    result$repeat_id <- repeat_id
    result$seed <- seed
    result$resolution <- resolutions[[i]]
    recovery[[index]] <- result
  }
}
recovery <- do.call(rbind, recovery)
write.csv(recovery, stability_paths[[2]], row.names = FALSE)
stability_summary <- do.call(rbind, lapply(resolutions, function(resolution) {
  rows <- recovery[recovery$resolution == resolution, , drop = FALSE]
  measured <- is.finite(rows$jaccard)
  data.frame(
    resolution = resolution,
    clusters = length(unique(rows$cluster)),
    mean_cluster_jaccard = if (any(measured)) mean(rows$jaccard[measured]) else NA_real_,
    median_cluster_jaccard = if (any(measured)) median(rows$jaccard[measured]) else NA_real_,
    minimum_cluster_jaccard = if (any(measured)) min(rows$jaccard[measured]) else NA_real_,
    cell_weighted_jaccard = if (any(measured)) weighted.mean(rows$jaccard[measured], rows$retained_cells[measured]) else NA_real_,
    absent_cluster_repeat_pairs = sum(!measured),
    stringsAsFactors = FALSE
  )
}))
write.csv(stability_summary, stability_paths[[3]], row.names = FALSE)
stability_plot <- ggplot(recovery, aes(x = cluster, y = jaccard)) +
  geom_boxplot(outlier.shape = NA, na.rm = TRUE) +
  geom_point(position = position_jitter(width = 0.12, height = 0,
                                         seed = as.integer(config$runtime$random_seed)),
             alpha = 0.4, size = 0.7, na.rm = TRUE) +
  facet_wrap(~resolution, scales = "free_x", ncol = 1) +
  coord_cartesian(ylim = c(0, 1)) + theme_bw() +
  labs(title = paste0("Single-cell ", region, " cluster recovery on stratified subsamples"),
       subtitle = paste0(repeats, " repeats; ", fraction * 100, "% of cells retained per sample"),
       x = "Full-data cluster", y = "Best-match Jaccard")
ggsave(stability_paths[[1]], stability_plot, width = 12, height = 3 * length(resolutions),
       device = grDevices::cairo_pdf, limitsize = FALSE)
object@misc[[paste0("regional_", region_key, "_clustree")]] <- list(
  source_rds = normalizePath(input_path), region = region, broad_labels = broad_labels,
  batch_variable = "sample_id", variable_features = 2000L, pca_dimensions = dimensions,
  harmony_dimensions = dimensions, umap_neighbors = umap_neighbors, neighbor_k = neighbor_k,
  resolutions = resolutions, clustering_algorithm = 1L, stability_repeats = repeats,
  stability_fraction = fraction,
  random_seed = as.integer(config$runtime$random_seed), created_at = format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")
)
saveRDS(object, rds_path)
cat("Wrote reprocessed ", region, " single-cell subset: ", rds_path,
    "\nReview Clustree before interpreting any one cluster resolution as preferred.\n", sep = "")
