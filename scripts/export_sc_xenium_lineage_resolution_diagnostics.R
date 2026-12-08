#!/usr/bin/env Rscript
# Read-only resolution-stability diagnostics for completed single-cell lineage
# refinements.  It does not alter RDS objects or rerun Xenium label transfer.

args <- commandArgs(trailingOnly = TRUE)
usage <- paste(
  "Usage: Rscript --max-ppsize=500000 scripts/export_sc_xenium_lineage_resolution_diagnostics.R",
  "       --lineage=NAME [--repeats=5] [--fraction=0.8] [--dry-run]",
  "Exports resolution-specific cluster sizes and repeated, sample-stratified",
  "Jaccard recovery statistics for review. Valid lineages are defined in",
  "scripts/R/sc_xenium_lineage_contracts.R.", sep = "\n"
)
if ("--help" %in% args) { cat(usage, "\n"); quit(save = "no") }
option <- function(name, default) {
  hits <- args[startsWith(args, paste0(name, "="))]
  if (length(hits) > 1L) stop("Repeated option: ", name)
  if (!length(hits)) return(default)
  value <- sub(paste0("^", name, "="), "", hits)
  if (!nzchar(value)) stop("Empty option: ", name)
  value
}
lineage_arg <- args[startsWith(args, "--lineage=")]
valid <- args == "--dry-run" | startsWith(args, "--lineage=") |
  startsWith(args, "--repeats=") | startsWith(args, "--fraction=")
if (length(lineage_arg) != 1L || any(!valid)) stop(usage)
lineage <- toupper(sub("^--lineage=", "", lineage_arg))
repeats <- suppressWarnings(as.integer(option("--repeats", "5")))
fraction <- suppressWarnings(as.numeric(option("--fraction", "0.8")))
dry_run <- "--dry-run" %in% args
if (is.na(repeats) || repeats < 2L || repeats > 100L) stop("--repeats must be an integer from 2 to 100.")
if (!is.finite(fraction) || fraction <= 0 || fraction >= 1) stop("--fraction must be strictly between zero and one.")

suppressPackageStartupMessages(library(here))
source(here("scripts", "R", "config.R"))
source(here("scripts", "R", "sc_xenium_lineage_contracts.R"))
source(here("scripts", "R", "regional_cluster_stability.R"))
contract <- sc_xenium_lineage_contract(lineage)
config <- load_pipeline_config()
key <- tolower(lineage)
input <- here("outputs", "references", "zluo_fetal_sc", "lineage_refinement", key,
              "rds", paste0("02_xenium5k_", key, "_reprocessed.rds"))
out_dir <- here("outputs", "references", "zluo_fetal_sc", "lineage_refinement", key,
                "resolution_diagnostics")
stem <- paste0("ZluoSC_", lineage)
recovery_path <- file.path(out_dir, paste0(stem, "_cluster_recovery_by_repeat.csv"))
summary_path <- file.path(out_dir, paste0(stem, "_cluster_stability_by_resolution.csv"))
sizes_path <- file.path(out_dir, paste0(stem, "_cluster_sizes_by_resolution.csv"))
plot_paths <- file.path(out_dir, paste0(stem, "_ClusterStability.", c("pdf", "tif")))
manifest_path <- file.path(out_dir, paste0(stem, "_resolution_diagnostic_manifest.csv"))
outputs <- c(recovery_path, summary_path, sizes_path, plot_paths, manifest_path)
cat("Lineage:", lineage, "\nInput:", input, "\nOutput directory:", out_dir, "\n")
if (!file.exists(input)) stop("Reprocessed lineage RDS is missing: ", input)
if (dir.exists(out_dir) || any(file.exists(outputs))) stop("Refusing to overwrite existing resolution diagnostics: ", out_dir)
if (dry_run) {
  cat("Dry run successful: input exists; no RDS was loaded.\nExpected outputs:\n",
      paste(outputs, collapse = "\n"), "\n", sep = "")
  quit(save = "no")
}

suppressPackageStartupMessages({ library(Seurat); library(Cairo); library(ggplot2) })
object <- readRDS(input)
if (!inherits(object, "Seurat") || !"harmony" %in% Reductions(object)) stop("Input must be a reprocessed Seurat object with Harmony reduction.")
if (anyDuplicated(Cells(object)) || !identical(rownames(object[[]]), Cells(object))) stop("Input has duplicate cell IDs or misaligned metadata.")
if (!"sample_id" %in% colnames(object[[]])) stop("Input lacks sample_id required for stratified sampling.")
sample_ids <- as.character(object$sample_id)
if (anyNA(sample_ids) || any(!nzchar(trimws(sample_ids))) || length(unique(sample_ids)) < 2L) stop("sample_id is invalid for Harmony stability diagnostics.")
resolutions <- c(0.2, 0.4, 0.6, 0.8, 1.0, 1.2)
resolution_columns <- paste0("RNA_snn_res.", resolutions)
if (length(missing <- setdiff(resolution_columns, colnames(object[[]])))) stop("Input lacks expected clustering columns: ", paste(missing, collapse = ", "))
dims <- as.integer(config$regional_subsets$post_qc_dimensions_observed)
k <- as.integer(config$regional_subsets$neighbor_k_post_qc)
embedding <- Embeddings(object, reduction = "harmony")
if (!identical(rownames(embedding), Cells(object)) || ncol(embedding) < dims || any(!is.finite(embedding[, seq_len(dims), drop = FALSE]))) stop("Harmony embedding is invalid or has fewer than configured dimensions.")
labels <- lapply(object[[]][, resolution_columns, drop = FALSE], as.character)
names(labels) <- resolution_columns
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

cluster_sizes <- do.call(rbind, lapply(seq_along(resolutions), function(i) {
  table_i <- as.data.frame(table(cluster = labels[[i]]), stringsAsFactors = FALSE)
  names(table_i)[[2]] <- "cells"
  table_i$resolution <- resolutions[[i]]
  table_i
}))
cluster_sizes <- cluster_sizes[, c("resolution", "cluster", "cells")]
write.csv(cluster_sizes, sizes_path, row.names = FALSE)

results <- vector("list", repeats * length(resolutions))
index <- 0L
for (repeat_id in seq_len(repeats)) {
  seed <- as.integer(config$runtime$random_seed) + repeat_id
  retained <- regional_stability_sample(sample_ids, fraction = fraction, seed = seed)
  if (length(retained) <= k || length(retained) == length(sample_ids)) stop("Invalid retained-cell subset for graph reconstruction.")
  message("Lineage stability ", lineage, ": repeat ", repeat_id, "/", repeats, "; retained cells=", length(retained))
  graph <- Seurat::FindNeighbors(embedding[retained, seq_len(dims), drop = FALSE], k.param = k,
                                 compute.SNN = TRUE, return.neighbor = FALSE, verbose = FALSE)$snn
  if (is.null(graph) || !identical(rownames(graph), Cells(object)[retained])) stop("Stability graph cell order changed.")
  for (i in seq_along(resolutions)) {
    clustered <- Seurat::FindClusters(graph, resolution = resolutions[[i]], algorithm = 1,
                                      random.seed = seed, verbose = FALSE)
    if (!identical(rownames(clustered), Cells(object)[retained])) stop("Stability clustering cell order changed.")
    index <- index + 1L
    recovered <- regional_stability_jaccard(labels[[i]][retained], as.character(clustered[[1]]), sort(unique(labels[[i]])))
    recovered$repeat_id <- repeat_id
    recovered$seed <- seed
    recovered$resolution <- resolutions[[i]]
    results[[index]] <- recovered
  }
}
recovery <- do.call(rbind, results)
write.csv(recovery, recovery_path, row.names = FALSE)
summary <- do.call(rbind, lapply(resolutions, function(resolution) {
  rows <- recovery[recovery$resolution == resolution, , drop = FALSE]
  measured <- is.finite(rows$jaccard)
  data.frame(
    lineage = lineage, resolution = resolution,
    clusters = length(unique(rows$cluster)),
    mean_cluster_jaccard = if (any(measured)) mean(rows$jaccard[measured]) else NA_real_,
    median_cluster_jaccard = if (any(measured)) median(rows$jaccard[measured]) else NA_real_,
    minimum_cluster_jaccard = if (any(measured)) min(rows$jaccard[measured]) else NA_real_,
    cell_weighted_jaccard = if (any(measured)) weighted.mean(rows$jaccard[measured], rows$retained_cells[measured]) else NA_real_,
    absent_cluster_repeat_pairs = sum(!measured),
    stringsAsFactors = FALSE
  )
}))
write.csv(summary, summary_path, row.names = FALSE)
stability_plot <- ggplot(recovery, aes(x = cluster, y = jaccard)) +
  geom_boxplot(outlier.shape = NA, na.rm = TRUE) +
  geom_point(position = position_jitter(width = 0.12, height = 0, seed = as.integer(config$runtime$random_seed)),
             alpha = 0.4, size = 0.7, na.rm = TRUE) +
  facet_wrap(~resolution, scales = "free_x", ncol = 1) +
  coord_cartesian(ylim = c(0, 1)) + theme_bw() +
  labs(title = paste0("Single-cell ", lineage, " cluster recovery on stratified subsamples"),
       subtitle = paste0(repeats, " repeats; ", fraction * 100, "% of cells retained per sample"),
       x = "Full-data cluster", y = "Best-match Jaccard")
ggsave(plot_paths[[1]], stability_plot, width = 12, height = 3 * length(resolutions),
       device = grDevices::cairo_pdf, limitsize = FALSE)
Cairo::CairoTIFF(plot_paths[[2]], width = 12, height = 3 * length(resolutions), units = "in", res = 600)
tryCatch(print(stability_plot), finally = grDevices::dev.off())
manifest <- data.frame(filename = basename(outputs), lineage = lineage, input_rds = normalizePath(input),
                       repeats = repeats, retained_fraction = fraction, dimensions = dims, neighbor_k = k,
                       stringsAsFactors = FALSE)
write.csv(manifest, manifest_path, row.names = FALSE)
cat("Wrote resolution diagnostics for ", lineage, " to: ", out_dir, "\n", sep = "")
