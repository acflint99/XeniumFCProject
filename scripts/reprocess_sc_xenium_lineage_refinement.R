#!/usr/bin/env Rscript
# Reprocess a targeted broad-lineage single-cell subset before fine Xenium
# label transfer.  It creates a protected resolution grid for review only.

args <- commandArgs(trailingOnly = TRUE)
usage <- paste(
  "Usage: Rscript --max-ppsize=500000 scripts/reprocess_sc_xenium_lineage_refinement.R --lineage=NAME [--dry-run]",
  "Valid lineages: VZ_PURKINJE, VZ_GLIA_PROGENITOR, VZ_GABA, RL_GC_RL, RL_UBC.",
  "Uses the existing broad Xenium transfer only to select cells, then recomputes normalization,",
  "2,000 variable features, 30-PC PCA, sample_id Harmony, UMAP/neighbors, and a resolution grid.", sep = "\n")
if ("--help" %in% args) { cat(usage, "\n"); quit(save = "no") }
lineage_arg <- args[startsWith(args, "--lineage=")]
valid <- args == "--dry-run" | startsWith(args, "--lineage=")
if (length(lineage_arg) != 1L || any(!valid)) stop(usage)
lineage <- toupper(sub("^--lineage=", "", lineage_arg))
dry_run <- "--dry-run" %in% args

suppressPackageStartupMessages(library(here))
source(here("scripts", "R", "config.R"))
source(here("scripts", "R", "sc_xenium_lineage_contracts.R"))
contract <- sc_xenium_lineage_contract(lineage)
config <- load_pipeline_config()
input <- here("outputs", "references", "zluo_fetal_sc", "rds", "02_xenium5k_xenium_broad_labels.rds")
root <- here("outputs", "references", "zluo_fetal_sc", "lineage_refinement", tolower(lineage))
out_rds <- file.path(root, "rds", paste0("02_xenium5k_", tolower(lineage), "_reprocessed.rds"))
plot_dir <- file.path(root, "plots")
table_dir <- file.path(root, "tables")
resolutions <- c(0.2, 0.4, 0.6, 0.8, 1.0, 1.2)
umap_paths <- file.path(plot_dir, paste0("ZluoSC_", lineage, "_UMAP_Res", resolutions, ".tif"))
clustree_paths <- file.path(plot_dir, paste0("ZluoSC_", lineage, "_Clustree.", c("tif", "pdf")))
count_path <- file.path(table_dir, paste0("ZluoSC_", lineage, "_cluster_counts_by_resolution.csv"))
manifest_path <- file.path(table_dir, paste0("ZluoSC_", lineage, "_reprocess_manifest.csv"))
outputs <- c(out_rds, umap_paths, clustree_paths, count_path, manifest_path)
cat("Lineage:", lineage, "\nInput:", input, "\nOutput RDS:", out_rds, "\n")
if (!file.exists(input)) stop("Broad-transfer input is missing: ", input)
if (any(file.exists(outputs)) || dir.exists(root)) {
  stop("Refusing to overwrite existing lineage-refinement output(s): ", root)
}
if (dry_run) { cat("Dry run successful: input exists; no RDS was loaded.\n"); quit(save = "no") }

suppressPackageStartupMessages({ library(Seurat); library(harmony); library(Cairo); library(ggplot2) })
for (pkg in c("clustree", "ggraph")) if (!requireNamespace(pkg, quietly = TRUE)) stop("Missing project dependency: ", pkg)
source(here("scripts", "R", "regional_cluster_stability.R"))
# Fail before loading a multi-GB object if the active R package set cannot
# render a Clustree (a known ggplot2/ggraph compatibility point).
regional_stability_check_plot()
set.seed(as.integer(config$runtime$random_seed))
object <- readRDS(input)
if (!inherits(object, "Seurat") || !"RNA" %in% Assays(object)) stop("Input must be a Seurat object with RNA assay.")
if (anyDuplicated(Cells(object)) || !identical(rownames(object[[]]), Cells(object))) stop("Input has duplicate cell IDs or misaligned metadata.")
required <- c("xenium_predicted.id", "sample_id")
if (length(missing <- setdiff(required, colnames(object[[]])))) stop("Input lacks metadata: ", paste(missing, collapse = ", "))
keep <- Cells(object)[as.character(object$xenium_predicted.id) %in% contract$query_broad_labels]
if (!length(keep)) stop("No cells match lineage broad labels: ", paste(contract$query_broad_labels, collapse = ", "))
object <- subset(object, cells = keep)
if (length(unique(as.character(object$sample_id))) < 2L || anyNA(object$sample_id) || any(!nzchar(trimws(as.character(object$sample_id))))) stop("Lineage subset has invalid sample_id values for Harmony.")
object <- NormalizeData(object, normalization.method = "LogNormalize", scale.factor = 10000, verbose = FALSE)
object <- FindVariableFeatures(object, selection.method = "vst", nfeatures = 2000, verbose = FALSE)
object <- ScaleData(object, features = VariableFeatures(object), verbose = FALSE)
dims <- as.integer(config$regional_subsets$post_qc_dimensions_observed)
n_neighbors <- as.integer(config$regional_subsets$umap_neighbors_post_qc)
k <- as.integer(config$regional_subsets$neighbor_k_post_qc)
if ("pca" %in% Reductions(object)) object[["pca"]] <- NULL
object <- RunPCA(object, features = VariableFeatures(object), npcs = dims, seed.use = as.integer(config$runtime$random_seed), verbose = FALSE)
if ("harmony" %in% Reductions(object)) object[["harmony"]] <- NULL
object <- RunHarmony(object, group.by.vars = "sample_id", dims.use = seq_len(dims), reduction.save = "harmony", verbose = FALSE)
if ("umap_harmony" %in% Reductions(object)) object[["umap_harmony"]] <- NULL
object <- RunUMAP(object, reduction = "harmony", dims = seq_len(dims), n.neighbors = n_neighbors, reduction.name = "umap_harmony", seed.use = as.integer(config$runtime$random_seed), verbose = FALSE)
object <- FindNeighbors(object, reduction = "harmony", dims = seq_len(dims), k.param = k, verbose = FALSE)
object <- FindClusters(object, resolution = resolutions, algorithm = 1, verbose = FALSE)
resolution_columns <- paste0("RNA_snn_res.", resolutions)
if (length(missing <- setdiff(resolution_columns, colnames(object[[]])))) stop("Missing expected clustering columns: ", paste(missing, collapse = ", "))
dir.create(dirname(out_rds), recursive = TRUE, showWarnings = FALSE)
dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)
for (i in seq_along(resolutions)) {
  col <- resolution_columns[[i]]
  p <- DimPlot(object, reduction = "umap_harmony", group.by = col, label = TRUE, label.box = TRUE, raster = TRUE, pt.size = 0.35) +
    ggtitle(paste0("Single-cell ", lineage, ": Harmony UMAP, resolution ", resolutions[[i]])) + theme_classic()
  Cairo::CairoTIFF(umap_paths[[i]], width = 12, height = 10, units = "in", res = 600)
  tryCatch(print(p), finally = grDevices::dev.off())
}
tree <- regional_stability_tree(object[[]][, resolution_columns, drop = FALSE], prefix = "RNA_snn_res.") +
  ggtitle(paste0("Single-cell ", lineage, " resolution tree"))
Cairo::CairoTIFF(clustree_paths[[1]], width = 12, height = 9, units = "in", res = 600)
tryCatch(print(tree), finally = grDevices::dev.off())
ggsave(clustree_paths[[2]], tree, width = 12, height = 9, device = grDevices::cairo_pdf, limitsize = FALSE)
counts <- do.call(rbind, lapply(resolution_columns, function(col) {
  x <- as.data.frame(table(cluster = object[[col, drop = TRUE]]), stringsAsFactors = FALSE); names(x)[2] <- "cells"; x$resolution_column <- col; x
}))
write.csv(counts, count_path, row.names = FALSE)
object@misc[[paste0("lineage_refinement_", tolower(lineage))]] <- list(lineage = lineage, query_broad_labels = contract$query_broad_labels, source_rds = normalizePath(input), variable_features = 2000L, dimensions = dims, batch_variable = "sample_id", resolutions = resolutions, random_seed = as.integer(config$runtime$random_seed), created_at = format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z"))
saveRDS(object, out_rds)
write.csv(data.frame(lineage = lineage, output = basename(outputs), stringsAsFactors = FALSE), manifest_path, row.names = FALSE)
cat("Wrote reprocessed ", lineage, " object with ", ncol(object), " cells: ", out_rds, "\n", sep = "")
