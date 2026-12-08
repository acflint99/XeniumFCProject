#!/usr/bin/env Rscript
# Restricted-reference fine-label transfer for a reprocessed single-cell lineage.

args <- commandArgs(trailingOnly = TRUE)
usage <- paste("Usage: Rscript --max-ppsize=500000 scripts/transfer_xenium_lineage_subclusters_to_sc.R --lineage=NAME [--dry-run]", "Valid lineages: VZ_PURKINJE, VZ_GLIA_PROGENITOR, VZ_GABA, RL_GC_RL, RL_UBC.", sep = "\n")
if ("--help" %in% args) { cat(usage, "\n"); quit(save = "no") }
lineage_arg <- args[startsWith(args, "--lineage=")]
valid <- args == "--dry-run" | startsWith(args, "--lineage=")
if (length(lineage_arg) != 1L || any(!valid)) stop(usage)
lineage <- toupper(sub("^--lineage=", "", lineage_arg)); dry_run <- "--dry-run" %in% args
suppressPackageStartupMessages(library(here))
source(here("scripts", "R", "config.R")); source(here("scripts", "R", "sc_xenium_lineage_contracts.R"))
contract <- sc_xenium_lineage_contract(lineage); config <- load_pipeline_config(); key <- tolower(lineage)
query_path <- here("outputs", "references", "zluo_fetal_sc", "lineage_refinement", key, "rds", paste0("02_xenium5k_", key, "_reprocessed.rds"))
source_path <- if (contract$region == "VZ") here("outputs", "xenium", "vz", "06_subclusters", "rds", "Xenium_VZ_subclusters.rds") else here("outputs", "xenium", "rl", "06_subclusters", "rds", "Xenium_RL_subclusters.rds")
out <- here("outputs", "references", "zluo_fetal_sc", "lineage_refinement", key, "rds", paste0("02_xenium5k_xenium_", key, "_subclusters.rds"))
counts_out <- sub("\\.rds$", "_label_counts.tsv", out); balance_out <- sub("_label_counts\\.tsv$", "_reference_label_counts.tsv", counts_out)
plot_dir <- here("outputs", "references", "zluo_fetal_sc", "lineage_refinement", key, "plots")
label_plot <- file.path(plot_dir, paste0("ZluoSC_", lineage, "_XeniumCellLevel_UMAP.tif"))
score_plot <- file.path(plot_dir, paste0("ZluoSC_", lineage, "_XeniumMaxScore_UMAP.tif"))
cat("Lineage:", lineage, "\nQuery:", query_path, "\nReference:", source_path, "\nOutput:", out, "\n")
if (!all(file.exists(c(query_path, source_path)))) stop("Missing input(s): ", paste(c(query_path, source_path)[!file.exists(c(query_path, source_path))], collapse = "; "))
if (any(file.exists(c(out, counts_out, balance_out, label_plot, score_plot)))) stop("Refusing to overwrite existing lineage-transfer output(s).")
if (dry_run) { cat("Dry run successful: inputs exist; no RDS was loaded.\n"); quit(save = "no") }
suppressPackageStartupMessages({ library(Seurat); library(Cairo); library(ggplot2) }); set.seed(as.integer(config$runtime$random_seed))
query <- readRDS(query_path); reference <- readRDS(source_path)
if (!inherits(query, "Seurat") || !inherits(reference, "Seurat") || !"RNA" %in% Assays(query) || !"Xenium" %in% Assays(reference)) stop("Expected RNA query and Xenium reference Seurat objects.")
if (anyDuplicated(Cells(query)) || anyDuplicated(Cells(reference)) || !identical(rownames(query[[]]), Cells(query)) || !identical(rownames(reference[[]]), Cells(reference))) stop("Cell IDs or metadata are misaligned.")
if (!"umap_harmony" %in% Reductions(query)) stop("Reprocessed query lacks its Harmony UMAP.")
if (!contract$reference_label_column %in% colnames(reference[[]])) stop("Reference lacks ", contract$reference_label_column)
labels <- trimws(as.character(reference[[contract$reference_label_column, drop = TRUE]]))
keep <- Cells(reference)[labels %in% contract$reference_labels]
if (!length(keep)) stop("No Xenium reference cells match this lineage contract.")
reference <- subset(reference, cells = keep); labels <- trimws(as.character(reference[[contract$reference_label_column, drop = TRUE]]))
missing_labels <- setdiff(contract$reference_labels, unique(labels)); if (length(missing_labels)) stop("Configured reference label(s) absent: ", paste(missing_labels, collapse = ", "))
full_counts <- as.data.frame(table(reference_label = labels), stringsAsFactors = FALSE); names(full_counts)[2] <- "cells_before_cap"
cap <- as.integer(config$label_transfer$reference_cells_per_identity); Idents(reference) <- labels; reference <- subset(reference, downsample = cap)
labels <- trimws(as.character(reference[[contract$reference_label_column, drop = TRUE]])); used_counts <- as.data.frame(table(reference_label = labels), stringsAsFactors = FALSE); names(used_counts)[2] <- "cells_used_for_transfer"
balance <- merge(full_counts, used_counts, by = "reference_label", all = TRUE, sort = TRUE); balance[is.na(balance)] <- 0L
if (length(missing_labels <- setdiff(contract$reference_labels, unique(labels)))) stop("Reference cap removed a configured label: ", paste(missing_labels, collapse = ", "))
if (!all(c("data", "scale.data") %in% Layers(reference[["Xenium"]])) || !"pca" %in% Reductions(reference)) stop("Reference must retain Xenium data, scale.data, and PCA.")
features <- intersect(VariableFeatures(reference), rownames(query[["RNA"]])); if (length(features) < 500L) stop("Fewer than 500 reference variable features occur in query.")
if (!all(features %in% rownames(GetAssayData(reference, assay = "Xenium", layer = "scale.data")))) stop("Reference scale.data misses selected transfer features.")
query <- ScaleData(query, assay = "RNA", features = features, verbose = FALSE)
if (!all(features %in% rownames(GetAssayData(query, assay = "RNA", layer = "scale.data")))) stop("Query scale.data misses transfer features.")
if ("pca" %in% Reductions(query)) query[["pca"]] <- NULL
query <- RunPCA(query, assay = "RNA", features = features, npcs = min(as.integer(config$label_transfer$dimensions), length(features) - 1L), seed.use = as.integer(config$runtime$random_seed), reduction.name = "pca", verbose = FALSE)
dims <- seq_len(min(as.integer(config$label_transfer$dimensions), ncol(Embeddings(reference, "pca")), ncol(Embeddings(query, "pca")))); if (length(dims) < 2L) stop("Fewer than two usable PCs.")
message("Lineage ", lineage, ": query cells=", ncol(query), "; reference cells=", ncol(reference), "; labels=", length(unique(labels)), "; features=", length(features), "; PCs=", length(dims))
anchors <- FindTransferAnchors(reference = reference, query = query, normalization.method = "LogNormalize", reduction = "rpca", reference.reduction = "pca", features = features, dims = dims, k.anchor = as.integer(config$label_transfer$k_anchor), k.score = as.integer(config$label_transfer$k_score), approx.pca = TRUE, verbose = FALSE)
predictions <- TransferData(anchorset = anchors, refdata = labels, dims = dims, k.weight = as.integer(config$label_transfer$k_weight), store.weights = FALSE, verbose = FALSE)
predictions <- predictions[Cells(query), , drop = FALSE]; prefix <- paste0("xenium_", key, "_"); names(predictions) <- paste0(prefix, make.names(names(predictions))); query <- AddMetaData(query, predictions)
prediction_column <- paste0(prefix, "predicted.id"); if (!prediction_column %in% colnames(query[[]])) stop("TransferData did not return predicted.id.")
score_column <- paste0(prefix, "prediction.score.max")
if (!score_column %in% colnames(query[[]]) || any(!is.finite(as.numeric(query[[score_column, drop = TRUE]])))) stop("TransferData returned invalid maximum prediction scores.")
query@misc[[paste0(prefix, "transfer")]] <- list(lineage = lineage, query_source_rds = normalizePath(query_path), reference_rds = normalizePath(source_path), reference_labels = contract$reference_labels, reference_cells_per_identity_cap = cap, transfer_features = length(features), dimensions = length(dims), k_anchor = as.integer(config$label_transfer$k_anchor), k_score = as.integer(config$label_transfer$k_score), k_weight = as.integer(config$label_transfer$k_weight), random_seed = as.integer(config$runtime$random_seed), created_at = format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z"))
dir.create(dirname(out), recursive = TRUE, showWarnings = FALSE); dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)
label_plot_object <- DimPlot(query, reduction = "umap_harmony", group.by = prediction_column, raster = TRUE, pt.size = 0.3, alpha = 0.8) +
  ggtitle(paste0("Single-cell ", lineage, ": lineage-restricted Xenium predictions")) + theme_classic(base_size = 12)
Cairo::CairoTIFF(label_plot, width = 12, height = 10, units = "in", res = 600)
tryCatch(print(label_plot_object), finally = grDevices::dev.off())
score_plot_object <- FeaturePlot(query, features = score_column, reduction = "umap_harmony", raster = TRUE, cols = c("grey92", "#B2182B"), order = TRUE) +
  ggtitle(paste0("Single-cell ", lineage, ": maximum lineage-transfer score")) + theme_classic(base_size = 12)
Cairo::CairoTIFF(score_plot, width = 12, height = 10, units = "in", res = 600)
tryCatch(print(score_plot_object), finally = grDevices::dev.off())
saveRDS(query, out)
label_counts <- as.data.frame(table(predicted_label = query[[prediction_column, drop = TRUE]]), stringsAsFactors = FALSE)
names(label_counts)[[2]] <- "cell_count"
write.table(label_counts, counts_out, row.names = FALSE, quote = FALSE, sep = "\t")
write.table(balance, balance_out, row.names = FALSE, quote = FALSE, sep = "\t")
cat("Wrote lineage-restricted transfer: ", out, "\n", sep = "")
