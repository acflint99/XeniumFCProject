#!/usr/bin/env Rscript
# Transfer approved Xenium VZ or RL subcluster labels to the matching
# broad-label-selected single-cell query subset. Inputs are never modified.
# Expected HPC runtime: 0.5-4 h/task, low confidence (regional source size and
# RPCA anchors dominate). --dry-run checks paths only and does not load RDS.

args <- commandArgs(trailingOnly = TRUE)
usage <- paste(
  "Usage: Rscript --max-ppsize=500000 scripts/transfer_xenium_regional_subclusters_to_sc.R",
  "       --region=VZ|RL [--query=ANNOTATED_SC.rds] [--source=REGIONAL_XENIUM.rds]",
  "       [--out=REGIONAL_ANNOTATED_SC.rds] [--dry-run]",
  "",
  "VZ query cells are selected using config.yml regional_subsets.vz_broad_labels",
  "and receive VZ_subcluster predictions. RL analogously uses rl_broad_labels",
  "and RL_subcluster. Outputs are protected from replacement.", sep = "\n"
)
if ("--help" %in% args) { cat(usage, "\n"); quit(save = "no") }
arg_value <- function(name, default = NULL) {
  hit <- args[startsWith(args, paste0(name, "="))]
  if (length(hit) > 1L) stop("Repeated option: ", name)
  if (!length(hit)) return(default)
  value <- sub(paste0("^", name, "="), "", hit)
  if (!nzchar(value)) stop("Empty option: ", name)
  value
}
region <- toupper(arg_value("--region"))
if (!region %in% c("VZ", "RL")) stop(usage)
default_query <- file.path(
  "outputs/references/zluo_fetal_sc/regional", tolower(region), "rds",
  paste0("02_xenium5k_", tolower(region), "_reprocessed_clustree.rds")
)
query_path <- arg_value("--query", default_query)
default_source <- if (region == "VZ") {
  "outputs/xenium/vz/06_subclusters/rds/Xenium_VZ_subclusters.rds"
} else {
  "outputs/xenium/rl/06_subclusters/rds/Xenium_RL_subclusters.rds"
}
source_path <- arg_value("--source", default_source)
default_out <- file.path(
  "outputs/references/zluo_fetal_sc/rds",
  paste0("02_xenium5k_xenium_", tolower(region), "_subclusters.rds")
)
out <- arg_value("--out", default_out)
dry_run <- "--dry-run" %in% args
valid <- args == "--dry-run" | startsWith(args, "--region=") | startsWith(args, "--query=") |
  startsWith(args, "--source=") | startsWith(args, "--out=")
if (any(!valid) || file.exists(out)) {
  if (file.exists(out)) stop("Refusing to overwrite existing output: ", out)
  stop(usage)
}
summary_out <- sub("\\.[Rr][Dd][Ss]$", "_label_counts.tsv", out)
if (identical(summary_out, out)) summary_out <- paste0(out, "_label_counts.tsv")
reference_balance_out <- sub("_label_counts\\.tsv$", "_reference_label_counts.tsv", summary_out)
if (identical(reference_balance_out, summary_out)) {
  reference_balance_out <- paste0(summary_out, "_reference_label_counts.tsv")
}
if (file.exists(summary_out) || file.exists(reference_balance_out)) {
  stop("Refusing to overwrite existing summary: ",
       paste(c(summary_out, reference_balance_out)[file.exists(c(summary_out, reference_balance_out))], collapse = "; "))
}
paths <- c(query = query_path, xenium_source = source_path)
cat("Region:", region, "\nSingle-cell query:", query_path, "\nXenium regional source:", source_path,
    "\nOutput:", out, "\n")
if (!all(file.exists(paths))) stop("Missing required input(s): ", paste(paths[!file.exists(paths)], collapse = "; "))
if (dry_run) { cat("Dry run successful: no RDS object was loaded.\n"); quit(save = "no") }

suppressPackageStartupMessages(library(here))
source(here("scripts", "R", "config.R"))
config <- load_pipeline_config()
suppressPackageStartupMessages(library(Seurat))
set.seed(as.integer(config$runtime$random_seed))
query <- readRDS(query_path)
reference <- readRDS(source_path)
if (!inherits(query, "Seurat") || !inherits(reference, "Seurat")) stop("Both inputs must be Seurat objects.")
if (!"RNA" %in% Assays(query) || !"Xenium" %in% Assays(reference)) {
  stop("Expected RNA assay in the single-cell query and Xenium assay in the regional source.")
}
if (!"xenium_predicted.id" %in% colnames(query[[]])) {
  stop("Single-cell query lacks xenium_predicted.id from broad-label transfer.")
}
label_column <- if (region == "VZ") "VZ_subcluster" else "RL_subcluster"
regional_broad_labels <- unlist(
  if (region == "VZ") config$regional_subsets$vz_broad_labels else config$regional_subsets$rl_broad_labels,
  use.names = FALSE
)
if (!label_column %in% colnames(reference[[]])) stop("Regional Xenium source lacks ", label_column)
for (object_name in c("query", "reference")) {
  object <- get(object_name)
  if (anyDuplicated(Cells(object)) || !identical(rownames(object[[]]), Cells(object))) {
    stop(object_name, " has duplicate cell IDs or misaligned metadata.")
  }
}
query_keep <- Cells(query)[as.character(query$xenium_predicted.id) %in% regional_broad_labels]
if (!length(query_keep)) {
  stop("No single-cell query cells have Xenium broad predictions in the configured ", region, " label set: ",
       paste(regional_broad_labels, collapse = ", "))
}
query <- subset(query, cells = query_keep)
reference_labels <- trimws(as.character(reference[[label_column, drop = TRUE]]))
reference_keep <- Cells(reference)[!is.na(reference_labels) & nzchar(reference_labels)]
if (!length(reference_keep)) stop("Regional Xenium source has no nonblank ", label_column, " labels.")
reference <- subset(reference, cells = reference_keep)
reference_labels <- trimws(as.character(reference[[label_column, drop = TRUE]]))
if (length(unique(reference_labels)) < 2L) stop("Regional source must contain at least two ", label_column, " labels.")
reference_cells_before_cap <- ncol(reference)
reference_full_counts <- as.data.frame(table(reference_label = reference_labels), stringsAsFactors = FALSE)
names(reference_full_counts)[[2]] <- "cells_before_cap"
reference_cap <- as.integer(config$label_transfer$reference_cells_per_identity)
if (length(reference_cap) != 1L || is.na(reference_cap) || reference_cap < 1L) {
  stop("config label_transfer.reference_cells_per_identity must be a positive integer.")
}
# A full VZ/RL Xenium regional reference has ~1 million cells. Use the
# project's configured, identity-balanced cap so anchor construction remains
# tractable and common subclusters cannot dominate the reference.
Idents(reference) <- reference_labels
set.seed(as.integer(config$runtime$random_seed))
reference <- subset(reference, downsample = reference_cap)
reference_labels <- trimws(as.character(reference[[label_column, drop = TRUE]]))
reference_sampled_counts <- as.data.frame(table(reference_label = reference_labels), stringsAsFactors = FALSE)
names(reference_sampled_counts)[[2]] <- "cells_used_for_transfer"
reference_balance <- merge(reference_full_counts, reference_sampled_counts,
                           by = "reference_label", all = TRUE, sort = TRUE)
reference_balance$cells_before_cap[is.na(reference_balance$cells_before_cap)] <- 0L
reference_balance$cells_used_for_transfer[is.na(reference_balance$cells_used_for_transfer)] <- 0L
reference_balance$cells_before_cap <- as.integer(reference_balance$cells_before_cap)
reference_balance$cells_used_for_transfer <- as.integer(reference_balance$cells_used_for_transfer)
invisible(gc(verbose = FALSE))
if (!all(c("data", "scale.data") %in% Layers(reference[["Xenium"]]))) {
  stop("Regional Xenium source must retain normalized data and scale.data.")
}
if (!"pca" %in% Reductions(reference)) stop("Regional Xenium source lacks pca reduction.")
features <- intersect(VariableFeatures(reference), rownames(query[["RNA"]]))
if (length(features) < 500L) stop("Fewer than 500 regional Xenium variable features are present in the query.")
if (!all(features %in% rownames(GetAssayData(reference, assay = "Xenium", layer = "scale.data")))) {
  stop("Regional Xenium scale.data does not contain every selected transfer feature.")
}
# Reprocessing intentionally scales the single-cell subset's own 2,000
# variable features. Regional Xenium variable features need not be a subset of
# those genes, so scale the transfer feature set before its query PCA. Without
# this, Seurat's PCA fails when it indexes absent rows in RNA scale.data.
query <- ScaleData(query, assay = "RNA", features = features, verbose = FALSE)
query_scaled_features <- rownames(GetAssayData(query, assay = "RNA", layer = "scale.data"))
if (!all(features %in% query_scaled_features)) {
  stop("Query RNA scale.data does not contain every selected regional transfer feature after scaling.")
}
if ("pca" %in% Reductions(query)) query[["pca"]] <- NULL
query <- RunPCA(query, assay = "RNA", features = features,
                npcs = min(as.integer(config$label_transfer$dimensions), length(features) - 1L),
                seed.use = as.integer(config$runtime$random_seed), reduction.name = "pca", verbose = FALSE)
dims <- seq_len(min(
  as.integer(config$label_transfer$dimensions), ncol(Embeddings(reference, "pca")), ncol(Embeddings(query, "pca"))
))
if (length(dims) < 2L) stop("Fewer than two usable PCs for regional transfer.")
message("Region ", region, ": query cells=", ncol(query), "; source cells=", ncol(reference),
        " (capped from ", reference_cells_before_cap, "; cap=", reference_cap, "), labels=",
        length(unique(reference_labels)), "; features=", length(features), "; PCs=", length(dims))
anchors <- FindTransferAnchors(
  reference = reference, query = query, normalization.method = "LogNormalize", reduction = "rpca",
  reference.reduction = "pca", features = features, dims = dims,
  k.anchor = as.integer(config$label_transfer$k_anchor), k.score = as.integer(config$label_transfer$k_score),
  approx.pca = TRUE, verbose = FALSE
)
predictions <- TransferData(
  anchorset = anchors, refdata = reference_labels, dims = dims,
  k.weight = as.integer(config$label_transfer$k_weight), store.weights = FALSE, verbose = FALSE
)
if (!identical(rownames(predictions), Cells(query))) predictions <- predictions[Cells(query), , drop = FALSE]
prefix <- paste0("xenium_", tolower(region), "_subcluster_")
names(predictions) <- paste0(prefix, make.names(names(predictions)))
query <- AddMetaData(query, predictions)
prediction_column <- paste0(prefix, "predicted.id")
if (!prediction_column %in% colnames(query[[]])) stop("TransferData did not produce expected regional predicted labels.")
query@misc[[paste0("xenium_", tolower(region), "_subcluster_transfer")]] <- list(
  region = region, broad_query_labels = regional_broad_labels, reference_rds = normalizePath(source_path),
  reference_label_column = label_column, query_source_rds = normalizePath(query_path),
  query_cells = ncol(query), reference_cells_before_cap = reference_cells_before_cap,
  reference_cells = ncol(reference), reference_cells_per_identity_cap = reference_cap,
  transfer_features = length(features),
  dimensions = length(dims), k_anchor = as.integer(config$label_transfer$k_anchor),
  k_score = as.integer(config$label_transfer$k_score), k_weight = as.integer(config$label_transfer$k_weight),
  random_seed = as.integer(config$runtime$random_seed), created_at = format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")
)
label_counts <- as.data.frame(table(predicted_label = query[[prediction_column, drop = TRUE]]), stringsAsFactors = FALSE)
names(label_counts)[[2]] <- "cell_count"
dir.create(dirname(out), recursive = TRUE, showWarnings = FALSE)
saveRDS(query, out)
write.table(label_counts, summary_out, row.names = FALSE, quote = FALSE, sep = "\t")
write.table(reference_balance, reference_balance_out, row.names = FALSE, quote = FALSE, sep = "\t")
cat("Wrote ", region, "-subset annotated single-cell object: ", out,
    "\nWrote regional label counts: ", summary_out,
    "\nWrote sampled-reference label counts: ", reference_balance_out, "\n", sep = "")
