#!/usr/bin/env Rscript
# Apply one approved clustering resolution to an existing lineage-restricted
# Xenium transfer. Inputs remain unchanged; outputs are protected.

args <- commandArgs(trailingOnly = TRUE)
usage <- "Usage: Rscript --max-ppsize=500000 scripts/apply_sc_xenium_lineage_cluster_consensus.R --lineage=NAME --resolution=NUMBER [--dry-run]"
if ("--help" %in% args) { cat(usage, "\n"); quit(save = "no") }
arg <- function(name) { x <- args[startsWith(args, paste0(name, "="))]; if (length(x) != 1L) stop(usage); sub(paste0("^", name, "="), "", x) }
lineage <- toupper(arg("--lineage")); resolution_text <- arg("--resolution"); resolution <- suppressWarnings(as.numeric(resolution_text))
valid <- args == "--dry-run" | startsWith(args, "--lineage=") | startsWith(args, "--resolution=")
if (any(!valid) || !is.finite(resolution) || !resolution %in% c(.2, .4, .6, .8, 1, 1.2)) stop(usage)
dry_run <- "--dry-run" %in% args
suppressPackageStartupMessages(library(here))
source(here("scripts", "R", "config.R")); source(here("scripts", "R", "sc_xenium_lineage_contracts.R"))
contract <- sc_xenium_lineage_contract(lineage); config <- load_pipeline_config(); key <- tolower(lineage)
root <- here("outputs", "references", "zluo_fetal_sc", "lineage_refinement", key)
input <- file.path(root, "rds", paste0("02_xenium5k_xenium_", key, "_subclusters.rds"))
out <- file.path(root, "rds", paste0("02_xenium5k_xenium_", key, "_subclusters_cluster_consensus_res", resolution_text, ".rds"))
out_dir <- file.path(root, paste0("cluster_consensus_res", resolution_text))
summary_path <- file.path(out_dir, paste0("ZluoSC_", lineage, "_cluster_consensus.csv"))
manifest_path <- file.path(out_dir, paste0("ZluoSC_", lineage, "_cluster_consensus_manifest.csv"))
outputs <- c(out, summary_path, manifest_path)
cat("Lineage:", lineage, "\nResolution:", resolution_text, "\nInput:", input, "\nOutput:", out, "\n")
if (!file.exists(input)) stop("Lineage transfer RDS is missing: ", input)
if (dir.exists(out_dir) || any(file.exists(outputs))) stop("Refusing to overwrite existing consensus output(s): ", out_dir)
if (dry_run) { cat("Dry run successful: input exists; no RDS was loaded.\n"); quit(save = "no") }
suppressPackageStartupMessages(library(Seurat))
object <- readRDS(input)
if (!inherits(object, "Seurat") || !"RNA" %in% Assays(object) || anyDuplicated(Cells(object)) || !identical(rownames(object[[]]), Cells(object))) stop("Input must be an aligned RNA Seurat object.")
prefix <- paste0("xenium_", key, "_"); cluster_column <- paste0("RNA_snn_res.", resolution)
prediction_column <- paste0(prefix, "predicted.id"); score_max_column <- paste0(prefix, "prediction.score.max")
required <- c(cluster_column, prediction_column, score_max_column)
if (length(missing <- setdiff(required, colnames(object[[]])))) stop("Input lacks: ", paste(missing, collapse = ", "))
score_columns <- setdiff(grep(paste0("^", prefix, "prediction[.]score[.]"), colnames(object[[]]), value = TRUE), score_max_column)
if (length(score_columns) < 2L) stop("Fewer than two transfer score columns found.")
score_matrix <- as.matrix(object[[]][, score_columns, drop = FALSE]); storage.mode(score_matrix) <- "double"
if (any(!is.finite(score_matrix))) stop("Non-finite transfer scores.")
predicted <- trimws(as.character(object[[prediction_column, drop = TRUE]])); score_max <- as.numeric(object[[score_max_column, drop = TRUE]])
if (anyNA(predicted) || any(!nzchar(predicted)) || any(!is.finite(score_max))) stop("Invalid transfer predictions or maximum scores.")
score_keys <- sub(paste0("^", prefix, "prediction[.]score[.]"), "", score_columns); raw_labels <- sort(unique(predicted)); raw_keys <- make.names(raw_labels)
if (anyDuplicated(raw_keys)) stop("Predicted labels cannot be uniquely mapped to score columns.")
display <- unname(setNames(raw_labels, raw_keys)[score_keys]); display[is.na(display)] <- gsub("[.]", " ", score_keys[is.na(display)]); colnames(score_matrix) <- display
if (anyDuplicated(colnames(score_matrix))) stop("Duplicate transfer-score display labels.")
threshold <- as.numeric(config$label_transfer$prediction_score_threshold); if (!is.finite(threshold) || threshold <= 0 || threshold >= 1) stop("Invalid prediction-score threshold.")
clusters <- as.character(object[[cluster_column, drop = TRUE]]); if (anyNA(clusters) || any(!nzchar(clusters))) stop("Invalid cluster IDs.")
ids <- unique(clusters); n <- suppressWarnings(as.numeric(ids)); ids <- ids[order(is.na(n), n, ids)]
weighted <- majority <- character(length(clusters)); rows <- vector("list", length(ids))
for (i in seq_along(ids)) {
  id <- ids[[i]]; cells <- which(clusters == id); means <- colMeans(score_matrix[cells, , drop = FALSE]); rank <- order(means, decreasing = TRUE)
  winner <- names(means)[rank[[1]]]; runner <- names(means)[rank[[2]]]; votes <- sort(table(predicted[cells]), decreasing = TRUE); vote <- names(votes)[[1]]
  weighted_label <- if (means[[winner]] >= threshold) winner else "Unknown"; majority_label <- if (mean(score_max[cells]) >= threshold) vote else "Unknown"
  weighted[cells] <- weighted_label; majority[cells] <- majority_label
  rows[[i]] <- data.frame(lineage=lineage, resolution=resolution, cluster=id, cells=length(cells), cluster_weighted_label=weighted_label, cluster_majority_label=majority_label, weighted_winner_before_threshold=winner, weighted_winner_mean_score=unname(means[[winner]]), runner_up_mean_score_label=runner, runner_up_mean_score=unname(means[[runner]]), top2_mean_score_margin=unname(means[[winner]]-means[[runner]]), majority_winner_before_threshold=vote, majority_fraction=unname(votes[[1]]/length(cells)), mean_prediction_score_max=mean(score_max[cells]), median_prediction_score_max=median(score_max[cells]), fraction_cells_score_ge_threshold=mean(score_max[cells]>=threshold), prediction_score_threshold=threshold, stringsAsFactors=FALSE)
}
weighted_column <- paste0(prefix, "cluster_weighted"); majority_column <- paste0(prefix, "cluster_majority"); cluster_id_column <- paste0(prefix, "cluster_id")
metadata <- data.frame(selected_cluster=factor(clusters, levels=ids), cluster_weighted=factor(weighted, levels=sort(unique(weighted))), cluster_majority=factor(majority, levels=sort(unique(majority))), row.names=Cells(object))
names(metadata) <- c(cluster_id_column, weighted_column, majority_column); object <- AddMetaData(object, metadata)
object@misc[[paste0(prefix, "cluster_consensus")]] <- list(lineage=lineage, region=contract$region, selected_resolution=resolution, selected_cluster_column=cluster_column, prediction_column=prediction_column, score_max_column=score_max_column, score_columns=score_columns, weighted_column=weighted_column, majority_column=majority_column, prediction_score_threshold=threshold, cells=ncol(object), clusters=length(ids), created_at=format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z"))
dir.create(out_dir, recursive=TRUE, showWarnings=FALSE); saveRDS(object, out); write.csv(do.call(rbind, rows), summary_path, row.names=FALSE)
write.csv(data.frame(filename=basename(outputs), lineage=lineage, resolution=resolution, input_rds=normalizePath(input), stringsAsFactors=FALSE), manifest_path, row.names=FALSE)
cat("Wrote lineage cluster consensus: ", out, "\n", sep="")
