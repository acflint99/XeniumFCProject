#!/usr/bin/env Rscript
# Reuse the December 9 merged counts and reductions for the two approved relabels.
# Expected Cheaha runtime: 30-90 minutes, low confidence until the first full run.
same_file <- function(left, right) {
  identical(normalizePath(left, mustWork = TRUE), normalizePath(right, mustWork = TRUE))
}

reviewed_ids <- function(rule, original_map, revised_map, revised_rds, sample_ids) {
  column <- paste0(rule$branch, "_subcluster")
  old <- read.csv(original_map, stringsAsFactors = FALSE)
  new <- read.csv(revised_map, stringsAsFactors = FALSE)
  if (!all(c("cluster_id", column) %in% names(old)) ||
      !all(c("cluster_id", column) %in% names(new)) ||
      anyNA(old[c("cluster_id", column)]) || anyNA(new[c("cluster_id", column)]) ||
      anyDuplicated(old$cluster_id) || anyDuplicated(new$cluster_id) ||
      nrow(old) != nrow(new)) stop("Invalid reviewed maps for ", rule$branch)
  idx <- match(old$cluster_id, new$cluster_id)
  target <- which(as.character(old$cluster_id) == rule$cluster)
  if (anyNA(idx) || length(target) != 1L ||
      !identical(which(old[[column]] != new[[column]][idx]), target) ||
      !identical(old[[column]][target], rule$old) ||
      !identical(new[[column]][idx[target]], rule$new)) {
    stop("Unexpected reviewed map changes for ", rule$branch)
  }

  object <- readRDS(revised_rds)
  md <- object[[]]
  if (!all(c("orig.ident", rule$raw_column, column) %in% names(md)) ||
      !identical(rownames(md), colnames(object)) || anyDuplicated(rownames(md)) ||
      !setequal(as.character(md$orig.ident), sample_ids)) {
    stop("Invalid reviewed ", rule$branch, " cell metadata.")
  }
  hits <- which(as.character(md[[rule$raw_column]]) == rule$cluster)
  # Other clusters may already carry the approved new label (RL cluster 11 is
  # also Mature GCs). Check the reviewed cluster's cells, not every cell with
  # that label across the branch.
  if (length(hits) != rule$cells || anyNA(md[[column]][hits]) ||
      any(as.character(md[[column]][hits]) != rule$new)) {
    stop("Unexpected reviewed cells for ", rule$branch)
  }
  rownames(md)[hits]
}

relabeled_metadata <- function(md, rules, targets, map_broad) {
  columns <- c(paste0(rules$branch, "_subcluster"), "comb_subcluster", "corrected_broad_label")
  if (!all(c(columns, "consensus_label", "regional_assignment", "orig.ident") %in% names(md)) ||
      anyDuplicated(rownames(md))) stop("Invalid input metadata.")
  updated <- as.data.frame(lapply(md[columns], as.character), row.names = rownames(md))
  for (i in seq_len(nrow(rules))) {
    rule <- rules[i, ]
    branch_column <- paste0(rule$branch, "_subcluster")
    hits <- match(targets[[i]], rownames(md))
    expected <- which(md$regional_assignment == rule$branch & updated[[branch_column]] == rule$old)
    if (length(hits) != rule$cells || anyNA(hits) || anyDuplicated(hits) ||
        !identical(sort(hits), expected) || !all(updated$comb_subcluster[hits] == rule$old)) {
      stop("Reviewed cell IDs disagree with the source merge for ", rule$branch)
    }
    updated[[branch_column]][hits] <- rule$new
    updated$comb_subcluster[hits] <- rule$new
    updated$corrected_broad_label[hits] <- rule$broad
  }
  if (!identical(updated$corrected_broad_label, map_broad(updated$comb_subcluster, md$consensus_label))) {
    stop("The revised broad labels disagree with the approved fine-to-broad map.")
  }
  updated
}

check_processed_counts <- function(raw, processed, cells, block_cells = 8192L) {
  layers <- SeuratObject::Layers(raw, search = "^counts($|\\.)")
  if (!length(layers) || !identical(SeuratObject::Layers(processed, search = "^counts($|\\.)"), "counts")) {
    stop("Expected raw count layers and one joined processed counts layer.")
  }
  joined <- SeuratObject::LayerData(processed, layer = "counts")
  if (!identical(colnames(joined), cells) || anyDuplicated(rownames(joined))) {
    stop("The processed counts do not align to the merged cell IDs.")
  }
  seen <- integer(length(cells))
  for (layer in layers) {
    source <- SeuratObject::LayerData(raw, layer = layer)
    column_index <- match(colnames(source), cells)
    row_index <- match(rownames(source), rownames(joined))
    if (!length(column_index) || anyNA(column_index) || anyDuplicated(column_index) ||
        !length(row_index) || anyNA(row_index) || anyDuplicated(row_index)) {
      stop("An original count layer has incompatible cell or feature IDs: ", layer)
    }
    if (any(seen[column_index] != 0L)) stop("Overlapping count-layer cells: ", layer)
    seen[column_index] <- 1L
    extra <- setdiff(seq_len(nrow(joined)), row_index)
    for (first in seq.int(1L, ncol(source), by = block_cells)) {
      columns <- seq.int(first, min(first + block_cells - 1L, ncol(source)))
      a <- source[, columns, drop = FALSE]
      b <- joined[row_index, column_index[columns], drop = FALSE]
      if (!identical(Matrix::drop0(a), Matrix::drop0(b)) ||
          (length(extra) && Matrix::nnzero(joined[extra, column_index[columns], drop = FALSE]))) {
        stop("Processed counts differ from the original count layer: ", layer)
      }
    }
    message("Verified exact counts: ", layer, " (", length(column_index), " cells)")
  }
  if (any(seen != 1L)) stop("The original raw layers do not cover every merged cell.")
  invisible(TRUE)
}

apply_metadata <- function(object, patch) {
  before <- object[[]]
  if (!identical(rownames(before), rownames(patch))) stop("Cell order changed before relabeling.")
  for (column in names(patch)) object[[column]] <- patch[[column]]
  SeuratObject::Idents(object) <- "comb_subcluster"
  after <- object[[]]
  unchanged <- setdiff(names(before), names(patch))
  if (!identical(before[unchanged], after[unchanged]) ||
      !identical(after[names(patch)], patch) ||
      !identical(as.character(SeuratObject::Idents(object)), patch$comb_subcluster)) {
    stop("Object relabeling changed unexpected metadata or identities.")
  }
  object
}

main <- function(args = commandArgs(trailingOnly = TRUE)) {
  opts <- grep("^--(vz-revision|output)=.+$", args, value = TRUE)
  keys <- sub("=.*$", "", opts)
  if (anyDuplicated(c(keys, args[!args %in% opts])) ||
      any(!args %in% c(opts, "--dry-run"))) {
    stop("Usage: [--vz-revision=ID] [--output=NEW_PROJECT_RELATIVE_DIR] [--dry-run]")
  }
  option <- function(key, default) {
    value <- opts[keys == paste0("--", key)]
    if (length(value)) sub("^[^=]+=", "", value) else default
  }
  vz_id <- option("vz-revision", "cluster20_glial_progenitors_20261210_retry2")
  if (!grepl("^[a-z0-9][a-z0-9_-]*$", vz_id)) stop("Invalid VZ revision ID.")
  here::i_am("scripts/xenium_vz_rl_refresh_merge_labels.R")
  project <- here::here
  source(project("scripts", "R", "config.R"), local = TRUE)
  mapping <- project("scripts", "R", "corrected_broad_labels.R")
  source(mapping, local = TRUE)
  config <- load_pipeline_config()
  sample_ids <- as.character(load_sample_manifest(config)$sample_id)
  xenium <- project(config$project$outputs_dir, "xenium")
  nonspatial <- file.path(xenium, "vz_rl", "nonspatial")
  baseline <- file.path(nonspatial, "03_merged")
  processed <- file.path(nonspatial, "remerge_20261209", "04_processed")
  out <- project(option("output", file.path(config$project$outputs_dir, "xenium", "vz_rl", "nonspatial",
                                           "relabel_20261210_metadata_only")))
  stages <- c(VZ = file.path(xenium, "vz", "06_subclusters"),
              RL = file.path(xenium, "rl_variants", "without_ecn", "06_subclusters"))
  revisions <- file.path(stages, "revisions", c(vz_id, "cluster1_mature_gcs_20261210"))
  map_names <- paste0("Xenium_", names(stages), "_subcluster_labels.csv")
  old_maps <- file.path(stages, "tables", map_names)
  new_maps <- file.path(revisions, "tables", map_names)
  revision_rds <- file.path(revisions, "rds", paste0("Xenium_", names(stages), "_subclusters.rds"))

  paths <- c(raw = file.path(baseline, "rds", "Xenium_VZRL_merged.rds"),
             raw_manifest = file.path(baseline, "tables", "Xenium_VZRL_merge_manifest.csv"),
             processed = file.path(processed, "rds", "Xenium_VZRL_processed.rds"),
             processed_manifest = file.path(processed, "tables", "Xenium_VZRL_processed_manifest.csv"),
             rl_receipt = file.path(revisions[2], "tables", "RL_Label_Revision_Validation.tsv"))
  inputs <- c(paths, old_maps, new_maps, revision_rds, mapping)
  # Sys.readlink can return NA for absent paths. Refuse existing or dangling links.
  checks <- c(new_output = !file.exists(out) && !isTRUE(nzchar(Sys.readlink(out), keepNA = TRUE)),
              dependencies = all(vapply(c("SeuratObject", "Matrix"), requireNamespace, TRUE, quietly = TRUE)))
  if (!compact_dry_run("Label-only merge (paths and packages, no count matrices read)", inputs, out, checks)) {
    stop("Label-only merge preflight failed.")
  }
  info <- file.info(inputs)[, c("size", "mtime")]
  manifest <- read.csv(paths[["raw_manifest"]], stringsAsFactors = FALSE)
  provenance <- read.csv(paths[["processed_manifest"]], stringsAsFactors = FALSE)
  raw_info <- file.info(paths[["raw"]])
  if (!all(c("sample_id", "cells", "clean_path") %in% names(manifest)) ||
      !identical(as.character(manifest$sample_id), sample_ids) ||
      any(!is.finite(manifest$cells) | manifest$cells <= 0) ||
      !all(c("input_path", "input_size", "input_mtime", "cells", "samples", "random_seed") %in% names(provenance)) ||
      nrow(provenance) != 1L || !same_file(provenance$input_path, paths[["raw"]]) ||
      !isTRUE(provenance$input_size == raw_info$size) ||
      !isTRUE(abs(provenance$input_mtime - as.numeric(raw_info$mtime)) < 1e-5) ||
      !isTRUE(provenance$cells == sum(manifest$cells)) ||
      !isTRUE(provenance$samples == length(sample_ids)) ||
      !isTRUE(provenance$random_seed == config$runtime$random_seed)) {
    stop("The processed manifest does not identify the configured December 9 merge.")
  }
  receipt <- read.delim(paths[["rl_receipt"]])
  if (nrow(receipt) != 1L || !isTRUE(receipt$rl_relabeled_cells == 73959L) ||
      !isTRUE(receipt$other_rl_metadata_identical) || !isTRUE(receipt$rl_umap_identical)) {
    stop("Missing successful RL label revision validation.")
  }
  message("Source metadata and provenance checks passed. Output: ", out)
  if ("--dry-run" %in% args) return(invisible(NULL))

  rules <- data.frame(branch = c("VZ", "RL"), raw_column = c("Xenium_snn_res.1", "Xenium_snn_res.0.8"),
                      cluster = c("20", "1"), old = c("Immature UBCs", "Late-born Purkinjes 1"),
                      new = c("Glial Progenitors", "Mature GCs"), broad = c("Glia", "Granule"),
                      cells = c(16761L, 73959L))
  targets <- lapply(seq_len(nrow(rules)), function(i) {
    ids <- reviewed_ids(rules[i, ], old_maps[i], new_maps[i], revision_rds[i], sample_ids)
    invisible(gc())
    ids
  })
  if (length(intersect(targets[[1]], targets[[2]]))) stop("The two reviewed cell sets overlap.")
  message("Loading December 9 merged and processed objects.")
  raw <- readRDS(paths[["raw"]])
  ready <- readRDS(paths[["processed"]])
  md <- raw[[]]
  peers <- c("orig.ident", "regional_assignment", "consensus_label", "comb_subcluster",
             "corrected_broad_label", "VZ_subcluster", "RL_subcluster")
  processed_metadata <- ready[[]]
  reductions <- c("pca", "harmony", "umap.unintegrated", "umap.harmony")
  if (!identical(colnames(raw), colnames(ready)) || !identical(rownames(md), colnames(raw)) ||
      !identical(rownames(processed_metadata), colnames(ready)) ||
      !all(peers %in% names(md)) || !all(peers %in% names(processed_metadata)) ||
      !identical(lapply(md[peers], as.character), lapply(processed_metadata[peers], as.character)) ||
      !all(reductions %in% SeuratObject::Reductions(ready)) || nrow(md) != sum(manifest$cells) ||
      !identical(as.integer(table(factor(md$orig.ident, levels = sample_ids))), as.integer(manifest$cells))) {
    stop("December 9 merged and processed objects disagree on cells, labels or reductions.")
  }
  patch <- relabeled_metadata(md, rules, targets, map_corrected_broad_labels)
  vz_pc <- which(md$regional_assignment == "VZ" & md$VZ_subcluster == "Late-born Purkinjes 1")
  if (length(vz_pc) != 52622L || !all(patch$comb_subcluster[vz_pc] == "Late-born Purkinjes 1")) {
    stop("The VZ Late-born Purkinjes 1 cells were not preserved.")
  }
  check_processed_counts(raw[["Xenium"]], ready[["Xenium"]], rownames(md))
  raw <- apply_metadata(raw, patch)
  ready <- apply_metadata(ready, patch)

  if (!dir.exists(dirname(out)) && !dir.create(dirname(out), recursive = TRUE)) stop("Cannot create output parent.")
  stage <- tempfile(paste0(basename(out), "_partial_"), tmpdir = dirname(out))
  if (!dir.create(stage)) stop("Cannot create isolated output staging directory.")
  message("Writing new objects in ", stage)
  for (part in c("03_merged", "04_processed")) {
    if (!dir.create(file.path(stage, part, "rds"), recursive = TRUE) ||
        !dir.create(file.path(stage, part, "tables"))) stop("Cannot create output directories.")
  }
  raw_out <- file.path("03_merged", "rds", basename(paths[["raw"]]))
  ready_out <- file.path("04_processed", "rds", basename(paths[["processed"]]))
  saveRDS(raw, file.path(stage, raw_out), compress = FALSE)
  saveRDS(ready, file.path(stage, ready_out), compress = FALSE)
  names(manifest)[names(manifest) == "clean_path"] <- "source_clean_path"
  manifest$corrected_broad_mapping_md5 <- unname(tools::md5sum(mapping))
  for (i in seq_len(nrow(rules))) {
    by_sample <- table(factor(md[targets[[i]], "orig.ident"], levels = sample_ids))
    manifest[[paste0(tolower(rules$branch[i]), "_relabels")]] <- as.integer(by_sample)
  }
  write.csv(manifest, file.path(stage, "03_merged", "tables", basename(paths[["raw_manifest"]])), row.names = FALSE)
  out_info <- file.info(file.path(stage, raw_out))
  provenance$input_path <- file.path(out, raw_out)
  provenance$input_size <- out_info$size
  provenance$input_mtime <- as.numeric(out_info$mtime)
  provenance$expression_and_reductions_reused_from <- paths[["processed"]]
  write.csv(provenance, file.path(stage, "04_processed", "tables", basename(paths[["processed_manifest"]])), row.names = FALSE)
  write.csv(rules, file.path(stage, "03_merged", "tables", "approved_relabel_summary.csv"), row.names = FALSE)
  if (!identical(info, file.info(inputs)[, c("size", "mtime")])) stop("An input changed during the refresh.")
  write.csv(data.frame(path = inputs, info, row.names = NULL), file.path(stage, "input_provenance.csv"), row.names = FALSE)
  note <- c("Verified exact raw counts between December 9 source objects. Updated reviewed cell labels only.",
            "Per-sample clean RDS files are not regenerated. The merge manifest records their source paths.",
            "Normalization, PCA, Harmony and both UMAPs are retained from the December 9 processed object.")
  writeLines(note, file.path(stage, "03_merged", "COMPLETED.txt"))
  writeLines(note, file.path(stage, "COMPLETED.txt"))
  if (file.exists(out) || isTRUE(nzchar(Sys.readlink(out), keepNA = TRUE)) || !file.rename(stage, out)) {
    stop("Could not publish the new output directory: ", out, ". Staged outputs: ", stage)
  }
  message("Completed label-only refresh: ", out)
}

if (sys.nframe() == 0L) main()
