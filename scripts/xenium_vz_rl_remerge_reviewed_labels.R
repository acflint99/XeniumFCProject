#!/usr/bin/env Rscript
# Rebuild the December 9 nonspatial merge from its cleaned sample objects,
# applying only the two approved December 10 label revisions.
# Expected HPC runtime 6-9 hours based on the prior sequential merge.
args <- commandArgs(trailingOnly = TRUE)
if (any(!args %in% "--dry-run") || anyDuplicated(args)) stop("Only --dry-run is supported.")
here::i_am("scripts/xenium_vz_rl_remerge_reviewed_labels.R")
source(here::here("scripts", "R", "config.R"))
source(here::here("scripts", "R", "corrected_broad_labels.R"))
source(here::here("scripts", "R", "downstream_resource_logging.R"))
config <- load_pipeline_config()
sample_ids <- as.character(load_sample_manifest(config)$sample_id)
xenium <- here::here(config$project$outputs_dir, "xenium")
nonspatial <- file.path(xenium, "vz_rl", "nonspatial")
baseline <- file.path(nonspatial, "03_merged")
source_rds <- file.path(baseline, "rds", "Xenium_VZRL_merged.rds")
source_manifest <- file.path(baseline, "tables", "Xenium_VZRL_merge_manifest.csv")
input_paths <- file.path(baseline, "rds", paste0("clean_", sample_ids, ".rds"))
vz_stage <- file.path(xenium, "vz", "06_subclusters")
rl_stage <- file.path(xenium, "rl_variants", "without_ecn", "06_subclusters")
vz_revision <- file.path(vz_stage, "revisions", "cluster20_glial_progenitors_20261210")
rl_revision <- file.path(rl_stage, "revisions", "cluster1_mature_gcs_20261210")
revisions <- c(VZ = vz_revision, RL = rl_revision)
revision_rds <- file.path(revisions, "rds", paste0("Xenium_", names(revisions), "_subclusters.rds"))
old_maps <- file.path(c(vz_stage, rl_stage), "tables", paste0("Xenium_", names(revisions), "_subcluster_labels.csv"))
new_maps <- file.path(revisions, "tables", paste0("Xenium_", names(revisions), "_subcluster_labels.csv"))
rl_receipt <- file.path(rl_revision, "tables", "RL_Label_Revision_Validation.tsv")
mapping_script <- here::here("scripts", "R", "corrected_broad_labels.R")
inputs <- c(source_rds, source_manifest, input_paths, revision_rds, old_maps, new_maps, rl_receipt, mapping_script)
out <- file.path(nonspatial, "relabel_20261210", "03_merged")
clean_paths <- file.path(out, "rds", basename(input_paths))
out_rds <- file.path(out, "rds", basename(source_rds))
out_manifest <- file.path(out, "tables", basename(source_manifest))
required_manifest <- c("sample_id", "clean_path", "cells", "vz_cells", "rl_cells", "residual_cells",
                       "residual_retained_unknown_cells", "unassigned_consensus_cells")
manifest <- read.csv(source_manifest, stringsAsFactors = FALSE)
valid_manifest <- !anyDuplicated(sample_ids) &&
  all(required_manifest %in% names(manifest)) &&
  identical(as.character(manifest$sample_id), sample_ids) &&
  identical(as.character(manifest$clean_path), input_paths) &&
  all(is.finite(manifest$cells) & manifest$cells > 0)
original_info <- file.info(source_rds)
valid_baseline <- isTRUE(original_info$size == 25869933253) &&
  isTRUE(floor(as.numeric(original_info$mtime)) == 1796877406)
ok <- compact_dry_run("Rebuild December 9 merge with approved relabels",
                      inputs, c(clean_paths, out_rds, out_manifest),
                      c(december_9_baseline = valid_baseline,
                        manifest_matches = valid_manifest,
                        new_output = !file.exists(out)))
if (!ok) stop("Relabel merge preflight failed.")
if ("--dry-run" %in% args) quit(save = "no")
suppressPackageStartupMessages(library(Seurat))
input_info <- file.info(inputs)[, c("size", "mtime")]
rules <- data.frame(branch = c("VZ", "RL"),
                    raw_column = c("Xenium_snn_res.1", "Xenium_snn_res.0.8"),
                    cluster = c("20", "1"),
                    old = c("Immature UBCs", "Late-born Purkinjes 1"),
                    new = c("Glial Progenitors", "Mature GCs"),
                    broad = c("Glia", "Granule"),
                    cells = c(16761L, 73959L))
label_columns <- paste0(rules$branch, "_subcluster")
receipt <- read.delim(rl_receipt)
if (nrow(receipt) != 1L || receipt$rl_relabeled_cells != rules$cells[2L] ||
    !isTRUE(receipt$other_rl_metadata_identical) || !isTRUE(receipt$rl_umap_identical)) {
  stop("The RL revision has no matching successful validation receipt.")
}

targets <- vector("list", nrow(rules))
for (i in seq_len(nrow(rules))) {
  rule <- rules[i, ]
  label_col <- label_columns[[i]]
  old <- read.csv(old_maps[[i]], stringsAsFactors = FALSE)
  new <- read.csv(new_maps[[i]], stringsAsFactors = FALSE)
  idx <- match(old$cluster_id, new$cluster_id)
  if (anyDuplicated(old$cluster_id) || anyDuplicated(new$cluster_id) ||
      anyNA(idx) || nrow(old) != nrow(new) ||
      !identical(which(old[[label_col]] != new[[label_col]][idx]),
                 which(as.character(old$cluster_id) == rule$cluster)) ||
      !identical(old[[label_col]][as.character(old$cluster_id) == rule$cluster], rule$old) ||
      !identical(new[[label_col]][as.character(new$cluster_id) == rule$cluster], rule$new)) {
    stop("Unexpected cluster label changes in the ", rule$branch, " revision.")
  }
  message("Reading the ", rule$branch, " label revision for reviewed cell IDs.")
  object <- readRDS(revision_rds[[i]])
  md <- object[[]]
  cluster <- as.character(md[[rule$raw_column]])
  matched <- which(cluster == rule$cluster)
  targets[[i]] <- colnames(object)[matched]
  if (length(matched) != rule$cells || anyDuplicated(colnames(object)) ||
      !identical(rownames(md), colnames(object)) ||
      !all(as.character(md[[label_col]][matched]) == rule$new) ||
      !setequal(as.character(md$orig.ident), sample_ids)) {
    stop("Invalid reviewed cell set in the ", rule$branch, " revision.")
  }
  rm(object, md)
  invisible(gc())
}
if (length(intersect(targets[[1]], targets[[2]]))) stop("The two reviewed cell sets overlap.")

if (!dir.create(out, recursive = TRUE)) stop("Cannot create distinct merge output.")
dir.create(file.path(out, "rds"))
dir.create(file.path(out, "tables"))
revised_manifest <- manifest
revised_manifest$input_path <- input_paths
revised_manifest$clean_path <- clean_paths
revised_manifest$corrected_broad_mapping_md5 <- unname(tools::md5sum(mapping_script))
revised_manifest$vz_relabels <- integer(length(sample_ids))
revised_manifest$rl_relabels <- integer(length(sample_ids))
merged <- NULL
for (i in seq_along(sample_ids)) {
  sample_id <- sample_ids[[i]]
  message("Relabeling and merging cleaned sample ", i, "/", length(sample_ids), ": ", sample_id)
  object <- readRDS(input_paths[[i]])
  md <- object[[]]
  ids <- paste0(sample_id, "_", colnames(object))
  required <- c("orig.ident", "comb_subcluster", "consensus_label",
                "corrected_broad_label", "regional_assignment", label_columns)
  if (!all(required %in% names(md)) || !identical(rownames(md), colnames(object)) ||
      anyDuplicated(ids) || ncol(object) != manifest$cells[[i]] ||
      !all(as.character(md$orig.ident) == sample_id) || length(Images(object))) {
    stop("Invalid cleaned December 9 input for ", sample_id)
  }
  combined <- as.character(md$comb_subcluster)
  broad <- as.character(md$corrected_broad_label)
  assignment <- as.character(md$regional_assignment)
  for (j in seq_len(nrow(rules))) {
    rule <- rules[j, ]
    label_col <- label_columns[[j]]
    branch_label <- as.character(md[[label_col]])
    hit <- which(ids %in% targets[[j]])
    previous <- which(assignment == rule$branch & branch_label == rule$old)
    if (!identical(hit, previous) || !all(combined[hit] == rule$old)) {
      stop("Reviewed IDs differ from the old ", rule$branch, " cluster in ", sample_id)
    }
    branch_label[hit] <- rule$new
    combined[hit] <- rule$new
    broad[hit] <- rule$broad
    object[[label_col]] <- branch_label
    revised_manifest[[if (j == 1L) "vz_relabels" else "rl_relabels"]][i] <- length(hit)
  }
  if (!identical(map_corrected_broad_labels(combined, md$consensus_label), broad)) {
    stop("Corrected broad-label validation failed for ", sample_id)
  }
  object$comb_subcluster <- combined
  object$corrected_broad_label <- broad
  Idents(object) <- "comb_subcluster"
  saveRDS(object, clean_paths[[i]], compress = FALSE)
  object <- RenameCells(object, add.cell.id = sample_id)
  merged <- if (is.null(merged)) object else merge(merged, object, project = "Xenium_VZRL_Combined")
  rm(object, md)
  invisible(gc())
  log_downstream_memory(paste("MERGED SAMPLE", sample_id), merged)
}
if (!identical(unname(as.integer(colSums(revised_manifest[c("vz_relabels", "rl_relabels")]))), rules$cells)) {
  stop("The merged relabel totals do not match the reviewed branch revisions.")
}
message("Checking the new merge against December 9.")
original <- readRDS(source_rds)
before <- original[[]]
after <- merged[[]]
if (!identical(colnames(original), colnames(merged)) || anyDuplicated(colnames(merged)) ||
    ncol(merged) != sum(manifest$cells) || !identical(names(before), names(after))) {
  stop("The December 9 cell order, count or metadata columns changed.")
}
changed_columns <- c(label_columns, "comb_subcluster", "corrected_broad_label")
remaining <- setdiff(names(before), changed_columns)
if (!all(vapply(remaining, function(col) identical(before[[col]], after[[col]]), FALSE))) {
  stop("Unrelated metadata changed in the merge.")
}
expected_combined <- as.character(before$comb_subcluster)
expected_broad <- as.character(before$corrected_broad_label)
for (i in seq_len(nrow(rules))) {
  rule <- rules[i, ]
  idx <- match(targets[[i]], colnames(merged))
  if (anyNA(idx) || anyDuplicated(idx)) stop("Reviewed cell IDs were lost during merging.")
  expected_branch <- as.character(before[[label_columns[[i]]]])
  expected_branch[idx] <- rule$new
  if (!identical(expected_branch, as.character(after[[label_columns[[i]]]]))) stop("Unexpected branch-level change.")
  expected_combined[idx] <- rule$new
  expected_broad[idx] <- rule$broad
}
if (!identical(expected_combined, as.character(after$comb_subcluster)) ||
    !identical(expected_broad, as.character(after$corrected_broad_label))) stop("Unexpected combined label changes.")
vz_purkinje <- which(before$regional_assignment == "VZ" & before$VZ_subcluster == "Late-born Purkinjes 1")
if (length(vz_purkinje) != 52622L || !all(after$comb_subcluster[vz_purkinje] == "Late-born Purkinjes 1")) {
  stop("VZ Late-born Purkinjes 1 was not preserved.")
}
old_assay <- original[["Xenium"]]
new_assay <- merged[["Xenium"]]
count_layers <- Layers(old_assay, search = "^counts($|\\.)")
if (!length(count_layers) || !identical(count_layers, Layers(new_assay, search = "^counts($|\\.)"))) {
  stop("Raw count layers changed.")
}
for (layer in count_layers) {
  if (!identical(LayerData(old_assay, layer = layer), LayerData(new_assay, layer = layer))) {
    stop("Raw counts changed in ", layer)
  }
}
if (!identical(file.info(inputs)[, c("size", "mtime")], input_info)) stop("An input changed during analysis.")
rm(original, old_assay, new_assay, before, after)
invisible(gc())
Idents(merged) <- "comb_subcluster"
saveRDS(merged, out_rds, compress = FALSE)
write.csv(revised_manifest, out_manifest, row.names = FALSE)
write.csv(rules, file.path(out, "tables", "approved_relabel_summary.csv"), row.names = FALSE)
write.csv(data.frame(path = inputs, input_info), file.path(out, "tables", "input_provenance.csv"), row.names = FALSE)
writeLines(c("Verified December 9 cell IDs, order, raw counts and unrelated metadata.",
             paste("Samples:", length(sample_ids), "Cells:", ncol(merged)),
             paste("VZ cells relabeled:", rules$cells[1], "RL cells relabeled:", rules$cells[2]),
             paste("VZ Late-born Purkinjes 1 cells preserved:", length(vz_purkinje))),
           file.path(out, "COMPLETED.txt"))
message("Saved and verified rebuilt merge: ", out_rds)
