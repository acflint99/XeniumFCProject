#!/usr/bin/env Rscript
# Add marker-informed, cluster-specific annotations to a lineage consensus RDS.
# Existing transferred and consensus metadata are retained unchanged.

args <- commandArgs(trailingOnly = TRUE)
usage <- "Usage: Rscript --max-ppsize=500000 scripts/apply_sc_xenium_lineage_marker_annotations.R --lineage=NAME --resolution=NUMBER [--dry-run] [--overwrite]"
if ("--help" %in% args) { cat(usage, "\n"); quit(save = "no") }
arg <- function(name) { x <- args[startsWith(args, paste0(name, "="))]; if (length(x) != 1L) stop(usage); sub(paste0("^", name, "="), "", x) }
lineage <- toupper(arg("--lineage")); resolution_text <- arg("--resolution"); resolution <- suppressWarnings(as.numeric(resolution_text))
valid <- args == "--dry-run" | args == "--overwrite" | startsWith(args, "--lineage=") | startsWith(args, "--resolution=")
if (any(!valid) || !is.finite(resolution)) stop(usage)
dry_run <- "--dry-run" %in% args
overwrite <- "--overwrite" %in% args

suppressPackageStartupMessages(library(here))
source(here("scripts", "R", "sc_xenium_lineage_contracts.R"))
contract <- sc_xenium_lineage_contract(lineage)
key <- tolower(lineage)
root <- here("outputs", "references", "zluo_fetal_sc", "lineage_refinement", key)
input <- file.path(root, "rds", paste0("02_xenium5k_xenium_", key, "_subclusters_cluster_consensus_res", resolution_text, ".rds"))
out <- file.path(root, "rds", paste0("02_xenium5k_xenium_", key, "_subclusters_cluster_consensus_res", resolution_text, "_marker_annotated.rds"))
out_dir <- file.path(root, paste0("cluster_consensus_res", resolution_text), "marker_annotation")
summary_path <- file.path(out_dir, paste0("ZluoSC_", lineage, "_marker_annotation.csv"))
manifest_path <- file.path(out_dir, paste0("ZluoSC_", lineage, "_marker_annotation_manifest.csv"))
map_path <- here("scripts", "sc_xenium_lineage_marker_annotations.csv")
outputs <- c(out, summary_path, manifest_path)
cat("Lineage:", lineage, "\nResolution:", resolution_text, "\nInput:", input, "\nOutput:", out, "\n")
if (!file.exists(input) || !file.exists(map_path)) stop("Missing required input(s): ", paste(c(input, map_path)[!file.exists(c(input, map_path))], collapse = ", "))
if (any(file.exists(outputs)) && !overwrite) stop("Refusing to overwrite existing marker-annotation output(s): ", out)
if (dry_run) { cat("Dry run successful: inputs exist; no RDS was loaded.", if (overwrite) " Existing marker-annotation RDS and summary files would be replaced." else "", "\n", sep=""); quit(save = "no") }

suppressPackageStartupMessages(library(Seurat))
object <- readRDS(input)
if (!inherits(object, "Seurat") || anyDuplicated(Cells(object)) || !identical(rownames(object[[]]), Cells(object))) stop("Input must be an aligned Seurat object.")
prefix <- paste0("xenium_", key, "_")
cluster_column <- paste0(prefix, "cluster_id")
consensus_column <- paste0(prefix, "cluster_weighted")
required <- c(cluster_column, consensus_column)
if (length(missing <- setdiff(required, colnames(object[[]])))) stop("Input lacks: ", paste(missing, collapse = ", "))
clusters <- as.character(object[[cluster_column, drop = TRUE]])
consensus <- as.character(object[[consensus_column, drop = TRUE]])
if (anyNA(clusters) || any(!nzchar(clusters)) || anyNA(consensus) || any(!nzchar(consensus))) stop("Invalid cluster or consensus metadata.")

mapping <- read.csv(map_path, stringsAsFactors = FALSE, check.names = FALSE)
mapping <- mapping[mapping$lineage == lineage & mapping$resolution == resolution, , drop = FALSE]
if (!nrow(mapping)) stop("No approved marker annotations found for ", lineage, " at resolution ", resolution_text)
if (anyDuplicated(mapping$cluster) || any(!mapping$cluster %in% unique(clusters))) stop("Marker mapping contains duplicate or invalid cluster IDs.")
if (anyNA(mapping$marker_annotation) || any(!nzchar(mapping$marker_annotation)) || anyNA(mapping$annotation_basis) || any(!nzchar(mapping$annotation_basis))) stop("Marker mapping contains empty annotations or evidence.")

marker_annotation <- consensus
annotation_basis <- rep("Transferred cluster consensus; not manually revised", length(clusters))
for (i in seq_len(nrow(mapping))) {
  cells <- clusters == as.character(mapping$cluster[[i]])
  marker_annotation[cells] <- mapping$marker_annotation[[i]]
  annotation_basis[cells] <- mapping$annotation_basis[[i]]
}
annotation_column <- paste0(prefix, "cluster_marker_annotation")
basis_column <- paste0(prefix, "cluster_marker_annotation_basis")
metadata <- data.frame(marker_annotation=marker_annotation, annotation_basis=annotation_basis, row.names=Cells(object))
colnames(metadata) <- c(annotation_column, basis_column)
object <- AddMetaData(object, metadata)

cluster_ids <- unique(clusters); number_ids <- suppressWarnings(as.numeric(cluster_ids)); cluster_ids <- cluster_ids[order(is.na(number_ids), number_ids, cluster_ids)]
summary <- do.call(rbind, lapply(cluster_ids, function(id) {
  cells <- clusters == id
  override <- mapping[mapping$cluster == id, , drop = FALSE]
  data.frame(lineage=lineage, resolution=resolution, cluster=id, cells=sum(cells), cluster_weighted_label=unique(consensus[cells]), marker_annotation=unique(marker_annotation[cells]), manual_marker_revision=nrow(override) == 1L, annotation_basis=unique(annotation_basis[cells]), stringsAsFactors=FALSE)
}))
if (anyDuplicated(summary$cluster) || any(summary$cells < 1L)) stop("Invalid marker-annotation summary.")
object@misc[[paste0(prefix, "marker_annotation")]] <- list(lineage=lineage, resolution=resolution, input_rds=normalizePath(input), mapping_csv=normalizePath(map_path), cluster_column=cluster_column, consensus_column=consensus_column, annotation_column=annotation_column, basis_column=basis_column, revised_clusters=as.character(mapping$cluster), created_at=format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z"))
dir.create(out_dir, recursive=TRUE, showWarnings=FALSE)
stage_dir <- file.path(out_dir, paste0(".marker_annotation_staging_", Sys.getpid()))
if (dir.exists(stage_dir)) stop("Unexpected pre-existing staging directory: ", stage_dir)
dir.create(stage_dir, recursive=FALSE, showWarnings=FALSE)
stage_outputs <- c(file.path(dirname(out), paste0(".", basename(out), ".staging_", Sys.getpid())), file.path(stage_dir, basename(c(summary_path, manifest_path))))
on.exit({ if (file.exists(stage_outputs[[1]])) unlink(stage_outputs[[1]], force=TRUE); if (dir.exists(stage_dir)) unlink(stage_dir, recursive=TRUE, force=TRUE) }, add=TRUE)
saveRDS(object, stage_outputs[[1]])
write.csv(summary, stage_outputs[[2]], row.names=FALSE)
write.csv(data.frame(filename=basename(outputs), lineage=lineage, resolution=resolution, input_rds=normalizePath(input), mapping_csv=normalizePath(map_path), stringsAsFactors=FALSE), stage_outputs[[3]], row.names=FALSE)
if (overwrite && any(file.exists(outputs))) unlink(outputs[file.exists(outputs)], force=TRUE)
if (!all(file.rename(stage_outputs, outputs))) stop("Unable to publish the complete marker-annotation RDS and summary set.")
cat("Wrote marker-informed annotations for ", lineage, "; manually revised clusters=", nrow(mapping), "\n", sep="")
