#!/usr/bin/env Rscript

# Compile the current consensus-stage Unknown marker workbooks into one
# population-level table for the Unknown-QC decision gate. This is read-only:
# it does not alter labels, QC decisions, routes, thresholds, or RDS objects.

rm(list = ls())

suppressPackageStartupMessages(library(here))
source(here("scripts", "R", "config.R"))
source(here("scripts", "R", "consensus_labels.R"))

args <- commandArgs(trailingOnly = TRUE)
valid_options <- c("--dry-run", "--overwrite")
unknown_options <- args[!args %in% valid_options]
if (length(unknown_options) || all(c("--dry-run", "--overwrite") %in% args)) {
  stop(
    "Usage: Rscript scripts/xenium_unknown_02a_compile_marker_review.R ",
    "[--dry-run|--overwrite]"
  )
}
dry_run <- "--dry-run" %in% args
overwrite <- "--overwrite" %in% args

if (!requireNamespace("readxl", quietly = TRUE)) {
  stop(
    "The 'readxl' package is required to inspect Unknown marker workbooks. ",
    "Restore it through the project renv environment; do not install it from ",
    "this production script."
  )
}

config <- load_pipeline_config()
production_paths <- get_production_output_paths(config)
qc_table_dir <- file.path(production_paths$annotation_root, "04_unknown_qc_review", "tables")
qc_template_path <- file.path(qc_table_dir, "Xenium_Unknown_QC_Review_Template.csv")
marker_workbook_dir <- file.path(
  production_paths$annotation_root,
  config$production$consensus_label_stage,
  "tables", "unknown_markers"
)
output_path <- file.path(qc_table_dir, "Xenium_Unknown_QC_Marker_Evidence.csv")

if (!file.exists(qc_template_path)) {
  stop("Unknown-QC review template is missing: ", qc_template_path)
}
review <- read.csv(
  qc_template_path, stringsAsFactors = FALSE, check.names = FALSE,
  na.strings = character()
)
required_review <- c("sample_id", "consensus_label", "seurat_clusters", "n_cells")
missing_review <- setdiff(required_review, names(review))
if (length(missing_review)) {
  stop("Unknown-QC review template lacks: ", paste(missing_review, collapse = ", "))
}
review$sample_id <- trimws(as.character(review$sample_id))
review$consensus_label <- trimws(as.character(review$consensus_label))
review$seurat_clusters <- trimws(as.character(review$seurat_clusters))
review_key <- paste(review$sample_id, review$consensus_label, sep = "\u001f")
if (!nrow(review) || anyNA(review_key) || any(!nzchar(review$sample_id)) ||
    any(!is_unknown_consensus_label(review$consensus_label)) || anyDuplicated(review_key)) {
  stop("Unknown-QC review template has invalid or duplicate population keys.")
}
if (anyNA(review$seurat_clusters) || any(!nzchar(review$seurat_clusters)) ||
    anyNA(suppressWarnings(as.integer(review$n_cells))) ||
    any(as.integer(review$n_cells) <= 0L)) {
  stop("Unknown-QC review template has invalid cluster IDs or cell counts.")
}

marker_workbook_path <- function(sample_id) {
  file.path(marker_workbook_dir, paste0(sample_id, "_Unknown_cluster_top20_markers.xlsx"))
}
workbook_paths <- vapply(unique(review$sample_id), marker_workbook_path, character(1))

if (dry_run) {
  compact_dry_run(
    "Compile current Unknown marker evidence for QC review",
    inputs = c(qc_template_path, workbook_paths),
    outputs = output_path,
    checks = c(`readxl package available` = TRUE)
  )
  quit(save = "no", status = 0L)
}

missing_workbooks <- workbook_paths[!file.exists(workbook_paths)]
if (length(missing_workbooks)) {
  stop("Missing Unknown marker workbook(s):\n- ", paste(missing_workbooks, collapse = "\n- "))
}
if (file.exists(output_path) && !overwrite) {
  stop(
    "Refusing to overwrite existing Unknown-QC marker evidence: ", output_path,
    "\nUse --overwrite only after reviewing the existing file."
  )
}

marker_required <- c(
  "rank", "gene", "unknown_label", "seurat_cluster", "p_val",
  "avg_log2FC", "pct.1", "pct.2", "p_val_adj"
)
marker_rows <- vector("list", nrow(review))
for (sample_id in unique(review$sample_id)) {
  workbook_path <- marker_workbook_path(sample_id)
  sample_index <- which(review$sample_id == sample_id)
  sample_labels <- review$consensus_label[sample_index]
  sheets <- readxl::excel_sheets(workbook_path)
  if (!setequal(sheets, sample_labels)) {
    stop(
      "Marker workbook sheets do not match current QC populations for ", sample_id,
      ". Missing sheets: ", paste(setdiff(sample_labels, sheets), collapse = ", "),
      "; unexpected sheets: ", paste(setdiff(sheets, sample_labels), collapse = ", "), "."
    )
  }

  for (i in sample_index) {
    consensus_label <- review$consensus_label[[i]]
    marker_table <- as.data.frame(
      readxl::read_excel(workbook_path, sheet = consensus_label, .name_repair = "minimal"),
      stringsAsFactors = FALSE, check.names = FALSE
    )
    missing_columns <- setdiff(marker_required, names(marker_table))
    if (length(missing_columns) || !nrow(marker_table)) {
      stop(
        "Marker sheet is missing required data: ", workbook_path, " / ",
        consensus_label,
        if (length(missing_columns)) paste0(" (missing ", paste(missing_columns, collapse = ", "), ")") else ""
      )
    }
    ranks <- suppressWarnings(as.integer(marker_table$rank))
    if (anyNA(ranks) || anyDuplicated(ranks) ||
        !identical(sort(ranks), seq_len(nrow(marker_table)))) {
      stop("Marker ranks are invalid: ", workbook_path, " / ", consensus_label)
    }
    marker_table <- marker_table[order(ranks), , drop = FALSE]
    marker_labels <- unique(trimws(as.character(marker_table$unknown_label)))
    marker_clusters <- unique(trimws(as.character(marker_table$seurat_cluster)))
    if (!identical(marker_labels, consensus_label) ||
        !identical(marker_clusters, review$seurat_clusters[[i]])) {
      stop("Marker sheet label or cluster does not match current QC review: ", workbook_path, " / ", consensus_label)
    }
    genes <- trimws(as.character(marker_table$gene))
    adjusted_p <- suppressWarnings(as.numeric(marker_table$p_val_adj))
    log2_fc <- suppressWarnings(as.numeric(marker_table$avg_log2FC))
    if (anyNA(genes) || any(!nzchar(genes)) || any(!is.finite(adjusted_p)) ||
        any(!is.finite(log2_fc))) {
      stop("Marker sheet contains invalid genes or statistics: ", workbook_path, " / ", consensus_label)
    }
    significant <- adjusted_p < 0.05
    marker_rows[[i]] <- data.frame(
      sample_id = sample_id,
      consensus_label = consensus_label,
      seurat_clusters = review$seurat_clusters[[i]],
      n_cells = as.integer(review$n_cells[[i]]),
      marker_top_n = nrow(marker_table),
      marker_adjusted_significant_n = sum(significant),
      marker_min_p_val_adj = min(adjusted_p),
      marker_max_avg_log2FC = max(log2_fc),
      marker_median_avg_log2FC = stats::median(log2_fc),
      marker_top_genes = paste(genes, collapse = ";"),
      marker_adjusted_significant_genes = paste(genes[significant], collapse = ";"),
      marker_workbook_path = normalizePath(workbook_path, mustWork = TRUE),
      stringsAsFactors = FALSE, check.names = FALSE
    )
  }
}
if (any(vapply(marker_rows, is.null, logical(1)))) {
  stop("Marker evidence is incomplete for one or more Unknown-QC populations.")
}
evidence <- do.call(rbind, marker_rows)
evidence_key <- paste(evidence$sample_id, evidence$consensus_label, sep = "\u001f")
if (!identical(evidence_key, review_key) || anyDuplicated(evidence_key)) {
  stop("Compiled marker evidence does not exactly match the current Unknown-QC review template.")
}

dir.create(qc_table_dir, recursive = TRUE, showWarnings = FALSE)
partial_path <- paste0(output_path, ".", Sys.getpid(), ".part")
on.exit(if (file.exists(partial_path)) unlink(partial_path), add = TRUE)
write.csv(evidence, partial_path, row.names = FALSE, na = "")
backup_path <- NULL
if (file.exists(output_path)) {
  backup_path <- paste0(output_path, ".backup_", Sys.getpid())
  if (!file.rename(output_path, backup_path)) stop("Could not preserve existing marker evidence.")
}
if (!file.rename(partial_path, output_path)) {
  if (!is.null(backup_path) && file.exists(backup_path)) file.rename(backup_path, output_path)
  stop("Could not move completed marker evidence into place: ", output_path)
}
if (!is.null(backup_path) && file.exists(backup_path)) unlink(backup_path)

message(
  "Wrote current marker evidence for ", nrow(evidence),
  " Unknown-QC populations: ", output_path
)
