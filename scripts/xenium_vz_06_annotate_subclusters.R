#!/usr/bin/env Rscript

# Review post-QC VZ clusters or explicitly apply the reviewed labels.
rm(list = ls())

suppressPackageStartupMessages(library(here))
source(here("scripts", "R", "config.R"))
source(here("scripts", "R", "consensus_labels.R"))
source(here("scripts", "R", "subcluster_review_markers.R"))
source(here("scripts", "R", "xenium_replicate_marker_evidence.R"))

config <- load_pipeline_config()
args <- commandArgs(trailingOnly = TRUE)
resolution_args <- args[grepl("^--resolution=", args)]
if (length(resolution_args) > 1L) stop("Specify --resolution only once.")
subcluster_resolution <- if (length(resolution_args)) {
  suppressWarnings(as.numeric(sub("^--resolution=", "", resolution_args)))
} else {
  1.0
}
supported_review_resolutions <- c(0.5, 0.8, 1.0)
if (!is.finite(subcluster_resolution) ||
    !subcluster_resolution %in% supported_review_resolutions) {
  stop(
    "--resolution must be one of: ",
    paste(supported_review_resolutions, collapse = ", ")
  )
}
subcluster_resolution_label <- format(
  subcluster_resolution, scientific = FALSE, trim = TRUE
)
cluster_column <- paste0("Xenium_snn_res.", subcluster_resolution_label)
args <- args[!grepl("^--resolution=", args)]
revision_args <- args[grepl("^--label-revision=", args)]
if (length(revision_args) > 1L) stop("Specify --label-revision only once.")
label_revision <- sub("^--label-revision=", "", revision_args)
if (length(label_revision) && !grepl("^[a-z0-9][a-z0-9_-]*$", label_revision)) {
  stop("--label-revision must contain only lowercase letters, digits, _ or -.")
}
args <- args[!grepl("^--label-revision=", args)]
valid_options <- c(
  "--review-only", "--qc-only", "--apply-reviewed-labels", "--plots-only", "--umaps-only",
  "--dry-run", "--overwrite"
)
unknown_options <- args[startsWith(args, "--") & !args %in% valid_options]
if (length(unknown_options)) stop("Unknown option(s): ", paste(unknown_options, collapse = ", "))
if (any(!args %in% valid_options)) {
  stop(
    "Usage: Rscript scripts/xenium_vz_06_annotate_subclusters.R ",
    "(--review-only|--qc-only|--apply-reviewed-labels|--plots-only|--umaps-only) ",
    "[--resolution=0.5|0.8|1.0] [--label-revision=ID] [--dry-run|--overwrite]"
  )
}
review_only <- "--review-only" %in% args
qc_only <- "--qc-only" %in% args
apply_reviewed_labels <- "--apply-reviewed-labels" %in% args
if (length(label_revision) && !apply_reviewed_labels) {
  stop("--label-revision is only available when applying reviewed labels.")
}
plots_only <- "--plots-only" %in% args
umaps_only <- "--umaps-only" %in% args
dry_run <- "--dry-run" %in% args
overwrite <- "--overwrite" %in% args
if (dry_run && overwrite) stop("--dry-run and --overwrite cannot be combined.")
if (sum(c(review_only, qc_only, apply_reviewed_labels, plots_only, umaps_only)) != 1L) {
  stop(
    "Choose exactly one mode: --review-only, --qc-only, --apply-reviewed-labels, or ",
    "--plots-only/--umaps-only."
  )
}
production_resolution_label <- "1"
if ((plots_only || umaps_only) && !identical(subcluster_resolution_label, production_resolution_label)) {
  stop("--plots-only and --umaps-only require --resolution=", production_resolution_label,
       " for the approved production object.")
}

output_root <- here(config$project$outputs_dir)
plot_path <- file.path(output_root, "xenium", "vz", "06_subclusters", "plots")
table_path <- file.path(output_root, "xenium", "vz", "06_subclusters", "tables")
rds_dir <- file.path(output_root, "xenium", "vz", "06_subclusters", "rds")
merged_path <- file.path(output_root, "xenium", "vz", "05_post_qc", "rds", "Xenium_VZ_postQC.rds")
output_path <- file.path(rds_dir, "Xenium_VZ_subclusters.rds")
label_manifest_path <- file.path(table_path, "Xenium_VZ_subcluster_labels.csv")
review_top10_marker_path <- file.path(
  table_path,
  paste0(
    "VZ_RawSubcluster_postQC_top10_Markers_Res",
    subcluster_resolution_label,
    ".csv"
  )
)
review_top50_marker_path <- file.path(
  table_path,
  paste0(
    "VZ_RawSubcluster_postQC_top50_Markers_Res",
    subcluster_resolution_label,
    ".csv"
  )
)
review_top50_antimarker_path <- file.path(
  table_path,
  paste0(
    "VZ_RawSubcluster_postQC_top50_AntiMarkers_Res",
    subcluster_resolution_label,
    ".csv"
  )
)
review_manifest_path <- file.path(
  table_path,
  paste0(
    "Xenium_VZ_subcluster_review_manifest_Res",
    subcluster_resolution_label,
    ".csv"
  )
)
review_umap_path <- file.path(
  plot_path,
  paste0(
    "Xenium_VZ_RawSubcluster_postQC_UMAP_Res",
    subcluster_resolution_label,
    ".tif"
  )
)
review_focused_marker_availability_path <- file.path(
  table_path,
  paste0(
    "VZ_RawSubcluster_FocusedMarker_Availability_Res",
    subcluster_resolution_label,
    ".csv"
  )
)
review_focused_dotplot_tiff_path <- file.path(
  plot_path,
  paste0(
    "Xenium_VZ_RawSubcluster_FocusedMarker_DotPlot_Res",
    subcluster_resolution_label,
    ".tif"
  )
)
review_focused_dotplot_pdf_path <- file.path(
  plot_path,
  paste0(
    "Xenium_VZ_RawSubcluster_FocusedMarker_DotPlot_Res",
    subcluster_resolution_label,
    ".pdf"
  )
)
replicate_marker_dir <- file.path(
  table_path, paste0("replicate_marker_evidence_Res", subcluster_resolution_label)
)
replicate_marker_paths <- file.path(replicate_marker_dir, c(
  "Xenium_VZ_ReplicateAware_Marker_Evidence.csv",
  "Xenium_VZ_Positive_Marker_Candidates.csv",
  "Xenium_VZ_AntiMarker_Candidates.csv",
  "Xenium_VZ_Marker_Sample_Coverage.csv",
  "Xenium_VZ_ReplicateAware_Marker_Provenance.csv"
))
production_replicate_evidence_required <- identical(
  subcluster_resolution_label, production_resolution_label
)
review_outputs <- c(
  review_top10_marker_path, review_top50_marker_path,
  review_top50_antimarker_path,
  review_manifest_path, review_umap_path,
  review_focused_marker_availability_path,
  review_focused_dotplot_tiff_path, review_focused_dotplot_pdf_path
)
review_raw_qc_summary_path <- file.path(
  table_path,
  paste0(
    "Xenium_VZ_RawSubcluster_postQC_QC_Summary_Res",
    subcluster_resolution_label,
    ".csv"
  )
)
review_raw_qc_violin_path <- file.path(
  plot_path,
  paste0(
    "Xenium_VZ_RawSubcluster_postQC_QC_Violins_Res",
    subcluster_resolution_label,
    ".pdf"
  )
)
review_qc_outputs <- c(review_raw_qc_summary_path, review_raw_qc_violin_path)
if (length(label_revision)) {
  # Keep the reviewed source and evidence paths while isolating application outputs.
  revision_root <- file.path(output_root, "xenium", "vz", "06_subclusters", "revisions", label_revision)
  plot_path <- file.path(revision_root, "plots")
  table_path <- file.path(revision_root, "tables")
  rds_dir <- file.path(revision_root, "rds")
  output_path <- file.path(rds_dir, basename(output_path))
  label_manifest_path <- file.path(table_path, basename(label_manifest_path))
  message("VZ label revision output: ", revision_root)
}
expected_outputs <- c(
  output_path,
  label_manifest_path,
  file.path(table_path, "Xenium_VZ_Subcluster_QC_Summary.csv"),
  file.path(plot_path, "Xenium_VZ_Subcluster_QC_Violins.pdf"),
  file.path(plot_path, "Xenium_VZ_Subcluster_UMAP.tif"),
  file.path(plot_path, "Xenium_VZ_Lineage_Subcluster_UMAP.tif"),
  file.path(plot_path, "Xenium_VZ_SubclusterMarker_DotPlot.tif"),
  file.path(plot_path, "Xenium_VZ_SubclusterMarker_DotPlot.pdf"),
  file.path(plot_path, "Xenium_VZ_Lineage_SubclusterMarker_DotPlot.tif"),
  file.path(plot_path, "Xenium_VZ_Lineage_SubclusterMarker_DotPlot.pdf"),
  file.path(plot_path, "Xenium_VZ_Other_SubclusterMarker_DotPlot.tif"),
  file.path(plot_path, "Xenium_VZ_Other_SubclusterMarker_DotPlot.pdf"),
  file.path(plot_path, "Xenium_VZ_Subcluster_Top5_Heatmap.tif"),
  file.path(plot_path, "Xenium_VZ_Subcluster_Top5_Heatmap.pdf")
)
plot_refresh_outputs <- setdiff(expected_outputs, c(output_path, label_manifest_path))
umap_refresh_outputs <- c(
  file.path(plot_path, "Xenium_VZ_Subcluster_UMAP.tif"),
  file.path(plot_path, "Xenium_VZ_Lineage_Subcluster_UMAP.tif")
)

file_is_nonempty <- function(path) {
  info <- suppressWarnings(file.info(path))
  file.exists(path) && !is.na(info$size) && info$size > 0
}

file_set_signature <- function(paths) {
  if (!all(vapply(paths, file_is_nonempty, logical(1)))) return(NA_character_)
  info <- file.info(paths)
  paste(
    paste(
      normalizePath(paths, mustWork = TRUE),
      as.numeric(info$size), as.numeric(info$mtime), sep = "::"
    ),
    collapse = "||"
  )
}

replicate_marker_provenance_matches_input <- function() {
  provenance_path <- tail(replicate_marker_paths, 1L)
  if (!file.exists(merged_path) || !file.exists(provenance_path)) return(FALSE)
  provenance <- tryCatch(
    read.csv(provenance_path, stringsAsFactors = FALSE, check.names = FALSE),
    error = function(e) NULL
  )
  required <- c(
    "input_rds", "input_size", "input_mtime", "cluster_column",
    "inference_unit", "cell_level_p_values_used_for_inference"
  )
  if (is.null(provenance) || nrow(provenance) != 1L ||
      !all(required %in% names(provenance))) return(FALSE)
  input_info <- file.info(merged_path)
  identical(
    as.character(provenance$input_rds),
    normalizePath(merged_path, mustWork = TRUE)
  ) &&
    isTRUE(all.equal(as.numeric(provenance$input_size), as.numeric(input_info$size))) &&
    isTRUE(all.equal(as.numeric(provenance$input_mtime), as.numeric(input_info$mtime))) &&
    identical(as.character(provenance$cluster_column), cluster_column) &&
    identical(as.character(provenance$inference_unit), "biological sample") &&
    identical(as.logical(provenance$cell_level_p_values_used_for_inference), FALSE)
}

review_manifest_matches_input_file <- function() {
  if (!file.exists(merged_path) || !file.exists(review_manifest_path)) return(FALSE)
  review <- tryCatch(
    read.csv(review_manifest_path, stringsAsFactors = FALSE),
    error = function(e) NULL
  )
  if (is.null(review) || nrow(review) != 1L ||
      !all(c("input_size", "input_mtime", "cluster_column") %in% names(review))) {
    return(FALSE)
  }
  input_info <- file.info(merged_path)
  isTRUE(all.equal(as.numeric(review$input_size), as.numeric(input_info$size))) &&
    isTRUE(all.equal(as.numeric(review$input_mtime), as.numeric(input_info$mtime))) &&
    identical(as.character(review$cluster_column), cluster_column)
}

# Production review now includes its replicate-evidence prerequisite.
replicate_review_action <- if (review_only && production_replicate_evidence_required) {
  plan_replicate_marker_review(
    replicate_marker_paths, replicate_marker_provenance_matches_input(), overwrite
  )
} else "not_required"

if (dry_run) {
  mode_label <- if (review_only) {
    "VZ post-QC subcluster review"
  } else if (qc_only) {
    "VZ post-QC raw-subcluster QC"
  } else if (apply_reviewed_labels) {
    "VZ reviewed-label application"
  } else if (plots_only) {
    "VZ plot refresh"
  } else {
    "VZ UMAP refresh"
  }
  dry_inputs <- if (review_only) {
    c(
      merged_path,
      if (identical(replicate_review_action, "reuse")) replicate_marker_paths else character()
    )
  } else if (qc_only) {
    merged_path
  } else if (apply_reviewed_labels) {
    c(
      merged_path, review_outputs,
      if (production_replicate_evidence_required) replicate_marker_paths else character()
    )
  } else {
    output_path
  }
  dry_checks <- if (review_only && production_replicate_evidence_required) {
    c(replicate_evidence_can_build_or_reuse = replicate_review_action != "blocked")
  } else if (apply_reviewed_labels) {
    c(
      review_outputs_nonempty = all(vapply(review_outputs, file_is_nonempty, logical(1))),
      review_manifest_matches_input = review_manifest_matches_input_file(),
      replicate_marker_outputs_nonempty = !production_replicate_evidence_required ||
        all(vapply(replicate_marker_paths, file_is_nonempty, logical(1))),
      replicate_marker_provenance_matches_input = !production_replicate_evidence_required ||
        replicate_marker_provenance_matches_input()
    )
  } else logical()
  if (review_only && production_replicate_evidence_required) {
    cat("  Replicate marker evidence: ", replicate_review_action, "\n", sep = "")
    if (replicate_review_action == "blocked") {
      cat("  Existing evidence is partial or stale. Review it before explicitly using --overwrite.\n")
    }
  }
  compact_dry_run(
    mode_label,
    inputs = dry_inputs,
    outputs = if (review_only) {
      c(review_outputs, if (production_replicate_evidence_required &&
        replicate_review_action != "reuse") replicate_marker_paths else character())
    } else if (qc_only) {
      review_qc_outputs
    } else if (apply_reviewed_labels) {
      expected_outputs
    } else if (plots_only) {
      plot_refresh_outputs
    } else {
      umap_refresh_outputs
    },
    checks = dry_checks
  )
  quit(
    save = "no",
    status = if (all(file.exists(dry_inputs)) && all(dry_checks)) 0L else 1L
  )
}

if (plots_only || umaps_only) {
  if (!file.exists(output_path)) stop("Annotated VZ input not found: ", output_path)
} else if (!file.exists(merged_path)) {
  stop("VZ post-QC input not found: ", merged_path)
}
if (apply_reviewed_labels) {
  missing_review_outputs <- review_outputs[!file.exists(review_outputs)]
  if (length(missing_review_outputs)) {
    stop(
      "Run --review-only and inspect its outputs before applying VZ labels. Missing:\n- ",
      paste(missing_review_outputs, collapse = "\n- ")
    )
  }
  empty_review_outputs <- review_outputs[
    !vapply(review_outputs, file_is_nonempty, logical(1))
  ]
  if (length(empty_review_outputs)) {
    stop("VZ review outputs are empty:\n- ", paste(empty_review_outputs, collapse = "\n- "))
  }
}
if (apply_reviewed_labels && production_replicate_evidence_required) {
  missing_replicate_outputs <- replicate_marker_paths[
    !vapply(replicate_marker_paths, file_is_nonempty, logical(1))
  ]
  if (length(missing_replicate_outputs)) {
    stop(
      "Run xenium_vz_06a_build_replicate_marker_evidence.R before the ",
      "production ", cluster_column, " review. Missing or empty:\n- ",
      paste(missing_replicate_outputs, collapse = "\n- ")
    )
  }
  if (!replicate_marker_provenance_matches_input()) {
    stop(
      "VZ replicate-aware marker evidence does not match the current ",
      "post-QC object and ", cluster_column, "; rerun Stage 06a."
    )
  }
}
mode_outputs <- if (review_only) {
  review_outputs
} else if (qc_only) {
  review_qc_outputs
} else if (umaps_only) {
  umap_refresh_outputs
} else if (plots_only) {
  plot_refresh_outputs
} else {
  expected_outputs
}
existing_outputs <- mode_outputs[file.exists(mode_outputs)]
if (length(existing_outputs) && !overwrite) {
  stop(
    "Refusing to overwrite existing VZ ",
    if (review_only) "review" else if (qc_only) "raw-subcluster QC" else if (umaps_only) "UMAP" else if (plots_only) "plot" else "subcluster",
    " outputs:\n- ",
    paste(existing_outputs, collapse = "\n- "),
    "\nUse --overwrite only after reviewing them."
  )
}

suppressPackageStartupMessages({
  library(Seurat)
  library(harmony)
  library(dplyr)
  library(future)
  library(ggplot2)
  library(patchwork)
})
source(here("scripts", "color_palette.R"))

if (review_only && production_replicate_evidence_required) {
  if (replicate_review_action == "blocked") {
    stop("Existing VZ replicate evidence is partial or stale. ",
         "Inspect it before using --overwrite; no review outputs were written.")
  }
  if (replicate_review_action %in% c("build", "rebuild")) {
    message("Building VZ replicate-aware marker evidence before cluster review...")
    build_replicate_marker_evidence(
      "VZ", merged_path, cluster_column, replicate_marker_dir,
      overwrite = overwrite
    )
    # Release the builder's large local object before review loads its own object.
    invisible(gc(full = TRUE))
  } else {
    message("Reusing VZ replicate-aware marker evidence matched to the input.")
  }
  if (!all(vapply(replicate_marker_paths, file_is_nonempty, logical(1))) ||
      !replicate_marker_provenance_matches_input()) {
    stop("VZ replicate evidence is incomplete or fails input provenance validation.")
  }
}

vz_review_marker_sets <- if (!plots_only && !umaps_only) {
  add_palette_markers_to_review(
    focused_marker_sets = vz_focused_review_markers,
    palette_marker_sets = vz_markers,
    palette_object_name = "vz_markers"
  )
} else NULL

workers <- suppressWarnings(as.integer(Sys.getenv("VZ_SUBCLUSTER_WORKERS", unset = "1")))
if (is.na(workers) || workers < 1L) {
  stop("VZ_SUBCLUSTER_WORKERS must be a positive integer when set.")
}
allocated_cpus <- suppressWarnings(as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", unset = "1")))
if (is.na(allocated_cpus) || allocated_cpus < 1L) stop("Invalid SLURM_CPUS_PER_TASK.")
workers <- min(workers, allocated_cpus)
options(future.globals.maxSize = config$runtime$future_globals_max_gb_default * 1024^3)
plan(sequential)
set.seed(config$runtime$random_seed)

with_future_workers <- function(expr) {
  old_plan <- plan()
  on.exit(plan(old_plan), add = TRUE)
  if (workers > 1L) plan(multisession, workers = workers) else plan(sequential)
  force(expr)
}

check_mem <- function(step_label) {
  m <- gc(full = TRUE)
  message(paste0("\n[", Sys.time(), "] --- ", step_label, " ---"))
  message("Memory in use: ", round(sum(m[, 2]), 1), " MB\n")
}

dir.create(plot_path, recursive = TRUE, showWarnings = FALSE)
dir.create(table_path, recursive = TRUE, showWarnings = FALSE)
dir.create(rds_dir, recursive = TRUE, showWarnings = FALSE)

vz_umap_label_locations <- function(object) {
  locations <- as.data.frame(
    Embeddings(object, reduction = "umap_clean")[, 1:2, drop = FALSE]
  )
  colnames(locations) <- c("x", "y")
  locations$VZ_subcluster <- as.character(Idents(object))
  locations$label_color <- unname(vz_palette[locations$VZ_subcluster])
  if (anyNA(locations$label_color)) stop("VZ UMAP label lacks a registered color.")
  locations %>%
    group_by(VZ_subcluster) %>%
    summarise(x = median(x), y = median(y), label_color = first(label_color), .groups = "drop")
}

add_vz_umap_labels <- function(plot, label_locations) {
  plot +
    ggrepel::geom_label_repel(
      data = label_locations,
      aes(x = x, y = y, label = VZ_subcluster),
      inherit.aes = FALSE,
      size = 4,
      color = "black",
      fill = label_locations$label_color,
      fontface = "plain",
      label.size = 0.3,
      box.padding = 0.35,
      point.padding = 0.1,
      max.overlaps = Inf,
      segment.color = NA,
      max.iter = 30000,
      max.time = 10,
      seed = config$runtime$random_seed
    )
}

plot_vz_umaps <- function(object) {
  full_label_locations <- vz_umap_label_locations(object)
  p <- DimPlot(
    object,
    reduction = "umap_clean",
    label = FALSE,
    cols = vz_palette
  ) +
    ggtitle("Xenium Merged VZ Subclusters") +
    theme(legend.text = element_text(size = 8))
  p <- add_vz_umap_labels(p, full_label_locations)

  Cairo::CairoTIFF(
    filename = file.path(plot_path, "Xenium_VZ_Subcluster_UMAP.tif"),
    width = 12,
    height = 9,
    units = "in",
    res = 600
  )
  print(p)
  grDevices::dev.off()

  # Plot-only exclusion follows the registered lineage/Other taxonomy.
  # This does not filter cells from the saved annotated object.
  clusters_to_remove <- intersect(
    vz_other_subclusters,
    unique(as.character(Idents(object)))
  )
  object_subset <- if (length(clusters_to_remove)) {
    subset(object, idents = clusters_to_remove, invert = TRUE)
  } else {
    object
  }
  filtered_label_locations <- vz_umap_label_locations(object_subset)
  p2 <- DimPlot(
    object_subset,
    reduction = "umap_clean",
    label = FALSE,
    cols = vz_palette
  ) +
    ggtitle("Xenium VZ Lineage Subclusters") +
    theme(legend.text = element_text(size = 8))
  p2 <- add_vz_umap_labels(p2, filtered_label_locations)

  Cairo::CairoTIFF(
    filename = file.path(plot_path, "Xenium_VZ_Lineage_Subcluster_UMAP.tif"),
    width = 12,
    height = 9,
    units = "in",
    res = 600
  )
  print(p2)
  grDevices::dev.off()
  invisible(NULL)
}

if (umaps_only) {
  message("Loading the existing annotated VZ object for UMAP refresh...")
  obj <- readRDS(output_path)
  if (!"VZ_subcluster" %in% colnames(obj[[]])) {
    stop("Annotated VZ input lacks VZ_subcluster metadata.")
  }
  if (!"umap_clean" %in% Reductions(obj)) {
    stop("Annotated VZ input lacks the umap_clean reduction.")
  }
  if (!"Xenium" %in% Assays(obj)) stop("Annotated VZ input lacks the Xenium assay.")
  if (ncol(obj) == 0L) stop("Annotated VZ input contains zero cells.")

  observed_vz_labels <- unique(as.character(obj$VZ_subcluster))
  observed_vz_labels <- observed_vz_labels[
    !is.na(observed_vz_labels) & nzchar(observed_vz_labels)
  ]
  unsupported_vz_labels <- setdiff(observed_vz_labels, vz_subcluster_order)
  missing_vz_colors <- setdiff(observed_vz_labels, names(vz_palette))
  if (length(unsupported_vz_labels) || length(missing_vz_colors)) {
    stop(
      "Annotated VZ labels are not fully registered. Missing from order: ",
      if (length(unsupported_vz_labels)) {
        paste(unsupported_vz_labels, collapse = ", ")
      } else "none",
      "; missing from palette: ",
      if (length(missing_vz_colors)) {
        paste(missing_vz_colors, collapse = ", ")
      } else "none"
    )
  }
  active_vz_order <- vz_subcluster_order[vz_subcluster_order %in% observed_vz_labels]
  obj$VZ_subcluster <- factor(
    as.character(obj$VZ_subcluster),
    levels = active_vz_order
  )
  if (anyNA(obj$VZ_subcluster)) {
    stop("VZ_subcluster factor conversion introduced missing labels during UMAP refresh.")
  }
  Idents(obj) <- "VZ_subcluster"
  plot_vz_umaps(obj)
  message("VZ UMAP refresh complete; the annotated object was not modified.")
  quit(save = "no", status = 0L)
}

if (plots_only) {
  message("Loading the existing annotated VZ object for plot refresh...")
  obj <- readRDS(output_path)
  required_metadata <- c(
    "orig.ident", "consensus_label", "PCW", "VZ_subcluster",
    "nCount_Xenium", "nFeature_Xenium"
  )
  missing_metadata <- setdiff(required_metadata, colnames(obj[[]]))
  if (length(missing_metadata)) {
    stop("Annotated VZ input lacks metadata: ", paste(missing_metadata, collapse = ", "))
  }
  if (!"umap_clean" %in% Reductions(obj)) stop("Annotated VZ input lacks the umap_clean reduction.")
  if (!"Xenium" %in% Assays(obj)) stop("Annotated VZ input lacks the Xenium assay.")
  if (ncol(obj) == 0L) stop("Annotated VZ input contains zero cells.")

  observed_vz_labels <- unique(as.character(obj$VZ_subcluster))
  observed_vz_labels <- observed_vz_labels[
    !is.na(observed_vz_labels) & nzchar(observed_vz_labels)
  ]
  unsupported_vz_labels <- setdiff(observed_vz_labels, vz_subcluster_order)
  missing_vz_colors <- setdiff(observed_vz_labels, names(vz_palette))
  if (length(unsupported_vz_labels) || length(missing_vz_colors)) {
    stop(
      "Annotated VZ labels are not fully registered. Missing from order: ",
      if (length(unsupported_vz_labels)) {
        paste(unsupported_vz_labels, collapse = ", ")
      } else "none",
      "; missing from palette: ",
      if (length(missing_vz_colors)) {
        paste(missing_vz_colors, collapse = ", ")
      } else "none"
    )
  }
  active_vz_order <- vz_subcluster_order[vz_subcluster_order %in% observed_vz_labels]
  obj$VZ_subcluster <- factor(as.character(obj$VZ_subcluster), levels = active_vz_order)
  if (anyNA(obj$VZ_subcluster)) {
    stop("VZ_subcluster factor conversion introduced missing labels during plot refresh.")
  }
  Idents(obj) <- "VZ_subcluster"
} else {
obj <- readRDS(merged_path)
required_metadata <- c(
  "orig.ident", "consensus_label", "regional_consensus_label",
  "regional_consensus_label_pooled", "regional_unknown_label",
  "PCW", cluster_column
)
missing_metadata <- setdiff(required_metadata, colnames(obj[[]]))
if (length(missing_metadata)) stop("VZ post-QC input lacks metadata: ", paste(missing_metadata, collapse = ", "))
if (!validate_regional_unknown_labels(obj, obj$orig.ident)) {
  stop("VZ post-QC input has invalid sample-qualified Unknown labels.")
}
if (!"umap_clean" %in% Reductions(obj)) stop("VZ post-QC input lacks the umap_clean reduction.")
if (!"Xenium" %in% Assays(obj)) stop("VZ post-QC input lacks the Xenium assay.")
if (ncol(obj) == 0L) stop("VZ post-QC input contains zero cells.")

Idents(obj) <- cluster_column
current_clusters <- levels(Idents(obj))

if (qc_only) {
  DefaultAssay(obj) <- "Xenium"
  qc_columns <- c("nCount_Xenium", "nFeature_Xenium")
  missing_qc_columns <- setdiff(qc_columns, colnames(obj[[]]))
  if (length(missing_qc_columns)) {
    stop(
      "VZ post-QC input lacks QC metadata: ",
      paste(missing_qc_columns, collapse = ", ")
    )
  }
  if (anyNA(Idents(obj)) || any(!nzchar(as.character(Idents(obj))))) {
    stop("VZ post-QC input has missing or empty raw subcluster assignments.")
  }
  for (qc_column in qc_columns) {
    if (any(!is.finite(obj[[qc_column, drop = TRUE]]))) {
      stop("VZ post-QC input has non-finite values in ", qc_column, ".")
    }
  }

  raw_qc_stats <- obj[[]] %>%
    mutate(raw_cluster = factor(as.character(Idents(obj)), levels = current_clusters)) %>%
    group_by(raw_cluster) %>%
    summarise(
      cell_count = n(),
      median_counts = median(nCount_Xenium),
      mean_counts = mean(nCount_Xenium),
      median_features = median(nFeature_Xenium),
      mean_features = mean(nFeature_Xenium),
      .groups = "drop"
    ) %>%
    rename(cluster_id = raw_cluster)
  if (nrow(raw_qc_stats) != length(current_clusters)) {
    stop("Raw post-QC cluster QC summary is incomplete.")
  }
  write.csv(raw_qc_stats, review_raw_qc_summary_path, row.names = FALSE)

  grDevices::cairo_pdf(
    review_raw_qc_violin_path,
    width = max(12, 0.55 * length(current_clusters)), height = 8
  )
  for (qc_column in qc_columns) {
    print(
      VlnPlot(obj, features = qc_column, group.by = cluster_column, pt.size = 0) +
        ggtitle(paste0(
          "Xenium VZ raw post-QC cluster QC: ", qc_column,
          " (resolution ", subcluster_resolution_label, ")"
        )) +
        xlab("Raw post-QC cluster") +
        ylab(qc_column) +
        theme(
          axis.text.x = element_text(angle = 45, hjust = 1),
          legend.position = "none"
        )
    )
  }
  grDevices::dev.off()
  message("Wrote raw post-QC cluster QC summary: ", review_raw_qc_summary_path)
  message("Wrote raw post-QC cluster QC violins: ", review_raw_qc_violin_path)
  quit(save = "no", status = 0L)
}

if (review_only) {
  DefaultAssay(obj) <- "Xenium"
  check_mem("STARTING POST-QC SUBCLUSTER REVIEW")
  message(Sys.time(), ": identifying raw VZ cluster markers for review...")
  all_markers <- with_future_workers(
    FindAllMarkers(
      obj,
      only.pos = FALSE,
      min.pct = 0.25,
      logfc.threshold = 0.25,
      test.use = "wilcox",
      max.cells.per.ident = 1000,
      random.seed = config$runtime$random_seed
    )
  )
  if (!nrow(all_markers)) stop("No VZ post-QC markers were returned for review.")
  positive_markers <- all_markers %>% filter(avg_log2FC > 0)
  anti_markers <- all_markers %>% filter(avg_log2FC < 0)
  if (!nrow(positive_markers)) stop("No positive VZ post-QC markers were returned for review.")
  if (!nrow(anti_markers)) stop("No VZ post-QC anti-markers were returned for review.")
  top10_markers <- positive_markers %>%
    group_by(cluster) %>%
    slice_max(n = 10, order_by = avg_log2FC, with_ties = FALSE) %>%
    ungroup()
  top50_markers <- positive_markers %>%
    group_by(cluster) %>%
    slice_max(n = 50, order_by = avg_log2FC, with_ties = FALSE) %>%
    ungroup()
  write.csv(top10_markers, review_top10_marker_path, row.names = FALSE)
  write.csv(top50_markers, review_top50_marker_path, row.names = FALSE)
  top50_antimarkers <- anti_markers %>%
    group_by(cluster) %>%
    slice_min(n = 50, order_by = avg_log2FC, with_ties = FALSE) %>%
    ungroup()
  write.csv(top50_antimarkers, review_top50_antimarker_path, row.names = FALSE)

  p_review <- DimPlot(
    obj,
    reduction = "umap_clean",
    group.by = cluster_column,
    label = TRUE,
    label.size = 4,
    repel = TRUE,
    raster = TRUE
  ) +
    ggtitle(
      paste0(
        "VZ post-QC raw clusters - resolution ",
        subcluster_resolution_label
      )
    ) +
    theme_classic()
  Cairo::CairoTIFF(
    filename = review_umap_path,
    width = 12,
    height = 9,
    units = "in",
    res = 600
  )
  print(p_review)
  grDevices::dev.off()

  message(Sys.time(), ": generating focused VZ lineage-marker DotPlot...")
  write_focused_marker_dotplot(
    object = obj,
    marker_sets = vz_review_marker_sets,
    assay = "Xenium",
    group_by = cluster_column,
    branch = "VZ",
    resolution_label = subcluster_resolution_label,
    availability_path = review_focused_marker_availability_path,
    tiff_path = review_focused_dotplot_tiff_path,
    pdf_path = review_focused_dotplot_pdf_path
  )

  input_info <- file.info(merged_path)
  write.csv(
    data.frame(
      input_rds = normalizePath(merged_path, mustWork = TRUE),
      input_size = as.numeric(input_info$size),
      input_mtime = as.numeric(input_info$mtime),
      cells = ncol(obj),
      cluster_column = cluster_column,
      clusters = paste(current_clusters, collapse = "|"),
      random_seed = config$runtime$random_seed,
      min_pct = 0.25,
      logfc_threshold = 0.25,
      max_cells_per_ident = 1000,
      marker_table_depths = "10_positive|50_positive|50_anti",
      focused_marker_panel = paste(
        "vz_focused_review_markers",
        "color_palette.R::vz_markers",
        sep = " + "
      ),
      focused_marker_signature = focused_marker_set_signature(
        vz_review_marker_sets
      ),
      replicate_marker_evidence_signature = if (
        production_replicate_evidence_required
      ) file_set_signature(replicate_marker_paths) else "not_required_nonproduction_resolution",
      replicate_marker_inference_unit = if (
        production_replicate_evidence_required
      ) "biological sample" else "not_required_nonproduction_resolution",
      cell_level_marker_use = "descriptive ranking and visual review only",
      stringsAsFactors = FALSE
    ),
    review_manifest_path,
    row.names = FALSE
  )
  message("VZ post-QC review outputs are ready. No subcluster labels were applied.")
  quit(save = "no", status = 0L)
}

review <- read.csv(review_manifest_path, stringsAsFactors = FALSE)
required_review_columns <- c(
  "input_rds", "input_size", "input_mtime", "cells", "cluster_column", "clusters",
  "random_seed", "marker_table_depths", "focused_marker_panel",
  "focused_marker_signature", "replicate_marker_evidence_signature",
  "replicate_marker_inference_unit", "cell_level_marker_use"
)
if (nrow(review) != 1L || !all(required_review_columns %in% names(review))) {
  stop("VZ review manifest is invalid; rerun --review-only.")
}
input_info <- file.info(merged_path)
review_is_current <-
  identical(as.character(review$input_rds), normalizePath(merged_path, mustWork = TRUE)) &&
  isTRUE(all.equal(as.numeric(review$input_size), as.numeric(input_info$size))) &&
  isTRUE(all.equal(as.numeric(review$input_mtime), as.numeric(input_info$mtime))) &&
  identical(as.integer(review$cells), as.integer(ncol(obj))) &&
  identical(as.character(review$cluster_column), cluster_column) &&
  identical(as.character(review$clusters), paste(current_clusters, collapse = "|")) &&
  identical(as.integer(review$random_seed), as.integer(config$runtime$random_seed)) &&
  identical(
    as.character(review$marker_table_depths),
    "10_positive|50_positive|50_anti"
  ) &&
  identical(
    as.character(review$focused_marker_panel),
    "vz_focused_review_markers + color_palette.R::vz_markers"
  ) &&
  identical(
    as.character(review$focused_marker_signature),
    focused_marker_set_signature(vz_review_marker_sets)
  ) &&
  identical(
    as.character(review$replicate_marker_evidence_signature),
    if (production_replicate_evidence_required) {
      file_set_signature(replicate_marker_paths)
    } else "not_required_nonproduction_resolution"
  ) &&
  identical(
    as.character(review$replicate_marker_inference_unit),
    if (production_replicate_evidence_required) {
      "biological sample"
    } else "not_required_nonproduction_resolution"
  ) &&
  identical(
    as.character(review$cell_level_marker_use),
    "descriptive ranking and visual review only"
  )
if (!review_is_current) {
  stop("VZ post-QC input or clusters changed after review; rerun --review-only.")
}

# Resolution-1 label map approved after review on 2026-12-07. Raw clusters,
# cell IDs, sample IDs, and all pre-existing metadata are retained unchanged.
# Clusters 7, 12, and 21 share a broad Cycling Progenitors display label while
# their raw cluster IDs remain distinct. The historical resolution-0.8 map
# remains available.
reviewed_label_maps <- list(
  "0.8" = c(
    "0" = "Patterning PCs",
    "1" = "Bergmann Glia",
    "2" = "Maturing PCs",
    "3" = "MLIs",
    "4" = "RG Progenitors",
    "5" = "Early-born PCs",
    "6" = "Late-born PCs",
    "7" = "eCN",
    "8" = "Pre-OPCs",
    "9" = "GABA Progenitors",
    "10" = "Cycling Glia",
    "11" = "iCN",
    "12" = "Astrocytes/Ependyma",
    "13" = "Cycling Glia",
    "14" = "RL VZ",
    "15" = "Maturing PCs",
    "16" = "Golgi Cells",
    "17" = "Differentiating GCs",
    "18" = "OPCs",
    "19" = "VZPs",
    "20" = "GABA Interneurons",
    "21" = "iCN",
    "22" = "Unresolved",
    "23" = "Patterning PCs",
    "24" = "Maturing PCs"
  ),
  "1" = c(
    "0" = "Patterning Purkinjes",
    "1" = "Bergmann Glia",
    "2" = "Radial Glia",
    "3" = "GABA Progenitors",
    "4" = "Early-born Purkinjes",
    "5" = "Astroglia",
    "6" = "Maturing Purkinjes",
    "7" = "Cycling Progenitors",
    "8" = "iCN",
    "9" = "Golgi Cells",
    "10" = "Late-born Purkinjes 1",
    "11" = "Immature Neurons", # Purkinje affiliation remains unresolved.
    "12" = "Cycling Progenitors",
    "13" = "MLIs",
    "14" = "Pre-OPCs",
    "15" = "Late-born Purkinjes 2",
    "16" = "VZPs",
    "17" = "RL VZ",
    "18" = "OPCs",
    "19" = "Ependymal Cells",
    # Approved 2026-12-10 after reference and per-cell marker review.
    "20" = "Glial Progenitors",
    "21" = "Cycling Progenitors",
    "22" = "Mature UBCs",
    "23" = "Cycling VZPs",
    "24" = "Cycling Purkinjes",
    "25" = "Unresolved",
    "26" = "Unresolved",
    "27" = "Unresolved",
    "28" = "Unresolved"
  )
)
if (identical(subcluster_resolution_label, "1") && ncol(obj) != 1362769L) {
  stop(
    "The approved resolution-1 VZ label map requires the reviewed 1,362,769-cell input; ",
    "review changed inputs before labeling."
  )
}

new_labels <- reviewed_label_maps[[subcluster_resolution_label]]
if (is.null(new_labels) || !length(new_labels)) {
  stop(
    "No reviewed VZ label map is configured for ", cluster_column, ". ",
    "Run --review-only, inspect the resolution-specific UMAP and top-10/top-50 ",
    "marker tables, then add the approved cluster-to-label mapping to ",
    "reviewed_label_maps."
  )
}

missing_label_mappings <- setdiff(current_clusters, names(new_labels))
unused_label_mappings <- setdiff(names(new_labels), current_clusters)
if (length(missing_label_mappings) || length(unused_label_mappings)) {
  stop(
    "VZ label mapping does not exactly match ", cluster_column, ". Missing: ",
    if (length(missing_label_mappings)) paste(missing_label_mappings, collapse = ", ") else "none",
    "; unused: ",
    if (length(unused_label_mappings)) paste(unused_label_mappings, collapse = ", ") else "none"
  )
}
if (anyNA(new_labels) || any(!nzchar(new_labels))) stop("VZ label mapping contains missing or blank labels.")

reviewed_labels <- unique(unname(new_labels))
labels_missing_from_order <- setdiff(reviewed_labels, vz_subcluster_order)
labels_missing_from_palette <- setdiff(reviewed_labels, names(vz_palette))
if (length(labels_missing_from_order) || length(labels_missing_from_palette)) {
  stop(
    "Reviewed VZ labels are not fully registered. Missing from order: ",
    if (length(labels_missing_from_order)) {
      paste(labels_missing_from_order, collapse = ", ")
    } else "none",
    "; missing from palette: ",
    if (length(labels_missing_from_palette)) {
      paste(labels_missing_from_palette, collapse = ", ")
    } else "none"
  )
}

obj <- RenameIdents(obj, new_labels)

# Final metadata assignment
obj$VZ_subcluster <- Idents(obj)

write.csv(
  data.frame(
    cluster_id = names(new_labels),
    VZ_subcluster = unname(new_labels),
    source_column = cluster_column,
    input_rds = merged_path,
    output_rds = output_path,
    stringsAsFactors = FALSE
  ),
  label_manifest_path,
  row.names = FALSE
)
saveRDS(obj, output_path, compress = FALSE)

# 3. APPLY STANDARDIZED ORDERING
# We use 'subcluster_order' from your color_palette.R script
obj$VZ_subcluster <- factor(Idents(obj), levels = vz_subcluster_order)
if (anyNA(obj$VZ_subcluster)) {
  stop("VZ_subcluster factor conversion introduced missing labels.")
}
Idents(obj) <- "VZ_subcluster"
active_vz_order <- vz_subcluster_order[
  vz_subcluster_order %in% unique(as.character(obj$VZ_subcluster))
]
}

DefaultAssay(obj) <- "Xenium"

# Export Merged Cluster QC Statistics
merged_qc_stats <- obj@meta.data %>%
  group_by(VZ_subcluster) %>%
  summarise(
    cell_count = n(),
    median_counts = median(nCount_Xenium),
    mean_counts = mean(nCount_Xenium),
    median_features = median(nFeature_Xenium),
    .groups = 'drop'
  )

write.csv(merged_qc_stats,
          file.path(table_path, "Xenium_VZ_Subcluster_QC_Summary.csv"),
          row.names = FALSE)

# QC Violin Plot
# 1. Define the QC features you want to plot
qc_features <- c("nCount_Xenium", "nFeature_Xenium")

# 3. Open the PDF device
pdf_path <- file.path(plot_path, "Xenium_VZ_Subcluster_QC_Violins.pdf")
grDevices::cairo_pdf(pdf_path, width = 12, height = 8)

# 4. Loop through features and print each to a new page
for (feat in qc_features) {
  message("Plotting: ", feat)

  p <- VlnPlot(
    obj,
    features = feat,
    group.by = "VZ_subcluster",
    cols = vz_palette,
    pt.size = 0      # Remove points for speed and smaller file size
  ) +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1),
      axis.title.y = element_text(size = 12, face = "bold"), # Explicitly style Y
      legend.position = "none"
    ) +
    ylab(feat) +
    ggtitle(paste("Xenium VZ Subcluster QC-", feat))

  # Printing the plot inside the loop sends it to the PDF device
  print(p)
}

# 5. Close the device to finalize the file
dev.off()

message("Individual QC plots saved to: ", pdf_path)

# 4. UMAPS WITH CONSISTENT COLORS AND WHITE, LINE-FREE LABEL BOXES
plot_vz_umaps(obj)

# 5. DOTPLOT WITH REVERSED ORDER
# Create a temporary reversed factor for the Y-axis
# (Reverse the levels of the factor to get VZP at the top)
obj$VZ_subcluster_rev <- factor(as.character(Idents(obj)), levels = rev(vz_subcluster_order))
Idents(obj) <- "VZ_subcluster_rev"

# The production DotPlots use only the approved compact marker lists. The main
# plot contains their unique union across every VZ subcluster; the split plots
# below show the same markers within the VZ-lineage and Other identity groups.
available_vz_features <- rownames(obj[["Xenium"]])
requested_compact_vz_markers <- unlist(
  active_vz_dotplot_markers(active_vz_order), use.names = FALSE
)
missing_compact_vz_markers <- setdiff(
  requested_compact_vz_markers, available_vz_features
)
if (length(missing_compact_vz_markers)) {
  stop(
    "Compact VZ DotPlot marker genes are absent from the Xenium assay: ",
    paste(missing_compact_vz_markers, collapse = ", ")
  )
}
p1 <- workflow_dotplot(obj,
              features = active_vz_dotplot_markers(active_vz_order),
              assay = "Xenium",
              cols = c("lightgrey", "red"),
              dot.scale = 6,
              cluster.idents = FALSE) +
  RotatedAxis() +
  theme(
    axis.text.x = element_text(size = 12, face = "italic"),
    axis.text.y = element_text(size = 12, face = "plain")
  ) +
  ggtitle("Xenium VZ Subcluster Markers")

dotplot_dimensions <- workflow_dotplot_dimensions(p1)
dotplot_width <- dotplot_dimensions[["width"]]
dotplot_height <- dotplot_dimensions[["height"]]
dotplot_grob <- workflow_dotplot_grob(p1, strip_colors = vz_dotplot_strip_colors)

Cairo::CairoTIFF(
  filename = file.path(plot_path, paste0("Xenium_VZ_SubclusterMarker_DotPlot.tif")),
  width = dotplot_width,
  height = dotplot_height,
  units = "in",
  res = 600
)
grid::grid.newpage()
grid::grid.draw(dotplot_grob)
grDevices::dev.off()
ggplot2::ggsave(
  file.path(plot_path, "Xenium_VZ_SubclusterMarker_DotPlot.pdf"),
  dotplot_grob, device = grDevices::cairo_pdf, width = dotplot_width, height = dotplot_height
)

active_vz_lineage <- intersect(vz_dotplot_lineage_subclusters, active_vz_order)
active_vz_other <- intersect(vz_dotplot_other_subclusters, active_vz_order)
if (!length(active_vz_lineage) || !length(active_vz_other)) {
  stop("Both VZ lineage and Other identities are required for split DotPlots.")
}

build_vz_split_dotplot <- function(marker_sets, identities, title) {
  workflow_dotplot(
    obj,
    features = marker_sets,
    assay = "Xenium",
    idents = rev(identities),
    cols = c("lightgrey", "red"),
    dot.scale = 6,
    cluster.idents = FALSE,
    scale = length(identities) > 1L
  ) +
    RotatedAxis() +
    theme(
      axis.text.x = element_text(size = 12, face = "italic"),
      axis.text.y = element_text(size = 12, face = "plain")
    ) +
    ggtitle(title)
}

save_vz_split_dotplot <- function(plot, filename_stem) {
  is_other <- identical(filename_stem, "Xenium_VZ_Other_SubclusterMarker_DotPlot")
  if (is_other) plot <- plot + theme(legend.box = "vertical")
  dimensions <- workflow_dotplot_dimensions(
    plot, minimum_width = if (is_other) 6 else 9,
    feature_spacing = if (is_other) 0.22 else 0.28
  )
  width <- dimensions[["width"]]
  height <- dimensions[["height"]] + if (is_other) 0.5 else 0
  display <- workflow_dotplot_grob(plot, strip_colors = vz_dotplot_strip_colors)
  Cairo::CairoTIFF(
    filename = file.path(plot_path, paste0(filename_stem, ".tif")),
    width = width,
    height = height,
    units = "in",
    res = 600
  )
  grid::grid.newpage()
  grid::grid.draw(display)
  grDevices::dev.off()
  ggplot2::ggsave(
    file.path(plot_path, paste0(filename_stem, ".pdf")),
    display, device = grDevices::cairo_pdf, width = width, height = height
  )
}

p_vz_lineage <- build_vz_split_dotplot(
  active_vz_dotplot_markers(active_vz_lineage, "lineage"),
  active_vz_lineage,
  "VZ Lineage Subclusters: Compact Markers"
)
save_vz_split_dotplot(
  p_vz_lineage,
  "Xenium_VZ_Lineage_SubclusterMarker_DotPlot"
)

p_vz_other <- build_vz_split_dotplot(
  active_vz_dotplot_markers(active_vz_other, "other"),
  active_vz_other,
  "VZ Other Subclusters: Compact Markers"
)
save_vz_split_dotplot(
  p_vz_other,
  "Xenium_VZ_Other_SubclusterMarker_DotPlot"
)

# ----------------------------------------------------------------
# 6. GENERATE TOP 5 MARKERS HEATMAP
# ----------------------------------------------------------------
check_mem("STARTING HEATMAP GENERATION")

# DotPlots deliberately use a reversed temporary identity order. Restore the
# approved developmental order before deriving heatmap markers and cells.
Idents(obj) <- "VZ_subcluster"

# 1. Identify Markers (if not already in environment from earlier)
# We use a lower max.cells.per.ident to speed up the heatmap calculation
message("Finding top 5 markers for heatmap...")
heatmap_markers <- with_future_workers(
  FindAllMarkers(
    obj,
    only.pos = TRUE,
    min.pct = 0.25,
    logfc.threshold = 0.25,
    max.cells.per.ident = 500,
    random.seed = config$runtime$random_seed
  )
)

# 2. Extract top 5 per cluster
top5_markers <- heatmap_markers %>%
  group_by(cluster) %>%
  slice_max(n = 5, order_by = avg_log2FC) %>%
  ungroup() %>%
  mutate(cluster = factor(cluster, levels = active_vz_order)) %>%
  arrange(cluster, desc(avg_log2FC), gene) %>%
  pull(gene) %>%
  unique()

# 3. Scale the data for the specific markers only
# (Necessary for DoHeatmap to show relative expression)
# Just run the plot on a temporary scaled version:
temp_obj <- ScaleData(obj, features = top5_markers, verbose = FALSE)
heatmap_obj <- subset(temp_obj, downsample = 100, seed = config$runtime$random_seed)
heatmap_obj$VZ_subcluster <- factor(
  as.character(heatmap_obj$VZ_subcluster), levels = active_vz_order
)
heatmap_obj$VZ_subcluster <- droplevels(heatmap_obj$VZ_subcluster)
Idents(heatmap_obj) <- "VZ_subcluster"

# Long resolution-1 labels require more space than the historical fixed
# 14-inch layout; derive a readable size from the observed cluster count.
heatmap_width <- max(18, 2 + 0.8 * length(levels(heatmap_obj$VZ_subcluster)))
heatmap_height <- 12

# 4. Create Heatmap
# We downsample to 100 cells per group and use vertical labels for readability.
p4 <- DoHeatmap(
  heatmap_obj,
  features = top5_markers,
  group.by = "VZ_subcluster",
  group.colors = unname(vz_palette[levels(heatmap_obj$VZ_subcluster)]),
  size = 4,
  angle = 90,
  draw.lines = TRUE,
  raster = FALSE
) +
  scale_fill_viridis_c(option = "viridis", name = "Z-Score", na.value = "white") +
  guides(color = "none") +
  theme(
    axis.text.y = element_text(size = 6, face = "italic"),
    plot.title = element_text(hjust = 0.5, face = "bold")
  ) +
  ggtitle("Top 5 Markers per VZ Subcluster")

# 4. SAVE AS PDF
ggplot2::ggsave(
  file.path(plot_path, paste0("Xenium_VZ_Subcluster_Top5_Heatmap.pdf")),
  p4, width = heatmap_width, height = heatmap_height, device = grDevices::cairo_pdf
)

# 5. Save the Heatmap
Cairo::CairoTIFF(
  filename = file.path(plot_path, paste0("Xenium_VZ_Subcluster_Top5_Heatmap.tif")),
  width = heatmap_width,
  height = heatmap_height,
  units = "in",
  res = 600
)
print(p4)
grDevices::dev.off()

check_mem("HEATMAP COMPLETE")

plan("sequential")

missing_or_empty_outputs <- mode_outputs[
  !vapply(mode_outputs, file_is_nonempty, logical(1))
]
if (length(missing_or_empty_outputs)) {
  stop(
    "VZ Stage 6 did not create every required nonempty output:\n- ",
    paste(missing_or_empty_outputs, collapse = "\n- ")
  )
}

check_mem("PIPELINE COMPLETE - FILE SAVED")
