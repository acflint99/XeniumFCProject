# Read-only configuration utilities for the fetal cerebellum Xenium pipeline.

# Print a single-line dry-run summary while retaining concise failure details.
# This helper only checks paths and logical conditions supplied by the caller;
# it never reads an analysis object or writes an output.
compact_dry_run <- function(stage,
                            inputs = character(),
                            outputs = character(),
                            checks = logical()) {
  if (length(stage) != 1L || is.na(stage) || !nzchar(stage)) {
    stop("stage must be one nonblank string.")
  }

  inputs <- as.character(inputs)
  outputs <- as.character(outputs)
  input_exists <- file.exists(inputs)
  output_exists <- file.exists(outputs)
  check_ok <- !is.na(checks) & as.logical(checks)
  dry_run_ok <- all(input_exists) && all(check_ok)

  fields <- c(
    paste("DRY-RUN", if (dry_run_ok) "PASS" else "FAIL"),
    stage
  )
  if (length(inputs)) {
    fields <- c(fields, paste0("inputs=", sum(input_exists), "/", length(inputs)))
  }
  if (length(outputs)) {
    fields <- c(
      fields,
      paste0("outputs-existing=", sum(output_exists), "/", length(outputs))
    )
  }
  if (length(checks)) {
    fields <- c(fields, paste0("checks=", sum(check_ok), "/", length(checks)))
  }
  cat(paste(fields, collapse = " | "), "\n", sep = "")

  missing_inputs <- inputs[!input_exists]
  if (length(missing_inputs)) {
    shown <- head(missing_inputs, 3L)
    suffix <- if (length(missing_inputs) > length(shown)) {
      paste0("; +", length(missing_inputs) - length(shown), " more")
    } else {
      ""
    }
    cat("  Missing inputs: ", paste(shown, collapse = "; "), suffix, "\n", sep = "")
  }

  if (length(checks) && any(!check_ok)) {
    check_names <- names(checks)
    if (is.null(check_names)) check_names <- rep("unnamed check", length(checks))
    check_names[!nzchar(check_names)] <- "unnamed check"
    cat("  Failed checks: ", paste(check_names[!check_ok], collapse = "; "), "\n", sep = "")
  }

  invisible(dry_run_ok)
}

find_pipeline_config <- function() {
  candidates <- c(
    here::here("config", "config.yml"),
    here::here("scripts", "config", "config.yml")
  )
  existing <- candidates[file.exists(candidates)]
  if (length(existing) == 0L) {
    stop("Could not find config/config.yml or scripts/config/config.yml.")
  }
  normalizePath(existing[[1]], mustWork = TRUE)
}

load_pipeline_config <- function(config_path = NULL) {
  if (!requireNamespace("yaml", quietly = TRUE)) {
    stop("The 'yaml' package is required to read config.yml.")
  }
  if (is.null(config_path)) config_path <- find_pipeline_config()
  config_path <- normalizePath(config_path, mustWork = TRUE)
  config <- yaml::read_yaml(config_path)
  attr(config, "config_path") <- config_path
  attr(config, "config_dir") <- dirname(config_path)
  config
}

resolve_config_path <- function(path, config) {
  candidates <- c(
    here::here(path),
    file.path(attr(config, "config_dir"), basename(path))
  )
  existing <- candidates[file.exists(candidates)]
  if (length(existing) > 0L) {
    return(normalizePath(existing[[1]], mustWork = TRUE))
  }
  candidates[[1]]
}

load_sample_manifest <- function(config = load_pipeline_config()) {
  path <- resolve_config_path(config$manifests$samples, config)
  if (!file.exists(path)) stop("Sample manifest not found: ", path)
  read.csv(path, check.names = FALSE, stringsAsFactors = FALSE, na.strings = character())
}

qc_expression_maxima <- function(qc_settings) {
  keys <- c("max_transcripts", "max_features")
  for (key in keys) {
    x <- qc_settings[[key]]
    if (!is.numeric(x) || length(x) != 1L || !is.finite(x) || x <= 0 || x != floor(x)) {
      stop("qc.", key, " must be one positive integer; update the active config/config.yml.")
    }
  }
  c(nCount_upper = qc_settings$max_transcripts, nFeature_upper = qc_settings$max_features)
}

load_slide_manifest <- function(config = load_pipeline_config()) {
  path <- resolve_config_path(config$manifests$slides, config)
  if (!file.exists(path)) stop("Slide manifest not found: ", path)
  read.csv(path, check.names = FALSE, stringsAsFactors = FALSE, na.strings = character())
}

get_production_output_paths <- function(config = load_pipeline_config()) {
  production <- config$production
  required <- c(
    "whole_tissue_resolution", "preprocessing_stage",
    "consensus_table_stage", "consensus_label_stage"
  )
  missing <- setdiff(required, names(production))
  if (length(missing)) {
    stop("Missing production configuration values: ", paste(missing, collapse = ", "))
  }

  stage_names <- unlist(production[required[-1L]], use.names = FALSE)
  if (anyNA(stage_names) || any(!nzchar(stage_names)) ||
      any(basename(stage_names) != stage_names)) {
    stop("Production stage names must be nonblank directory names without path components.")
  }

  resolution <- suppressWarnings(as.numeric(production$whole_tissue_resolution))
  if (length(resolution) != 1L || !is.finite(resolution) || resolution <= 0) {
    stop("production.whole_tissue_resolution must be one positive number.")
  }

  output_root <- here::here(config$project$outputs_dir)
  preprocessing_root <- file.path(
    output_root, "xenium", "preprocess", production$preprocessing_stage
  )
  annotation_root <- file.path(output_root, "xenium", "annotation")

  list(
    resolution = resolution,
    resolution_tag = sprintf("%.1f", resolution),
    preprocessing_root = preprocessing_root,
    preprocessing_rds_dir = file.path(preprocessing_root, "rds"),
    preprocessing_plot_dir = file.path(preprocessing_root, "plots"),
    annotation_root = annotation_root,
    label_transfer_dir = file.path(annotation_root, "01_label_transfer"),
    consensus_table_dir = file.path(
      annotation_root, production$consensus_table_stage, "tables"
    ),
    consensus_rds_dir = file.path(
      annotation_root, production$consensus_label_stage, "rds"
    ),
    consensus_plot_dir = file.path(
      annotation_root, production$consensus_label_stage, "plots"
    )
  )
}

load_resolution2_pilot_manifest <- function(config = load_pipeline_config()) {
  path <- resolve_config_path(config$manifests$resolution2_pilot_samples, config)
  if (!file.exists(path)) stop("Resolution-2.0 pilot manifest not found: ", path)
  read.csv(path, check.names = FALSE, stringsAsFactors = FALSE, na.strings = character())
}

load_reviewed_unknown_relabels <- function(config = load_pipeline_config()) {
  path <- resolve_config_path(config$manifests$reviewed_unknown_relabels, config)
  if (!file.exists(path)) stop("Reviewed Unknown-relabel manifest not found: ", path)
  read.csv(
    path, check.names = FALSE, stringsAsFactors = FALSE,
    na.strings = character()
  )
}

load_reviewed_unknown_qc <- function(config = load_pipeline_config()) {
  path <- resolve_config_path(config$manifests$reviewed_unknown_qc, config)
  if (!file.exists(path)) stop("Reviewed Unknown-QC manifest not found: ", path)
  read.csv(
    path, check.names = FALSE, stringsAsFactors = FALSE,
    na.strings = character()
  )
}

load_reference_broad_taxonomy_manifest <- function(config = load_pipeline_config()) {
  path <- resolve_config_path(config$manifests$reference_broad_taxonomy, config)
  if (!file.exists(path)) stop("Reference broad-taxonomy manifest not found: ", path)
  read.csv(
    path, check.names = FALSE, stringsAsFactors = FALSE,
    na.strings = character()
  )
}

load_reviewed_broad_reference_threshold_manifest <- function(
    config = load_pipeline_config()) {
  path <- resolve_config_path(
    config$manifests$reviewed_broad_reference_thresholds, config
  )
  if (!file.exists(path)) stop("Reviewed broad-threshold manifest not found: ", path)
  read.csv(
    path, check.names = FALSE, stringsAsFactors = FALSE,
    na.strings = c("", "NA")
  )
}

load_reviewed_residual_subcluster_labels <- function(
    config = load_pipeline_config()) {
  path <- resolve_config_path(
    config$manifests$reviewed_residual_subcluster_labels, config
  )
  if (!file.exists(path)) stop("Reviewed residual-label manifest not found: ", path)
  read.csv(
    path, check.names = FALSE, stringsAsFactors = FALSE,
    na.strings = character()
  )
}

get_sample_record <- function(sample_id,
                              samples = NULL,
                              config = load_pipeline_config()) {
  if (is.null(samples)) samples <- load_sample_manifest(config)
  matches <- which(samples$sample_id == sample_id)
  if (length(matches) != 1L) {
    stop("Expected exactly one manifest row for sample '", sample_id,
         "'; found ", length(matches), ".")
  }
  samples[matches, , drop = FALSE]
}

resolve_sample_paths <- function(sample_record, config = load_pipeline_config()) {
  if (nrow(sample_record) != 1L) stop("sample_record must contain exactly one row.")
  stats_file <- sample_record$cell_stats_file[[1]]
  if (!nzchar(stats_file)) stats_file <- config$inputs$cerebellum_cell_stats_file

  input_dir <- here::here(
    config$project$data_dir,
    sample_record$input_directory[[1]]
  )

  list(
    sample_id = sample_record$sample_id[[1]],
    input_dir = input_dir,
    cell_stats_file = stats_file,
    cell_stats_path = file.path(input_dir, stats_file)
  )
}

validate_pipeline_config <- function(config = load_pipeline_config(), check_files = FALSE) {
  errors <- character()
  add_error <- function(...) errors <<- c(errors, paste0(...))

  required_sections <- c(
    "project", "production", "manifests", "inputs", "qc", "initial_clustering",
    "label_transfer", "regional_subsets", "plotting"
  )
  missing_sections <- setdiff(required_sections, names(config))
  if (length(missing_sections)) {
    add_error("Missing config sections: ", paste(missing_sections, collapse = ", "))
  }

  samples <- load_sample_manifest(config)
  slides <- load_slide_manifest(config)
  resolution2_pilot <- load_resolution2_pilot_manifest(config)
  unknown_qc <- load_reviewed_unknown_qc(config)
  unknown_relabels <- load_reviewed_unknown_relabels(config)
  broad_taxonomy <- load_reference_broad_taxonomy_manifest(config)
  broad_thresholds <- load_reviewed_broad_reference_threshold_manifest(config)
  residual_labels <- load_reviewed_residual_subcluster_labels(config)

  required_sample_columns <- c(
    "sample_id", "input_directory", "input_layout", "cell_stats_file"
  )
  missing_sample_columns <- setdiff(required_sample_columns, names(samples))
  if (length(missing_sample_columns)) {
    add_error("Missing sample columns: ", paste(missing_sample_columns, collapse = ", "))
  }
  if (anyDuplicated(samples$sample_id)) add_error("Duplicate sample IDs found.")
  if (any(!nzchar(samples$sample_id))) add_error("Blank sample IDs found.")
  if (any(!samples$input_layout %in% c("single", "multi_sample_slide"))) {
    add_error("input_layout must be 'single' or 'multi_sample_slide'.")
  }

  required_unknown_relabel_columns <- c(
    "sample_id", "consensus_label", "VZ_subcluster", "RL_subcluster",
    "final_label", "review_notes"
  )
  missing_unknown_relabel_columns <- setdiff(
    required_unknown_relabel_columns, names(unknown_relabels)
  )
  if (length(missing_unknown_relabel_columns)) {
    add_error(
      "Missing reviewed Unknown-relabel columns: ",
      paste(missing_unknown_relabel_columns, collapse = ", ")
    )
  } else if (nrow(unknown_relabels)) {
    unknown_key_columns <- required_unknown_relabel_columns[1:4]
    unknown_keys <- do.call(
      paste,
      c(lapply(unknown_relabels[unknown_key_columns], trimws), sep = "\u001f")
    )
    if (any(vapply(
      unknown_relabels[required_unknown_relabel_columns],
      function(x) anyNA(x) || any(!nzchar(trimws(x))),
      logical(1)
    ))) {
      add_error("Reviewed Unknown-relabel rows must not contain blank values.")
    }
    if (anyDuplicated(unknown_keys)) {
      add_error("Duplicate reviewed Unknown-relabel annotation-pair keys found.")
    }
    if (any(!unknown_relabels$sample_id %in% samples$sample_id)) {
      add_error(
        "Reviewed Unknown-relabel manifest contains sample IDs absent from samples.csv."
      )
    }
    unknown_labels <- trimws(as.character(unknown_relabels$consensus_label))
    if (any(!grepl("^(unknown|Unknown|Unknown-[0-9]{2,})$", unknown_labels))) {
      add_error(
        "Reviewed Unknown-relabel consensus_label values must be Unknown or Unknown-##."
      )
    }
  }

  required_unknown_qc_columns <- c(
    "sample_id", "consensus_label", "decision", "review_notes"
  )
  missing_unknown_qc_columns <- setdiff(
    required_unknown_qc_columns, names(unknown_qc)
  )
  if (length(missing_unknown_qc_columns)) {
    add_error(
      "Missing reviewed Unknown-QC columns: ",
      paste(missing_unknown_qc_columns, collapse = ", ")
    )
  } else if (nrow(unknown_qc)) {
    unknown_qc_keys <- paste(
      trimws(unknown_qc$sample_id), trimws(unknown_qc$consensus_label),
      sep = "\u001f"
    )
    decisions <- tolower(trimws(unknown_qc$decision))
    if (anyNA(unknown_qc_keys) || any(!nzchar(trimws(unknown_qc$sample_id))) ||
        any(!grepl("^(Unknown|Unknown-[0-9]{2,})$", trimws(unknown_qc$consensus_label)))) {
      add_error("Reviewed Unknown-QC keys must contain valid sample and Unknown labels.")
    }
    if (anyDuplicated(unknown_qc_keys)) {
      add_error("Duplicate reviewed Unknown-QC keys found.")
    }
    if (any(!unknown_qc$sample_id %in% samples$sample_id)) {
      add_error("Reviewed Unknown-QC manifest contains sample IDs absent from samples.csv.")
    }
    if (any(!decisions %in% c("keep", "remove")) ||
        any(!nzchar(trimws(unknown_qc$review_notes)))) {
      add_error("Reviewed Unknown-QC rows require keep/remove decisions and review notes.")
    }
  }

  required_pilot_columns <- c("task_id", "sample_id", "PCW", "age_group")
  missing_pilot_columns <- setdiff(required_pilot_columns, names(resolution2_pilot))
  if (length(missing_pilot_columns)) {
    add_error(
      "Missing resolution-2.0 pilot columns: ",
      paste(missing_pilot_columns, collapse = ", ")
    )
  } else {
    pilot_task_ids <- suppressWarnings(as.integer(resolution2_pilot$task_id))
    if (!identical(pilot_task_ids, seq_len(nrow(resolution2_pilot)))) {
      add_error("Resolution-2.0 pilot task_id values must be consecutive and one-based.")
    }
    if (anyDuplicated(resolution2_pilot$sample_id)) {
      add_error("Duplicate resolution-2.0 pilot sample IDs found.")
    }
    if (any(!nzchar(resolution2_pilot$sample_id))) {
      add_error("Blank resolution-2.0 pilot sample IDs found.")
    }
    if (any(!nzchar(resolution2_pilot$PCW))) {
      add_error("Blank resolution-2.0 pilot PCW values found.")
    }
    pilot_manifest_counts <- vapply(
      resolution2_pilot$sample_id,
      function(sample_id) sum(samples$sample_id == sample_id),
      integer(1)
    )
    if (any(pilot_manifest_counts != 1L)) {
      add_error(
        "Every resolution-2.0 pilot sample must map to exactly one samples.csv row."
      )
    }
  }

  multi <- samples[samples$input_layout == "multi_sample_slide", , drop = FALSE]
  if (any(!nzchar(multi$cell_stats_file))) {
    add_error("Every multi-sample-slide component must have a cell_stats_file.")
  }

  if (anyDuplicated(slides$input_directory)) add_error("Duplicate slide directories found.")
  slide_members <- strsplit(slides$biological_samples, "|", fixed = TRUE)
  declared_counts <- suppressWarnings(as.integer(slides$n_biological_samples))
  observed_counts <- lengths(slide_members)
  if (!identical(declared_counts, as.integer(observed_counts))) {
    add_error("One or more slide sample counts do not match biological_samples.")
  }
  mapped_samples <- unlist(slide_members, use.names = FALSE)
  if (!setequal(mapped_samples, multi$sample_id)) {
    add_error("Multi-sample manifest rows and slide mappings do not contain the same samples.")
  }
  slide_lookup <- setNames(slides$input_directory, slides$input_directory)
  if (any(!multi$input_directory %in% names(slide_lookup))) {
    add_error("A multi-sample component refers to an unknown slide directory.")
  }

  required_regional_numeric <- c(
    "integration_dimensions_default", "post_qc_dimensions_observed",
    "umap_neighbors_post_qc", "neighbor_k_post_qc"
  )
  missing_regional_numeric <- setdiff(
    required_regional_numeric, names(config$regional_subsets)
  )
  if (length(missing_regional_numeric)) {
    add_error(
      "Missing regional_subsets numeric settings: ",
      paste(missing_regional_numeric, collapse = ", ")
    )
  }

  tryCatch(qc_expression_maxima(config$qc), error = function(e) add_error(conditionMessage(e)))
  numeric_checks <- c(
    mad_multiplier = config$qc$mad_multiplier,
    min_transcripts = config$qc$min_transcripts,
    min_features = config$qc$min_features,
    min_cell_area = config$qc$min_cell_area,
    max_control_percent = config$qc$max_control_percent,
    clustering_dimensions = config$initial_clustering$dimensions,
    clustering_resolution = config$initial_clustering$resolution,
    transfer_dimensions = config$label_transfer$dimensions,
    transfer_variable_features = config$label_transfer$variable_features,
    transfer_reference_cells_per_identity = config$label_transfer$reference_cells_per_identity,
    transfer_k_anchor = config$label_transfer$k_anchor,
    transfer_k_score = config$label_transfer$k_score,
    transfer_k_weight = config$label_transfer$k_weight,
    regional_integration_dimensions = config$regional_subsets$integration_dimensions_default,
    regional_post_qc_dimensions = config$regional_subsets$post_qc_dimensions_observed,
    regional_post_qc_umap_neighbors = config$regional_subsets$umap_neighbors_post_qc,
    regional_neighbor_k = config$regional_subsets$neighbor_k_post_qc
  )
  if (any(!is.finite(numeric_checks)) || any(numeric_checks <= 0)) {
    add_error("QC, clustering, and transfer numeric settings must be finite and positive.")
  }

  transfer_threshold <- suppressWarnings(as.numeric(
    config$label_transfer$prediction_score_threshold
  ))
  if (length(transfer_threshold) != 1L || !is.finite(transfer_threshold) ||
      transfer_threshold <= 0 || transfer_threshold >= 1) {
    add_error("label_transfer.prediction_score_threshold must be between 0 and 1.")
  }

  resolution5_transfer <- config$label_transfer$resolution5_all_samples
  if (is.null(resolution5_transfer)) {
    add_error("Missing label_transfer.resolution5_all_samples configuration.")
  } else {
    sampling_mode <- tolower(trimws(as.character(
      resolution5_transfer$reference_sampling
    )))
    if (length(sampling_mode) != 1L || !identical(sampling_mode, "full")) {
      add_error(
        "label_transfer.resolution5_all_samples.reference_sampling must be 'full'."
      )
    }
    min_margin <- suppressWarnings(as.numeric(
      resolution5_transfer$min_top2_mean_score_margin
    ))
    if (length(min_margin) != 1L || !is.finite(min_margin) ||
        min_margin < 0 || min_margin >= 1) {
      add_error(
        "label_transfer.resolution5_all_samples.min_top2_mean_score_margin ",
        "must be at least 0 and less than 1."
      )
    }
  }

  production_paths <- tryCatch(
    get_production_output_paths(config),
    error = function(e) {
      add_error(conditionMessage(e))
      NULL
    }
  )
  if (!is.null(production_paths) &&
      !identical(production_paths$resolution, 5)) {
    add_error(
      "The approved production.whole_tissue_resolution must remain 5; found ",
      production_paths$resolution, "."
    )
  }

  vz_labels <- unlist(config$regional_subsets$vz_broad_labels, use.names = FALSE)
  rl_labels <- unlist(config$regional_subsets$rl_broad_labels, use.names = FALSE)
  nonregional_labels <- unlist(
    config$regional_subsets$nonregional_broad_labels, use.names = FALSE
  )
  if (!length(vz_labels) || any(!nzchar(vz_labels)) || anyDuplicated(vz_labels)) {
    add_error("regional_subsets.vz_broad_labels must contain unique, nonblank labels.")
  }
  if (!"VZ" %in% vz_labels) {
    add_error(
      "regional_subsets.vz_broad_labels must include the explicit 'VZ' consensus label."
    )
  }
  if (!length(rl_labels) || any(!nzchar(rl_labels)) || anyDuplicated(rl_labels)) {
    add_error("regional_subsets.rl_broad_labels must contain unique, nonblank labels.")
  }
  if (!length(nonregional_labels) || any(!nzchar(nonregional_labels)) ||
      anyDuplicated(nonregional_labels)) {
    add_error(
      "regional_subsets.nonregional_broad_labels must contain unique, nonblank labels."
    )
  }
  all_route_labels <- c(vz_labels, rl_labels, nonregional_labels)
  if (anyDuplicated(all_route_labels)) {
    add_error("VZ, RL, and nonregional broad-label lists must not overlap.")
  }
  required_taxonomy_columns <- c("fine_label", "broad_label", "review_notes")
  missing_taxonomy_columns <- setdiff(required_taxonomy_columns, names(broad_taxonomy))
  if (length(missing_taxonomy_columns)) {
    add_error(
      "Missing reference broad-taxonomy columns: ",
      paste(missing_taxonomy_columns, collapse = ", ")
    )
  } else {
    broad_taxonomy$fine_label <- trimws(as.character(broad_taxonomy$fine_label))
    broad_taxonomy$broad_label <- trimws(as.character(broad_taxonomy$broad_label))
    if (anyNA(broad_taxonomy$fine_label) ||
        any(!nzchar(broad_taxonomy$fine_label)) ||
        anyDuplicated(broad_taxonomy$fine_label)) {
      add_error("Reference broad taxonomy requires unique, nonblank fine labels.")
    }
    if (anyNA(broad_taxonomy$broad_label) ||
        any(!broad_taxonomy$broad_label %in% c("VZ", "RL", "Other"))) {
      add_error("Reference broad taxonomy may use only VZ, RL, and Other.")
    }
    expected_taxonomy <- data.frame(
      fine_label = c(vz_labels, rl_labels, nonregional_labels),
      broad_label = c(
        rep("VZ", length(vz_labels)), rep("RL", length(rl_labels)),
        rep("Other", length(nonregional_labels))
      ),
      stringsAsFactors = FALSE
    )
    observed_taxonomy <- broad_taxonomy[c("fine_label", "broad_label")]
    expected_taxonomy <- expected_taxonomy[order(expected_taxonomy$fine_label), ]
    observed_taxonomy <- observed_taxonomy[order(observed_taxonomy$fine_label), ]
    rownames(expected_taxonomy) <- NULL
    rownames(observed_taxonomy) <- NULL
    if (!identical(expected_taxonomy, observed_taxonomy)) {
      add_error("Reference broad taxonomy and configured regional label lists disagree.")
    }
  }

  required_threshold_columns <- c(
    "reference", "min_broad_winner_score", "min_broad_top2_margin",
    "min_broad_winner_cell_fraction", "approved", "review_notes"
  )
  missing_threshold_columns <- setdiff(
    required_threshold_columns, names(broad_thresholds)
  )
  if (length(missing_threshold_columns)) {
    add_error(
      "Missing reviewed broad-threshold columns: ",
      paste(missing_threshold_columns, collapse = ", ")
    )
  } else {
    broad_thresholds$reference <- trimws(as.character(broad_thresholds$reference))
    if (anyDuplicated(broad_thresholds$reference) ||
        !setequal(broad_thresholds$reference, c("Aldinger", "Sepp", "Science"))) {
      add_error("Reviewed broad thresholds require one row per production reference.")
    }
    approved <- suppressWarnings(as.logical(broad_thresholds$approved))
    if (anyNA(approved)) {
      add_error("Reviewed broad-threshold approved values must be TRUE or FALSE.")
    } else if (any(approved)) {
      numeric_thresholds <- broad_thresholds[approved, c(
        "min_broad_winner_score", "min_broad_top2_margin",
        "min_broad_winner_cell_fraction"
      ), drop = FALSE]
      numeric_thresholds[] <- lapply(numeric_thresholds, function(x) {
        suppressWarnings(as.numeric(x))
      })
      threshold_matrix <- as.matrix(numeric_thresholds)
      if (any(!is.finite(threshold_matrix)) || any(threshold_matrix < 0) ||
          any(threshold_matrix > 1)) {
        add_error("Approved broad thresholds must be finite values in [0, 1].")
      }
      if (any(!nzchar(trimws(as.character(broad_thresholds$review_notes[approved]))))) {
        add_error("Approved broad thresholds require review notes.")
      }
    }
  }
  required_residual_label_columns <- c(
    "cluster", "final_label", "annotation_confidence",
    "positive_marker_support", "anti_marker_support",
    "cross_sample_support", "review_notes", "approved"
  )
  missing_residual_label_columns <- setdiff(
    required_residual_label_columns, names(residual_labels)
  )
  if (length(missing_residual_label_columns)) {
    add_error(
      "Missing reviewed residual-label columns: ",
      paste(missing_residual_label_columns, collapse = ", ")
    )
  } else if (nrow(residual_labels)) {
    residual_labels$cluster <- trimws(as.character(residual_labels$cluster))
    approved <- suppressWarnings(as.logical(residual_labels$approved))
    if (anyNA(residual_labels$cluster) || any(!nzchar(residual_labels$cluster)) ||
        anyDuplicated(residual_labels$cluster)) {
      add_error("Reviewed residual labels require unique, nonblank cluster IDs.")
    }
    if (anyNA(approved)) {
      add_error("Reviewed residual-label approved values must be TRUE or FALSE.")
    }
    if (any(approved) && any(vapply(
      residual_labels[approved, setdiff(required_residual_label_columns, "approved"), drop = FALSE],
      function(x) anyNA(x) || any(!nzchar(trimws(as.character(x)))), logical(1)
    ))) {
      add_error("Every approved residual label row requires complete evidence and review notes.")
    }
  }
  routing_method <- trimws(as.character(
    config$regional_subsets$unknown_routing_method
  ))
  if (!identical(routing_method, "reference_broad_2of3")) {
    add_error(
      "regional_subsets.unknown_routing_method must be 'reference_broad_2of3'."
    )
  }
  route_support <- suppressWarnings(as.integer(
    config$regional_subsets$unknown_route_min_reference_support
  ))
  if (length(route_support) != 1L || is.na(route_support) || route_support != 2L) {
    add_error(
      "regional_subsets.unknown_route_min_reference_support must remain 2."
    )
  }

  if (isTRUE(check_files)) {
    panel_path <- resolve_config_path(config$inputs$xenium_panel_genes, config)
    if (!file.exists(panel_path)) {
      add_error("Missing Xenium panel gene RDS: ", panel_path)
    }
    reference_paths <- unlist(config$inputs$references, use.names = FALSE)
    reference_paths <- vapply(
      reference_paths, resolve_config_path, character(1), config = config
    )
    missing_references <- reference_paths[!file.exists(reference_paths)]
    if (length(missing_references)) {
      add_error("Missing production reference RDS file(s): ",
                paste(missing_references, collapse = ", "))
    }
    for (i in seq_len(nrow(samples))) {
      paths <- resolve_sample_paths(samples[i, , drop = FALSE], config)
      if (!dir.exists(paths$input_dir)) {
        add_error("Missing input directory for ", paths$sample_id, ": ", paths$input_dir)
        next
      }
      if (!file.exists(paths$cell_stats_path)) {
        add_error("Missing cell-stat CSV for ", paths$sample_id, ": ", paths$cell_stats_path)
        next
      }
      header <- tryCatch(
        names(read.csv(
          paths$cell_stats_path,
          nrows = 0,
          comment.char = "#",
          check.names = FALSE,
          stringsAsFactors = FALSE
        )),
        error = function(e) character()
      )
      if (!"Cell ID" %in% header) {
        add_error("Cell-stat CSV lacks 'Cell ID' for ", paths$sample_id, ".")
      }
    }
  }

  if (length(errors)) {
    stop("Configuration validation failed:\n- ", paste(errors, collapse = "\n- "))
  }

  message(
    "Configuration valid: ", nrow(samples), " biological samples; ",
    nrow(slides), " multi-sample slide directories; file checks ",
    if (isTRUE(check_files)) "enabled; " else "disabled; ",
    nrow(resolution2_pilot), " resolution-2.0 pilot samples."
  )
  invisible(list(
    config = config,
    samples = samples,
    slides = slides,
    resolution2_pilot = resolution2_pilot
  ))
}
