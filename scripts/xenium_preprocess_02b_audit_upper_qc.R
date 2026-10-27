#!/usr/bin/env Rscript
# Read-only sensitivity audit; never filters or writes a Seurat object.
# HPC estimate: 2-15 min/sample (low confidence; RDS/raw-table I/O dominates).
# --list/--dry-run: <1 min, paths/small manifests only, no RDS loads.

upper_qc_optional_morphology <- function(z, field, ids) {
  if (length(z) != length(ids)) stop("Morphology/cell length mismatch: ", field)
  # read.csv may infer an entirely missing column as logical. Missing optional
  # morphology is unavailable evidence, never zero and never a cell exclusion.
  if (is.logical(z) && all(is.na(z))) z <- rep(NA_real_, length(z))
  if (is.character(z)) {
    missing <- is.na(z) | !nzchar(trimws(z))
    parsed <- suppressWarnings(as.numeric(z))
    malformed <- !missing & is.na(parsed) & !is.nan(parsed)
    if (any(malformed)) stop("Invalid raw field: ", field, "; nonnumeric values in ", sum(malformed),
      " cells. Examples (cell=value): ", paste(head(paste0(ids[malformed], "=", z[malformed]), 3), collapse = ", "))
    parsed[missing] <- NA_real_
    z <- parsed
  }
  if (!is.numeric(z)) stop("Invalid raw field: ", field, "; expected numeric values or missing entries, got ", class(z)[1])
  if (any(is.nan(z))) {
    warning(field, ": converting ", sum(is.nan(z)), " raw NaN values to unavailable morphology (NA). Cells: ",
      paste(head(ids[is.nan(z)], 3), collapse = ", "), call. = FALSE)
    z[is.nan(z)] <- NA_real_
  }
  bad <- is.infinite(z) | (!is.na(z) & z < 0)
  if (field == "nucleus_count") bad <- bad | (!is.na(z) & is.finite(z) & z != floor(z))
  if (any(bad)) stop("Invalid raw field: ", field, "; ", sum(bad),
    " negative/non-finite", if (field == "nucleus_count") "/noninteger" else "", " values. Examples (cell=value): ",
    paste(head(paste0(ids[bad], "=", z[bad]), 3), collapse = ", "))
  if (anyNA(z)) warning(field, ": ", sum(is.na(z)), "/", length(z),
    " cropped cells lack optional morphology; retaining NA and reporting availability.", call. = FALSE)
  z
}

upper_qc_compare <- function(meta, thresholds, max_counts, max_features) {
  flags <- atlas_qc_flags(meta, thresholds)
  if (any(meta$nCount_Xenium < 0 | meta$nFeature_Xenium < 0 |
          meta$nFeature_Xenium > meta$nCount_Xenium | meta$cell_area <= 0 |
          meta$percent_control < 0 | meta$percent_control > 100)) stop("Invalid QC metrics.")
  if (max_counts < thresholds$nCount_lower || max_features < thresholds$nFeature_lower) {
    stop("Scenario upper bounds are below stored lower bounds.")
  }
  upper <- flags$high_counts | flags$high_features
  other <- rowSums(flags[setdiff(names(flags), c("high_counts", "high_features"))]) > 0
  current <- !upper & !other
  group <- ifelse(current, "current_pass", ifelse(!upper, "other_failure",
    ifelse(other, "upper_expression_plus_other_failure",
      ifelse(flags$high_counts & flags$high_features, "both_upper_only",
        ifelse(flags$high_counts, "high_counts_only", "high_features_only")))))
  scenarios <- list(current = current,
    proposed_fixed = !other & meta$nCount_Xenium <= max_counts & meta$nFeature_Xenium <= max_features,
    no_expression_upper = !other)
  summary <- do.call(rbind, lapply(names(scenarios), function(s) {
    keep <- scenarios[[s]]
    data.frame(scenario = s, total_cells = nrow(meta), retained = sum(keep),
      removed = sum(!keep), retained_percent = 100 * mean(keep),
      recovered_vs_current = sum(keep & !current), newly_excluded_vs_current = sum(!keep & current))
  }))
  patterns <- apply(flags, 1, function(z) if (any(z)) paste(names(flags)[z], collapse = "+") else "pass")
  tab <- table(patterns)
  failures <- rbind(data.frame(kind = "individual_nonexclusive", reason = names(flags), n_cells = colSums(flags)),
    data.frame(kind = "exclusive_combination", reason = names(tab), n_cells = as.integer(tab)))
  list(flags = flags, group = group, upper_only = upper & !other,
    current = current, scenarios = scenarios, summary = summary, failures = failures)
}

upper_qc_review <- function(cells, n) {
  # Deterministic, evenly spaced severity ranks; intentionally not a prevalence sample.
  candidates <- which(cells$audit_upper_expression_only)
  candidates <- candidates[order(cells$audit_upper_severity[candidates], cells$cell_id[candidates])]
  chosen <- if (length(candidates)) candidates[unique(round(seq(1, length(candidates),
    length.out = min(n, length(candidates)))))] else integer()
  selected <- cells[chosen, , drop = FALSE]
  selected$review_role <- rep("upper_expression_only", nrow(selected))
  selected$paired_candidate_id <- selected$cell_id
  selected$pair_distance_um <- rep(NA_real_, nrow(selected))
  passed <- which(cells$audit_current_pass)
  if (length(chosen) && !length(passed)) stop("Cannot select nearby controls: no current passing cells.")
  if (!length(chosen)) return(selected)
  nearest <- vapply(chosen, function(i) {
    distance2 <- (cells$audit_x_um[passed] - cells$audit_x_um[i])^2 +
      (cells$audit_y_um[passed] - cells$audit_y_um[i])^2
    passed[which.min(distance2)]
  }, integer(1))
  control <- cells[nearest, , drop = FALSE]
  control$review_role <- "nearby_current_pass"
  control$paired_candidate_id <- selected$cell_id
  selected$pair_distance_um <- sqrt((selected$audit_x_um - control$audit_x_um)^2 +
    (selected$audit_y_um - control$audit_y_um)^2)
  control$pair_distance_um <- selected$pair_distance_um
  rbind(selected, control)
}

main <- function() {
  args <- commandArgs(trailingOnly = TRUE)
  if ("--help" %in% args) {
    cat("Read-only upper-QC audit. Run on HPC with the project R/renv environment.\n",
      "--list | (--sample ID | --task N) [--dry-run]\n",
      "[--max-counts 2000] [--max-features 1000] [--review-n 30]\n",
      "[--markers CALB1,PAX2,ATOH1,NEUROD1,SOX2,SLC1A3,PDGFRA,AIF1,PECAM1]\n",
      "[--output-dir PATH] (relative paths resolve from the here project root)\n",
      "Fixed maxima are sensitivity scenarios, not approved QC changes.\n",
      "All area/lower/control bounds remain fixed in every scenario.\n",
      "No overwrite mode: existing sample output directories are refused.\n")
    return(invisible(NULL))
  }
  script_arg <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1])
  script <- normalizePath(gsub("~+~", " ", script_arg, fixed = TRUE), mustWork = TRUE)
  scripts <- dirname(script)
  for (p in c("here", "yaml")) if (!requireNamespace(p, quietly = TRUE)) stop("Missing project dependency: ", p)
  source(file.path(scripts, "R", "config.R"), local = TRUE)
  # Make the validated flag helper available to upper_qc_compare without changing its source.
  source(file.path(scripts, "R", "atlas_qc.R"), local = environment(upper_qc_compare))
  opts <- list(); i <- 1L
  flags <- c("--list", "--dry-run")
  valued <- c("--sample", "--task", "--max-counts", "--max-features", "--review-n", "--markers", "--output-dir")
  while (i <= length(args)) {
    key <- args[i]
    if (!key %in% c(flags, valued) || !is.null(opts[[key]])) stop("Unknown/repeated option: ", key)
    if (key %in% flags) opts[[key]] <- TRUE else {
      i <- i + 1L
      if (i > length(args) || startsWith(args[i], "--")) stop("Missing value: ", key)
      opts[[key]] <- args[i]
    }
    i <- i + 1L
  }
  config <- load_pipeline_config(); samples <- load_sample_manifest(config)
  atlas_keys(samples, "sample_id", "Sample manifest")
  if (isTRUE(opts[["--list"]])) {
    if (length(opts) != 1L) stop("Use --list alone.")
    write.table(data.frame(task = seq_len(nrow(samples)), sample_id = samples$sample_id),
      stdout(), sep = "\t", quote = FALSE, row.names = FALSE)
    return(invisible(NULL))
  }
  value <- function(key, default) if (is.null(opts[[key]])) default else opts[[key]]
  integer_option <- function(key, default) {
    x <- suppressWarnings(as.numeric(value(key, default)))
    if (length(x) != 1L || !is.finite(x) || x < 1 || x != floor(x)) stop("Expected positive integer: ", key)
    x
  }
  if (sum(c(!is.null(opts[["--sample"]]), !is.null(opts[["--task"]]))) != 1L) stop("Choose exactly one --sample ID or --task N.")
  task <- if (!is.null(opts[["--sample"]])) match(opts[["--sample"]], samples$sample_id) else integer_option("--task", NA)
  if (is.na(task) || task > nrow(samples)) stop("Sample/task is not in the active manifest.")
  sample <- samples$sample_id[task]
  max_counts <- integer_option("--max-counts", 2000)
  max_features <- integer_option("--max-features", 1000)
  review_n <- integer_option("--review-n", 30)
  markers <- trimws(strsplit(value("--markers", "CALB1,PAX2,ATOH1,NEUROD1,SOX2,SLC1A3,PDGFRA,AIF1,PECAM1"), ",", fixed = TRUE)[[1]])
  if (!length(markers) || any(!nzchar(markers)) || anyDuplicated(markers)) stop("Provide unique nonblank markers.")
  root <- here::here(config$project$outputs_dir, "xenium", "preprocess")
  cropped_path <- file.path(root, "01_cropped", "rds", paste0(sample, "_CB.rds"))
  qc_path <- file.path(root, "02_qc", "rds", paste0(sample, "_CB_QC.rds"))
  raw <- resolve_sample_paths(samples[task, , drop = FALSE], config)
  raw_candidates <- file.path(raw$input_dir, c("cells.csv.gz", "cells.csv"))
  raw_path <- raw_candidates[which(file.exists(raw_candidates))[1]]
  if (is.na(raw_path)) raw_path <- raw_candidates[1]
  out <- file.path(here::here(value("--output-dir", file.path(root, "02b_upper_qc_audit"))), sample)
  required <- c(cropped_path, qc_path, raw_path, raw$cell_stats_path)
  output_names <- c("cells.csv.gz", "scenarios.csv", "failures.csv", "thresholds.csv", "marker_summary.csv",
    "morphology_summary.csv", "review_cells.csv", "review_template.csv", "spatial_and_distributions.pdf",
    "provenance.csv", "parameters.txt", "COMPLETE.txt")
  cat("Sample: ", sample, " | task: ", task, "/", nrow(samples), "\nOutput: ", out, "\n", sep = "")
  if (isTRUE(opts[["--dry-run"]])) {
    ok <- compact_dry_run("Upper QC audit: paths only; no RDS loaded", inputs = required,
      outputs = file.path(out, output_names), checks = c(fresh_sample_directory = !file.exists(out)))
    if (!ok) stop("Preflight failed; no analysis or writes performed.")
    return(invisible(NULL))
  }
  if (file.exists(out)) stop("Output directory exists; choose a fresh --output-dir: ", out)
  if (any(!file.exists(required))) stop("Missing inputs: ", paste(required[!file.exists(required)], collapse = "; "))
  for (p in c("SeuratObject", "Matrix")) if (!requireNamespace(p, quietly = TRUE)) stop("Missing project dependency: ", p)
  started <- Sys.time()
  message("Reading cropped RDS; no normalization, clustering, filtering, or object writes.")
  object <- readRDS(cropped_path)
  if (!inherits(object, "Seurat")) stop("Expected cropped Seurat object.")
  ids <- colnames(object); meta <- object[[]]
  if (!identical(rownames(meta), ids) || !length(ids) || anyDuplicated(ids) || anyNA(ids) || any(!nzchar(ids))) stop("Invalid cropped cell IDs/alignment.")
  if (any(startsWith(names(meta), "audit_")) || "cell_id" %in% names(meta)) stop("Reserved audit_/cell_id metadata names already present.")
  if ("sample_id" %in% names(meta) && (anyNA(meta$sample_id) || any(meta$sample_id != sample))) stop("Conflicting sample_id metadata.")
  get_counts <- function(assay) {
    if (!assay %in% names(object@assays)) stop("Missing assay: ", assay)
    layers <- SeuratObject::Layers(object[[assay]])
    if (!identical(grep("^counts($|\\.)", layers, value = TRUE), "counts")) stop("Expected one unsplit counts layer: ", assay)
    x <- SeuratObject::GetAssayData(object[[assay]], layer = "counts")
    if (!identical(colnames(x), ids)) stop("Counts cell order mismatch: ", assay)
    z <- if (inherits(x, "sparseMatrix")) x@x else as.vector(x)
    if (any(!is.finite(z) | z < 0 | z != floor(z))) stop("Invalid counts: ", assay)
    x
  }
  counts <- get_counts("Xenium")
  if (anyDuplicated(rownames(counts))) stop("Duplicate gene names.")
  controls_expected <- c("BlankCodeword", "ControlCodeword", "ControlProbe", "GenomicControl")
  controls_present <- intersect(controls_expected, names(object@assays))
  controls <- rep(0, length(ids))
  for (a in controls_present) controls <- controls + Matrix::colSums(get_counts(a))
  computed <- list(nCount_Xenium = Matrix::colSums(counts), nFeature_Xenium = Matrix::colSums(counts > 0))
  computed$percent_control <- 100 * controls / (computed$nCount_Xenium + controls)
  computed$percent_control[is.na(computed$percent_control)] <- 0
  for (k in names(computed)) {
    if (k %in% names(meta) && (!is.numeric(meta[[k]]) || any(!is.finite(meta[[k]])) || any(abs(meta[[k]] - computed[[k]]) > 1e-7))) stop("Stored/recomputed metric mismatch: ", k)
    meta[[k]] <- computed[[k]]
  }
  marker_status <- data.frame(marker = markers, available = markers %in% rownames(counts))
  available <- markers[marker_status$available]
  # Densify only the small selected-marker slice, not the whole count matrix.
  marker_values <- as.data.frame(t(as.matrix(counts[available, , drop = FALSE])), check.names = FALSE)
  names(marker_values) <- if (length(available)) paste0("audit_marker_count_", available) else character()
  rm(counts, object); gc()
  qc <- atlas_metadata(qc_path)
  audit <- upper_qc_compare(meta, qc$thresholds, max_counts, max_features)
  if (!setequal(rownames(qc$metadata), ids[audit$current])) stop("Stored thresholds do not reproduce retained cell IDs. Audit aborted.")
  aligned <- meta[rownames(qc$metadata), , drop = FALSE]
  for (k in c(names(computed), "cell_area")) {
    if (!k %in% names(qc$metadata) || !is.numeric(qc$metadata[[k]]) ||
        any(!is.finite(qc$metadata[[k]])) || any(abs(aligned[[k]] - qc$metadata[[k]]) > 1e-7)) stop("Retained QC metrics differ: ", k)
  }
  crop <- read.csv(raw$cell_stats_path, comment.char = "#", check.names = FALSE, stringsAsFactors = FALSE)
  atlas_keys(crop, "Cell ID", "Crop list")
  if (!setequal(crop$`Cell ID`, ids)) stop("Crop list does not exactly match cropped object IDs.")
  morphology <- atlas_read_csv(raw_path); atlas_keys(morphology, "cell_id", "Raw cell table")
  if (!all(c("x_centroid", "y_centroid", "cell_area") %in% names(morphology))) stop("Raw cells lack centroids/cell_area.")
  index <- match(ids, morphology$cell_id)
  if (anyNA(index)) stop("Cropped cells unmatched in raw cell table.")
  morphology <- morphology[index, , drop = FALSE]
  for (k in c("x_centroid", "y_centroid", "cell_area")) {
    if (!is.numeric(morphology[[k]]) || any(!is.finite(morphology[[k]]))) stop("Invalid raw field: ", k)
  }
  if (any(morphology$cell_area <= 0) || any(abs(morphology$cell_area - meta$cell_area) > .011)) stop("Raw and cropped cell areas disagree; resolve provenance before auditing thresholds.")
  cells <- data.frame(cell_id = ids, meta, check.names = FALSE)
  cells$sample_id <- sample
  cells$audit_x_um <- morphology$x_centroid; cells$audit_y_um <- morphology$y_centroid
  cells$audit_transcripts_per_um2 <- meta$nCount_Xenium / meta$cell_area
  cells$audit_nucleus_area <- cells$audit_nucleus_count <- rep(NA_real_, length(ids))
  cells$audit_nucleus_area_was_nan <- cells$audit_nucleus_count_was_nan <- rep(FALSE, length(ids))
  for (k in c("nucleus_area", "nucleus_count")) if (k %in% names(morphology)) {
    cells[[paste0("audit_", k)]] <- upper_qc_optional_morphology(morphology[[k]], k, ids)
    cells[[paste0("audit_", k, "_was_nan")]] <- is.nan(suppressWarnings(as.numeric(morphology[[k]])))
  }
  cells$audit_nucleus_to_cell_area <- cells$audit_nucleus_area / meta$cell_area
  for (k in names(audit$flags)) cells[[paste0("audit_", k)]] <- audit$flags[[k]]
  cells$audit_group <- audit$group; cells$audit_upper_expression_only <- audit$upper_only
  cells$audit_current_pass <- audit$current
  cells$audit_fixed_pass <- audit$scenarios$proposed_fixed
  cells$audit_no_expression_upper_pass <- audit$scenarios$no_expression_upper
  cells$audit_upper_severity <- pmax(meta$nCount_Xenium / qc$thresholds$nCount_upper,
    meta$nFeature_Xenium / qc$thresholds$nFeature_upper)
  cells <- cbind(cells, marker_values)
  review <- upper_qc_review(cells, review_n)
  if (!nrow(review)) warning("No upper-expression-only failures; review CSVs will contain headers only.")
  template <- review[c("sample_id", "cell_id", "review_role", "paired_candidate_id", "pair_distance_um", "audit_x_um", "audit_y_um", "audit_group")]
  for (k in c("boundary_plausible", "nuclei_observed", "marker_coherent", "review_decision", "notes")) template[[k]] <- rep("", nrow(template))
  morphology_summary <- do.call(rbind, lapply(unique(cells$audit_group), function(g) {
    z <- cells[cells$audit_group == g, , drop = FALSE]
    median_or_na <- function(v) if (all(is.na(v))) NA_real_ else median(v, na.rm = TRUE)
    data.frame(group = g, n_cells = nrow(z), median_counts = median(z$nCount_Xenium),
      median_features = median(z$nFeature_Xenium), median_area = median(z$cell_area),
      median_transcripts_per_um2 = median(z$audit_transcripts_per_um2),
      median_nucleus_to_cell_area = median_or_na(z$audit_nucleus_to_cell_area),
      nucleus_area_available = sum(!is.na(z$audit_nucleus_area)),
      nucleus_area_missing = sum(is.na(z$audit_nucleus_area)),
      nucleus_area_raw_nan = sum(z$audit_nucleus_area_was_nan),
      nucleus_count_available = sum(!is.na(z$audit_nucleus_count)),
      nucleus_count_missing = sum(is.na(z$audit_nucleus_count)),
      nucleus_count_raw_nan = sum(z$audit_nucleus_count_was_nan),
      multiple_nuclei_fraction = if (all(is.na(z$audit_nucleus_count))) NA_real_ else mean(z$audit_nucleus_count > 1, na.rm = TRUE))
  }))
  marker_summary <- do.call(rbind, lapply(markers, function(m) do.call(rbind, lapply(unique(cells$audit_group), function(g) {
    present <- m %in% available; z <- if (present) cells[[paste0("audit_marker_count_", m)]][cells$audit_group == g] else numeric()
    data.frame(marker = m, available = present, group = g, n_cells = sum(cells$audit_group == g),
      fraction_detected = if (present) mean(z > 0) else NA_real_, median_raw_count = if (present) median(z) else NA_real_)
  }))))
  # Only create the new report bundle after validation. COMPLETE is written last.
  if (!dir.create(out, recursive = TRUE)) stop("Could not create fresh output directory.")
  write_csv <- function(x, name) atlas_write(x, file.path(out, name))
  con <- gzfile(file.path(out, "cells.csv.gz"), "wt")
  tryCatch(write.csv(cells, con, row.names = FALSE, na = ""), finally = close(con))
  write_csv(transform(audit$summary, sample_id = sample), "scenarios.csv")
  write_csv(transform(audit$failures, sample_id = sample), "failures.csv")
  write_csv(data.frame(parameter = names(qc$thresholds), value = unlist(qc$thresholds)), "thresholds.csv")
  write_csv(marker_summary, "marker_summary.csv"); write_csv(morphology_summary, "morphology_summary.csv")
  write_csv(review, "review_cells.csv"); write_csv(template, "review_template.csv")
  pdf(file.path(out, "spatial_and_distributions.pdf"), width = 10, height = 8)
  tryCatch({
    for (k in names(audit$flags)) {
      z <- audit$flags[[k]]
      plot(cells$audit_x_um, cells$audit_y_um, asp = 1, pch = 16, cex = .15, col = "grey85",
        xlab = "Raw Xenium x (um)", ylab = "Raw Xenium y (um)", main = paste(sample, k, "n =", sum(z)))
      points(cells$audit_x_um[z], cells$audit_y_um[z], pch = 16, cex = .3, col = "red3")
    }
    z <- cells$audit_upper_expression_only
    plot(cells$audit_x_um, cells$audit_y_um, asp = 1, pch = 16, cex = .15, col = "grey85",
      xlab = "Raw Xenium x (um)", ylab = "Raw Xenium y (um)", main = paste(sample, "upper-expression-only failures:", sum(z)))
    points(cells$audit_x_um[z], cells$audit_y_um[z], pch = 16, cex = .3, col = "red3")
    plot(cells$nCount_Xenium, cells$nFeature_Xenium, pch = 16, cex = .25,
      col = ifelse(z, "red3", "grey70"), xlab = "Transcripts", ylab = "Detected genes", main = "Red: upper-expression-only failures")
    abline(v = qc$thresholds$nCount_upper, h = qc$thresholds$nFeature_upper, col = "blue", lty = 2)
    abline(v = max_counts, h = max_features, col = "darkgreen", lty = 3)
    legend("bottomright", c("Stored current maxima", "Sensitivity scenario maxima"), col = c("blue", "darkgreen"), lty = c(2, 3))
    par(mar = c(13, 5, 3, 1))
    for (metric in c("nCount_Xenium", "nFeature_Xenium", "cell_area", "audit_transcripts_per_um2", "audit_nucleus_to_cell_area")) {
      finite <- is.finite(cells[[metric]])
      if (any(finite)) boxplot(cells[[metric]][finite] ~ cells$audit_group[finite], las = 2,
        cex.axis = .65, ylab = metric, main = sample, outline = FALSE)
    }
  }, finally = dev.off())
  paths <- c(required, script, file.path(scripts, "R", c("config.R", "atlas_qc.R")),
    attr(config, "config_path"), resolve_config_path(config$manifests$samples, config))
  write_csv(atlas_provenance(unique(paths)), "provenance.csv")
  writeLines(c(paste("sample_id:", sample), paste("task:", task), paste("manifest_samples:", nrow(samples)),
    paste("scenario_max_counts:", max_counts), paste("scenario_max_features:", max_features),
    paste("requested_review_candidates:", review_n), paste("selected_candidates:", sum(review$review_role == "upper_expression_only")),
    "Selection: deterministic evenly spaced severity ranks; nearby controls may repeat and are not expression-matched.",
    "Raw centroid coordinates are in micrometers; orientation may differ from the existing Seurat plots.",
    paste("controls_present:", paste(controls_present, collapse = ",")),
    paste("controls_absent:", paste(setdiff(controls_expected, controls_present), collapse = ",")),
    "Absent controls reproduce the production zero contribution; absence is not evidence of low background.",
    paste("markers_absent:", paste(markers[!marker_status$available], collapse = ",")),
    paste("nucleus_area_available:", "nucleus_area" %in% names(morphology)),
    paste("nucleus_count_available:", "nucleus_count" %in% names(morphology)),
    paste("nucleus_area_missing_cells:", sum(is.na(cells$audit_nucleus_area))),
    paste("nucleus_count_missing_cells:", sum(is.na(cells$audit_nucleus_count))),
    paste("nucleus_area_raw_nan_cells:", sum(cells$audit_nucleus_area_was_nan)),
    paste("nucleus_count_raw_nan_cells:", sum(cells$audit_nucleus_count_was_nan)),
    "Missing optional nuclear morphology remains NA; summaries use observed values and report denominators.",
    "Marker raw counts/detection are descriptive and depend on total counts; no identities are assigned.",
    "All lower/area/control bounds remain unchanged; scenarios are not applied to production data.",
    paste("R:", R.version.string), paste("SeuratObject:", packageVersion("SeuratObject")),
    paste("elapsed_minutes:", round(as.numeric(difftime(Sys.time(), started, units = "mins")), 2))), file.path(out, "parameters.txt"))
  if (!all(file.exists(file.path(out, setdiff(output_names, "COMPLETE.txt"))))) stop("Incomplete report bundle.")
  writeLines("All expected report files written. No analysis objects modified.", file.path(out, "COMPLETE.txt"))
  print(audit$summary, row.names = FALSE)
  message("Audit complete: ", out)
}

if (sys.nframe() == 0L) main()
