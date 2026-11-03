# Runtime-only helpers. Never write an analysis object or change cell membership.
vz_comparison_slim <- function(object) {
  ids <- colnames(object)
  metadata <- object[[]]
  coords <- SeuratObject::Embeddings(object[["umap_clean"]])
  SeuratObject::DefaultAssay(object) <- "Xenium"
  # JoinLayers is performed by the driver before this step; retain both layers
  # unchanged for the existing marker and DotPlot calculations.
  if (!all(c("counts", "data") %in% SeuratObject::Layers(object[["Xenium"]]))) {
    stop("Slimming requires joined Xenium counts and normalized data layers.")
  }
  object <- Seurat::DietSeurat(object, assays = "Xenium", layers = c("counts", "data"),
    dimreducs = "umap_clean", graphs = NULL, misc = FALSE)
  if (!identical(colnames(object), ids) || !identical(object[[]], metadata) ||
      !identical(SeuratObject::Embeddings(object[["umap_clean"]]), coords) ||
      length(object@graphs) != 0L) stop("Slimming changed cells, metadata, UMAP or retained graphs.")
  object
}

vz_comparison_marker_workers <- function(
  requested = Sys.getenv("VZ_RESOLUTION_COMPARE_MARKER_WORKERS", unset = "1"),
  allocated = Sys.getenv("SLURM_CPUS_PER_TASK", unset = "1")
) {
  requested <- suppressWarnings(as.integer(requested))
  allocated <- suppressWarnings(as.integer(allocated))
  if (length(requested) != 1L || is.na(requested) || requested < 1L) {
    stop("VZ_RESOLUTION_COMPARE_MARKER_WORKERS must be a positive integer.")
  }
  if (length(allocated) != 1L || is.na(allocated) || allocated < 1L) {
    stop("SLURM_CPUS_PER_TASK must be a positive integer when set.")
  }
  if (requested > allocated) {
    stop(
      "VZ_RESOLUTION_COMPARE_MARKER_WORKERS (", requested,
      ") exceeds SLURM_CPUS_PER_TASK (", allocated, ")."
    )
  }
  requested
}

vz_comparison_validate_checkpoint <- function(checkpoint, key, columns, anchors) {
  if (!is.list(checkpoint) || !is.list(checkpoint$key) ||
      !is.data.frame(checkpoint$assignments) ||
      !all(c("cell_id", "sample_id", columns) %in% names(checkpoint$assignments))) {
    stop("Partition checkpoint provenance/schema differs from this input or implementation.")
  }
  key_matches <- identical(checkpoint$key, key)
  if (!key_matches) {
    # Checkpoints written before the partition-specific key included a complete
    # source-file hash.  Accept that one legacy schema only when every
    # partition-defining input and parameter matches exactly.
    legacy_checkpoint_key <- checkpoint$key
    legacy_checkpoint_key$implementation_md5 <- NULL
    legacy_expected_key <- key
    legacy_expected_key$partition_implementation <- NULL
    key_matches <- is.null(checkpoint$key$partition_implementation) &&
      identical(legacy_checkpoint_key, legacy_expected_key)
    if (key_matches) {
      message("Validated legacy partition checkpoint against all partition-defining inputs and parameters.")
    }
  }
  if (!key_matches) stop("Partition checkpoint provenance/schema differs from this input or implementation.")
  assignments <- checkpoint$assignments
  anchor_indices <- seq_along(anchors)
  if (length(columns) < length(anchor_indices) ||
      !identical(assignments$cell_id, key$cell_ids) ||
      !identical(assignments$sample_id, key$sample_ids) || anyDuplicated(assignments$cell_id) ||
      !all(vapply(anchor_indices, function(i) {
        identical(assignments[[columns[[i]]]], as.character(anchors[[i]]))
      }, logical(1)))) {
    stop("Partition checkpoint changed IDs/order, sample mapping, or anchor assignments.")
  }
  for (column in columns) {
    values <- suppressWarnings(as.numeric(assignments[[column]]))
    if (anyNA(values) || any(!is.finite(values)) || any(values != floor(values)) ||
        length(unique(values)) < 2L) stop("Invalid checkpoint partition: ", column)
  }
  invisible(TRUE)
}
