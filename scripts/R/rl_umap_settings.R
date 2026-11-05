# Shared RL UMAP settings and construction.
#
# Stage 3 (pre-QC), Stage 5 (post-QC), and Stage 6 (annotated subclusters)
# must use these same display settings. The input reduction is deliberately
# stage-specific: Stage 3 uses harmony and Stage 5/6 use harmony_clean.

rl_umap_settings <- function(config) {
  dimensions <- suppressWarnings(as.integer(
    config$regional_subsets$integration_dimensions_default
  ))
  post_qc_dimensions <- suppressWarnings(as.integer(
    config$regional_subsets$post_qc_dimensions_observed
  ))
  n_neighbors <- suppressWarnings(as.integer(
    config$regional_subsets$umap_neighbors_post_qc
  ))
  min_dist <- config$regional_subsets$rl_umap_min_dist_post_qc

  if (length(dimensions) != 1L || is.na(dimensions) || dimensions < 1L ||
      length(post_qc_dimensions) != 1L || is.na(post_qc_dimensions) ||
      post_qc_dimensions < 1L ||
      length(n_neighbors) != 1L || is.na(n_neighbors) || n_neighbors < 2L ||
      !is.numeric(min_dist) || length(min_dist) != 1L || !is.finite(min_dist) ||
      min_dist < 0 || min_dist > 1) {
    stop("RL UMAP settings must be valid positive dimensions/neighbors and min.dist in [0, 1].")
  }
  if (!identical(dimensions, post_qc_dimensions)) {
    stop(
      "RL Stage-3 and post-QC UMAP dimensions differ (",
      dimensions, " vs ", post_qc_dimensions,
      "). Keep them equal so pre-QC, post-QC, and Stage-6 UMAPs are comparable."
    )
  }

  list(
    dimensions = dimensions,
    n_neighbors = n_neighbors,
    min_dist = min_dist,
    spread = 1,
    seed = config$runtime$random_seed
  )
}

run_rl_umap <- function(object, reduction, config, reduction_name, verbose = TRUE) {
  settings <- rl_umap_settings(config)
  if (!reduction %in% Seurat::Reductions(object)) {
    stop("Cannot construct RL UMAP: reduction is absent: ", reduction)
  }
  if (ncol(Seurat::Embeddings(object, reduction = reduction)) < settings$dimensions) {
    stop(
      "Cannot construct RL UMAP from ", reduction, ": it has fewer than ",
      settings$dimensions, " dimensions."
    )
  }

  Seurat::RunUMAP(
    object,
    reduction = reduction,
    dims = seq_len(settings$dimensions),
    n.neighbors = settings$n_neighbors,
    min.dist = settings$min_dist,
    spread = settings$spread,
    reduction.name = reduction_name,
    verbose = verbose,
    seed.use = settings$seed
  )
}
