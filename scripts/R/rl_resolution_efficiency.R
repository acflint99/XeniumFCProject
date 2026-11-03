# Runtime-only helpers for the RL full-data resolution comparison.
# They preserve cells, metadata, the joined Xenium layers and saved UMAP exactly.
rl_comparison_slim <- function(object) {
  ids <- colnames(object)
  metadata <- object[[]]
  coords <- SeuratObject::Embeddings(object[["umap_clean"]])
  SeuratObject::DefaultAssay(object) <- "Xenium"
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

rl_comparison_marker_workers <- function(
  requested = Sys.getenv("RL_RESOLUTION_COMPARE_MARKER_WORKERS", unset = "1"),
  allocated = Sys.getenv("SLURM_CPUS_PER_TASK", unset = "1")
) {
  requested <- suppressWarnings(as.integer(requested))
  allocated <- suppressWarnings(as.integer(allocated))
  if (length(requested) != 1L || is.na(requested) || requested < 1L ||
      length(allocated) != 1L || is.na(allocated) || allocated < 1L) {
    stop("RL resolution-comparison marker workers and allocated CPUs must be positive integers.")
  }
  if (requested > allocated) stop("RL_RESOLUTION_COMPARE_MARKER_WORKERS exceeds SLURM_CPUS_PER_TASK.")
  requested
}
