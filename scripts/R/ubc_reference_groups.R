# Split only the two shared UBC names for reference comparisons.
ubc_reference_groups <- function(metadata) {
  required <- c("comb_subcluster", "corrected_broad_label", "regional_assignment",
                "VZ_subcluster", "RL_subcluster", "residual_subcluster")
  if (!all(required %in% names(metadata))) stop("Missing UBC branch provenance metadata.")
  labels <- as.character(metadata$comb_subcluster)
  selected <- which(labels %in% c("Immature UBCs", "Mature UBCs"))
  branches <- as.character(metadata$regional_assignment[selected])
  if (anyNA(branches) || any(!branches %in% c("VZ", "Residual")) ||
      anyNA(metadata$corrected_broad_label[selected]) ||
      any(metadata$corrected_broad_label[selected] != "UBC")) {
    stop("Shared UBC names must map to UBC and have VZ or Residual provenance.")
  }
  for (branch in c("VZ", "Residual")) {
    cells <- selected[branches == branch]
    column <- if (branch == "VZ") "VZ_subcluster" else "residual_subcluster"
    other <- setdiff(c("VZ_subcluster", "RL_subcluster", "residual_subcluster"), column)
    if (!setequal(labels[cells], c("Immature UBCs", "Mature UBCs")) ||
        !identical(as.character(metadata[[column]][cells]), labels[cells]) ||
        any(vapply(metadata[cells, other, drop = FALSE], function(x) any(!is.na(x) & nzchar(x)), FALSE))) {
      stop("Unexpected or overlapping UBC label assignments in the ", branch, " branch.")
    }
    labels[cells] <- paste(branch, labels[cells])
  }
  labels
}
