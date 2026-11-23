# Helpers for protected, named RL sensitivity cohorts.  The active production
# branch deliberately remains outputs/xenium/rl; named variants never write
# there and therefore cannot replace reviewed RL objects by accident.

parse_rl_analysis_id <- function(args) {
  values <- sub("^--analysis-id=", "", args[grepl("^--analysis-id=", args)])
  if (length(values) > 1L) stop("Specify --analysis-id only once.")
  if (!length(values)) return("")
  id <- values[[1]]
  if (!grepl("^[a-z0-9][a-z0-9_-]*$", id)) {
    stop("--analysis-id must contain only lowercase letters, digits, _ or -.")
  }
  id
}

rl_analysis_root <- function(output_root, analysis_id = "") {
  if (!length(analysis_id) || !nzchar(analysis_id)) {
    return(file.path(output_root, "xenium", "rl"))
  }
  file.path(output_root, "xenium", "rl_variants", analysis_id)
}
