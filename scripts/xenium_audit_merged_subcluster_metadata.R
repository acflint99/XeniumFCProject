#!/usr/bin/env Rscript

suppressPackageStartupMessages(library(Seurat))

input <- paste0(
  "outputs/xenium/vz_rl/nonspatial/",
  "relabel_20261210_metadata_only/",
  "03_merged/rds/Xenium_VZRL_merged.rds"
)

out <- "outputs/xenium/merged_subcluster_metadata_audit_20261214"

if (!file.exists(input)) stop("Missing input RDS")
if (dir.exists(out)) stop("Output directory already exists")

message("Loading merged Xenium object...")
obj <- readRDS(input)
md <- obj[[]]

stopifnot(
  identical(rownames(md), colnames(obj)),
  !anyDuplicated(rownames(md))
)

rm(obj)
invisible(gc())

required <- c(
  "comb_subcluster",
  "regional_assignment",
  "consensus_label",
  "corrected_broad_label",
  "VZ_subcluster",
  "RL_subcluster",
  "orig.ident"
)

missing <- setdiff(required, names(md))

if (length(missing)) {
  stop("Missing metadata: ", paste(missing, collapse = ", "))
}

dir.create(out, recursive = TRUE)

write_table <- function(x, filename) {
  write.csv(
    x,
    file.path(out, filename),
    row.names = FALSE
  )
}

clean <- function(x) {
  x <- as.character(x)
  x[is.na(x)] <- "<NA>"
  x[trimws(x) == ""] <- "<blank>"
  x
}

count_combinations <- function(columns) {
  columns <- intersect(columns, names(md))

  d <- md[, columns, drop = FALSE]
  d[] <- lapply(d, clean)

  result <- aggregate(
    list(cells = rep(1L, nrow(d))),
    by = d,
    FUN = sum
  )

  stopifnot(sum(result$cells) == nrow(md))
  result
}

# 1. Input provenance
info <- file.info(input)

write_table(
  data.frame(
    input = normalizePath(input),
    size_bytes = info$size,
    mtime = as.character(info$mtime),
    audited_at = as.character(Sys.time()),
    cells = nrow(md),
    subclusters = length(unique(
      na.omit(as.character(md$comb_subcluster))
    ))
  ),
  "input_provenance.csv"
)

# 2. Inventory every metadata column
inventory <- do.call(rbind, lapply(names(md), function(n) {
  x <- md[[n]]
  data.frame(
    column = n,
    class = paste(class(x), collapse = ";"),
    unique_values = length(unique(x)),
    missing = sum(is.na(x)),
    blank = sum(
      trimws(as.character(x)) == "",
      na.rm = TRUE
    )
  )
}))

write_table(inventory, "metadata_inventory.csv")

# 3. Total cells per combined subcluster
totals <- count_combinations("comb_subcluster")
totals$fraction <- totals$cells / nrow(md)

write_table(totals, "subcluster_cell_counts.csv")

# 4. Regional origins
origins <- count_combinations(
  c("comb_subcluster", "regional_assignment")
)

origins$fraction_within_subcluster <-
  origins$cells / ave(
    origins$cells,
    origins$comb_subcluster,
    FUN = sum
  )

write_table(origins, "subcluster_branch_origins.csv")

# 5. Full annotation provenance
residual_columns <- grep(
  "residual.*(subcluster|label)|(subcluster|label).*residual",
  names(md),
  value = TRUE,
  ignore.case = TRUE
)

label_columns <- unique(c(
  "comb_subcluster",
  "regional_assignment",
  "consensus_label",
  "corrected_broad_label",
  "VZ_subcluster",
  "RL_subcluster",
  residual_columns
))

write_table(
  count_combinations(label_columns),
  "complete_annotation_provenance.csv"
)

# 6. Original consensus versus combined labels
write_table(
  count_combinations(c(
    "comb_subcluster",
    "consensus_label",
    "regional_assignment"
  )),
  "original_consensus_to_subcluster.csv"
)

# 7. Corrected broad labels
write_table(
  count_combinations(c(
    "comb_subcluster",
    "corrected_broad_label"
  )),
  "subcluster_to_corrected_broad.csv"
)

# 8. Regional annotation mappings
write_table(
  count_combinations(c(
    "regional_assignment",
    "VZ_subcluster",
    "comb_subcluster"
  )),
  "VZ_to_combined_labels.csv"
)

write_table(
  count_combinations(c(
    "regional_assignment",
    "RL_subcluster",
    "comb_subcluster"
  )),
  "RL_to_combined_labels.csv"
)

# 9. Residual annotation mappings, if available
if (length(residual_columns)) {
  write_table(
    count_combinations(c(
      "regional_assignment",
      residual_columns,
      "comb_subcluster"
    )),
    "residual_to_combined_labels.csv"
  )
}

# 10. Labels shared across multiple branches
valid_origins <- origins[
  !origins$regional_assignment %in% c("<NA>", "<blank>"),
  , drop = FALSE
]

branch_counts <- aggregate(
  regional_assignment ~ comb_subcluster,
  data = valid_origins,
  FUN = function(x) length(unique(x))
)

names(branch_counts)[2] <- "number_of_branches"

write_table(
  branch_counts[branch_counts$number_of_branches > 1, ],
  "labels_shared_across_branches.csv"
)

# 11. Sample representation
samples <- count_combinations(c(
  "comb_subcluster",
  "orig.ident"
))

samples$fraction_within_subcluster <-
  samples$cells / ave(
    samples$cells,
    samples$comb_subcluster,
    FUN = sum
  )

write_table(samples, "subcluster_sample_distribution.csv")

sample_summary <- do.call(rbind, lapply(
  split(samples, samples$comb_subcluster),
  function(d) {
    valid <- !d$orig.ident %in% c("<NA>", "<blank>")

    if (!any(valid)) {
      return(data.frame(
        comb_subcluster = d$comb_subcluster[1],
        samples_present = 0L,
        dominant_sample = NA_character_,
        dominant_sample_fraction = NA_real_
      ))
    }

    v <- d[valid, , drop = FALSE]
    i <- which.max(v$cells)

    data.frame(
      comb_subcluster = d$comb_subcluster[1],
      samples_present = nrow(v),
      dominant_sample = v$orig.ident[i],
      dominant_sample_fraction =
        v$cells[i] / sum(d$cells)
    )
  }
))

write_table(sample_summary, "subcluster_sample_summary.csv")

# 12. Developmental age representation
if ("PCW" %in% names(md)) {
  write_table(
    count_combinations(c(
      "comb_subcluster",
      "PCW"
    )),
    "subcluster_PCW_distribution.csv"
  )
}

# 13. Original regional cluster IDs
raw_columns <- intersect(
  c("Xenium_snn_res.1", "Xenium_snn_res.0.8"),
  names(md)
)

if (length(raw_columns)) {
  write_table(
    count_combinations(c(
      "regional_assignment",
      raw_columns,
      "VZ_subcluster",
      "RL_subcluster",
      "comb_subcluster",
      "corrected_broad_label"
    )),
    "raw_cluster_to_final_annotation.csv"
  )
}

# 14. Verify December 10 relabeling
check_relabel <- function(
    branch, raw_column, cluster,
    expected_label, expected_broad, expected_cells) {

  result <- data.frame(
    branch = branch,
    raw_column = raw_column,
    cluster = cluster,
    expected_label = expected_label,
    expected_broad = expected_broad,
    expected_cells = expected_cells,
    observed_cells = NA_integer_,
    regional_label_matches = NA,
    combined_label_matches = NA,
    broad_label_matches = NA,
    status = "RAW_CLUSTER_COLUMN_ABSENT"
  )

  if (!raw_column %in% names(md)) return(result)

  idx <- which(
    md$regional_assignment == branch &
    as.character(md[[raw_column]]) == cluster
  )

  d <- md[idx, , drop = FALSE]
  regional_column <- paste0(branch, "_subcluster")

  result$observed_cells <- nrow(d)

  result$regional_label_matches <- nrow(d) > 0 &&
    isTRUE(all(d[[regional_column]] == expected_label))

  result$combined_label_matches <- nrow(d) > 0 &&
    isTRUE(all(d$comb_subcluster == expected_label))

  result$broad_label_matches <- nrow(d) > 0 &&
    isTRUE(all(d$corrected_broad_label == expected_broad))

  result$status <- if (
    nrow(d) == expected_cells &&
    result$regional_label_matches &&
    result$combined_label_matches &&
    result$broad_label_matches
  ) "PASS" else "REVIEW"

  result
}

relabel_checks <- rbind(
  check_relabel(
    "VZ", "Xenium_snn_res.1", "20",
    "Glial Progenitors", "Glia", 16761L
  ),
  check_relabel(
    "RL", "Xenium_snn_res.0.8", "1",
    "Mature GCs", "Granule", 73959L
  )
)

write_table(
  relabel_checks,
  "december10_relabel_checks.csv"
)

# 15. Combined labels assigned multiple broad identities
broad <- count_combinations(c(
  "comb_subcluster",
  "corrected_broad_label"
))

broad_counts <- aggregate(
  corrected_broad_label ~ comb_subcluster,
  data = broad,
  FUN = function(x) length(unique(x))
)

names(broad_counts)[2] <- "number_of_broad_labels"

write_table(
  broad_counts[broad_counts$number_of_broad_labels > 1, ],
  "multiple_broad_label_flags.csv"
)

# 16. Focused UBC summary
ubc <- origins[
  grepl("UBC", origins$comb_subcluster),
  , drop = FALSE
]

write_table(ubc, "UBC_origins.csv")

# 17. Master subcluster summary
master <- merge(
  totals,
  branch_counts,
  by = "comb_subcluster",
  all.x = TRUE
)

master <- merge(
  master,
  sample_summary,
  by = "comb_subcluster",
  all.x = TRUE
)

master <- merge(
  master,
  broad_counts,
  by = "comb_subcluster",
  all.x = TRUE
)

master <- master[order(master$comb_subcluster), ]

write_table(master, "master_subcluster_summary.csv")

print(master)
print(ubc)
print(relabel_checks)

writeLines(
  c(
    "Metadata audit completed.",
    paste("Input:", normalizePath(input)),
    paste("Cells:", nrow(md)),
    paste("Combined label categories:", nrow(totals)),
    "No RDS files or annotations were modified.",
    "Review all flags before interpreting biological identities."
  ),
  file.path(out, "COMPLETED.txt")
)

message("Audit completed: ", out)
