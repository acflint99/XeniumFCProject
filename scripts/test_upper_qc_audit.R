# Synthetic logic checks only: <10 seconds, no project RDS reads or writes.
file_arg <- grep("^--file=", commandArgs(), value = TRUE)[1]
scripts <- dirname(normalizePath(gsub("~+~", " ", sub("^--file=", "", file_arg), fixed = TRUE)))
source(file.path(scripts, "R", "atlas_qc.R"))
source(file.path(scripts, "xenium_preprocess_02b_audit_upper_qc.R"))
meta <- data.frame(nCount_Xenium = c(50, 120, 80, 150, 150, 5, 50, 90),
  nFeature_Xenium = c(20, 20, 45, 50, 50, 2, 20, 20),
  cell_area = c(50, 50, 50, 50, 150, 50, 50, 50),
  percent_control = c(0, 0, 0, 0, 0, 0, 6, 0))
limits <- list(nCount_lower = 10, nCount_upper = 100, nFeature_lower = 3,
  nFeature_upper = 40, area_lower = 15, area_upper = 100, max_control_percent = 5)
a <- upper_qc_compare(meta, limits, 130, 60)
stopifnot(identical(a$group, c("current_pass", "high_counts_only", "high_features_only",
  "both_upper_only", "upper_expression_plus_other_failure", "other_failure", "other_failure", "current_pass")),
  identical(a$summary$retained, c(2L, 4L, 5L)),
  identical(a$summary$recovered_vs_current, c(0L, 2L, 3L)),
  sum(a$failures$n_cells[a$failures$kind == "exclusive_combination"]) == nrow(meta))
# A stricter scenario can exclude currently passing cells; report both directions.
b <- upper_qc_compare(meta, limits, 70, 60)
stopifnot(b$summary$newly_excluded_vs_current[2] == 1L,
  b$summary$recovered_vs_current[2] == 0L)
must_fail <- function(expr) stopifnot(inherits(tryCatch(force(expr), error = identity), "error"))
optional <- function(z, field = "nucleus_area") suppressWarnings(upper_qc_optional_morphology(z, field, paste0("c", seq_along(z))))
stopifnot(identical(optional(c(10, NA_real_, 0)), c(10, NA_real_, 0)),
  identical(optional(c(NA, NA)), c(NA_real_, NA_real_)),
  identical(optional(c("10", "", NA_character_)), c(10, NA_real_, NA_real_)),
  identical(optional(c(NaN, 10)), c(NA_real_, 10)),
  identical(optional(c("NaN", "10")), c(NA_real_, 10)),
  identical(optional(c(NaN, 1), "nucleus_count"), c(NA_real_, 1)),
  identical(optional(c(0, 1, NA_real_), "nucleus_count"), c(0, 1, NA_real_)))
for (z in list(c(-1, 10), c(Inf, 10), c("Inf", "10"), c("bad", "10"), c(TRUE, FALSE))) must_fail(optional(z))
must_fail(optional(c(1, 1.5), "nucleus_count"))
bad <- meta; bad$nCount_Xenium[1] <- Inf
must_fail(upper_qc_compare(bad, limits, 130, 60))
bad <- meta; bad$cell_area[1] <- NaN
must_fail(upper_qc_compare(bad, limits, 130, 60))
bad <- meta; bad$nFeature_Xenium[1] <- 51
must_fail(upper_qc_compare(bad, limits, 130, 60))
must_fail(upper_qc_compare(meta, limits, 9, 60))
cells <- data.frame(cell_id = paste0("cell", seq_len(nrow(meta))),
  audit_x_um = seq_len(nrow(meta)), audit_y_um = 0,
  audit_upper_expression_only = a$upper_only, audit_current_pass = a$current,
  audit_upper_severity = pmax(meta$nCount_Xenium / 100, meta$nFeature_Xenium / 40))
review <- upper_qc_review(cells, 3)
stopifnot(nrow(review) == 6L, sum(review$review_role == "upper_expression_only") == 3L,
  all(review$cell_id[review$review_role == "nearby_current_pass"] %in% cells$cell_id[a$current]),
  identical(review, upper_qc_review(cells, 3)), all(is.finite(review$pair_distance_um)))
cells$audit_upper_expression_only <- FALSE
empty <- upper_qc_review(cells, 3)
stopifnot(nrow(empty) == 0L, "pair_distance_um" %in% names(empty))
cat("Upper-QC synthetic logic checks passed.\n")
