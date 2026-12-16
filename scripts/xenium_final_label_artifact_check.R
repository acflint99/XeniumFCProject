#!/usr/bin/env Rscript
# Read-only, cache-based check of UBC/Purkinje marker co-detection and QC.
# The cache contains per-cell program breadth, not transcript coordinates or raw counts.
args <- commandArgs(trailingOnly = TRUE)
opt <- function(key, default) {
  x <- args[startsWith(args, paste0(key, '='))]
  if (length(x) > 1L) stop('Repeated option: ', key)
  if (length(x)) substring(x, nchar(key) + 2L) else default
}
input <- opt('--input', 'outputs/xenium/subcluster_label_troubleshooting/final_label_review_20261215/review_cache.rds')
out <- opt('--out', 'outputs/xenium/subcluster_label_troubleshooting/final_label_artifact_check_20261215')
allowed <- c('--dry-run')
if (any(!args %in% allowed & !grepl('^--(input|out)=.+$', args))) stop('Unknown argument')
if (!file.exists(input)) stop('Missing review cache: ', input)
if (file.exists(out)) stop('Output exists; choose a new --out: ', out)
if ('--dry-run' %in% args) {
  message('DRY RUN PASS: cache exists and output is protected; no RDS loaded')
  quit(save = 'no')
}

z <- readRDS(input)
if (!is.list(z) || !is.data.frame(z$flags)) stop('Cache lacks per-cell flags')
flags <- z$flags
rm(z)
invisible(gc(verbose = FALSE))
required <- c('cell', 'group', 'sample', 'library_size', 'cell_area',
              'percent_control', 'segmentation_method',
              'UBC_breadth_min1', 'UBC_breadth_min2',
              'Purkinje_breadth_min1', 'Purkinje_breadth_min2')
if (!all(required %in% names(flags))) stop('Missing flag columns: ',
  paste(setdiff(required, names(flags)), collapse = ', '))
if (anyNA(flags$cell) || anyDuplicated(flags$cell) || anyNA(flags$group) ||
    anyNA(flags$sample) || any(!is.finite(flags$library_size)) ||
    any(flags$library_size < 0)) stop('Invalid cell IDs, groups, samples, or depths')
targets <- c('Mature UBCs | VZ', 'Maturing Purkinjes | RL',
             'Immature UBCs | Residual', 'Mature UBCs | Residual')
if (!all(targets %in% flags$group)) stop('Missing target populations: ',
  paste(setdiff(targets, flags$group), collapse = ', '))

# Null expectation: independent detection of the two programs within each
# sample and 25-transcript depth bin. This is descriptive, not a cell-identity test.
strata <- list()
qc <- list()
seg <- list()
for (g in targets) for (threshold in 1:2) {
  d <- flags[flags$group == g, , drop = FALSE]
  u <- d[[paste0('UBC_breadth_min', threshold)]] >= 1
  p <- d[[paste0('Purkinje_breadth_min', threshold)]] >= 1
  if (anyNA(u) || anyNA(p)) stop('Missing marker breadth for ', g)
  dual <- u & p
  key <- paste(d$sample, floor(d$library_size / 25), sep = '\t')
  ix <- split(seq_len(nrow(d)), key)
  for (j in ix) {
    n <- length(j)
    expected <- sum(u[j]) * sum(p[j]) / n
    strata[[length(strata) + 1L]] <- data.frame(
      group = g, transcript_threshold = threshold, sample = d$sample[j[1]],
      depth_bin = floor(d$library_size[j[1]] / 25), cells = n,
      ubc_positive = sum(u[j]), purkinje_positive = sum(p[j]),
      observed_dual = sum(dual[j]), expected_dual = expected)
    a <- j[dual[j]]; b <- j[!dual[j]]
    if (length(a) >= 3L && length(b) >= 3L) {
      qc[[length(qc) + 1L]] <- data.frame(
        group = g, transcript_threshold = threshold, sample = d$sample[j[1]],
        depth_bin = floor(d$library_size[j[1]] / 25),
        dual_cells = length(a), other_cells = length(b),
        area_median_difference = median(d$cell_area[a], na.rm = TRUE) -
          median(d$cell_area[b], na.rm = TRUE),
        control_median_difference = median(d$percent_control[a], na.rm = TRUE) -
          median(d$percent_control[b], na.rm = TRUE))
    }
  }
  method <- as.character(d$segmentation_method)
  method[is.na(method) | !nzchar(method)] <- '(missing)'
  tab <- as.data.frame(table(method, dual), stringsAsFactors = FALSE)
  names(tab) <- c('segmentation_method', 'dual_positive', 'cells')
  tab$group <- g; tab$transcript_threshold <- threshold
  seg[[length(seg) + 1L]] <- tab[, c('group', 'transcript_threshold',
                                   'segmentation_method', 'dual_positive', 'cells')]
}
s <- do.call(rbind, strata)
sample_key <- paste(s$group, s$transcript_threshold, s$sample, sep = '\t')
sample_rows <- lapply(split(seq_len(nrow(s)), sample_key), function(j) {
  x <- s[j, ]; obs <- sum(x$observed_dual); exp <- sum(x$expected_dual)
  data.frame(group = x$group[1], transcript_threshold = x$transcript_threshold[1],
    sample = x$sample[1], cells = sum(x$cells), observed_dual = obs,
    expected_dual = exp, observed_over_expected = if (exp > 0) obs / exp else NA_real_,
    excess_fraction = (obs - exp) / sum(x$cells))
})
by_sample <- do.call(rbind, sample_rows)
group_key <- paste(s$group, s$transcript_threshold, sep = '\t')
group_rows <- lapply(split(seq_len(nrow(s)), group_key), function(j) {
  x <- s[j, ]; obs <- sum(x$observed_dual); exp <- sum(x$expected_dual)
  data.frame(group = x$group[1], transcript_threshold = x$transcript_threshold[1],
    samples = length(unique(x$sample)), cells = sum(x$cells),
    observed_dual = obs, expected_dual = exp,
    observed_over_expected = if (exp > 0) obs / exp else NA_real_,
    excess_fraction = (obs - exp) / sum(x$cells))
})
by_group <- do.call(rbind, group_rows)
q <- if (length(qc)) do.call(rbind, qc) else data.frame()
if (nrow(q)) for (col in c('area_median_difference', 'control_median_difference'))
  if (any(is.nan(q[[col]]))) q[[col]][is.nan(q[[col]])] <- NA_real_

dir.create(out, recursive = TRUE, showWarnings = FALSE)
write.csv(s, file.path(out, 'co_detection_by_depth_bin.csv'), row.names = FALSE)
write.csv(by_sample, file.path(out, 'co_detection_by_sample.csv'), row.names = FALSE)
write.csv(by_group, file.path(out, 'co_detection_summary.csv'), row.names = FALSE)
write.csv(q, file.path(out, 'qc_within_depth_bin.csv'), row.names = FALSE)
write.csv(do.call(rbind, seg), file.path(out, 'segmentation_method_counts.csv'), row.names = FALSE)
write.csv(data.frame(cache = normalizePath(input), cache_bytes = file.info(input)$size,
  cache_mtime = as.character(file.info(input)$mtime), depth_bin_width = 25,
  ubc_markers = 'EOMES,CACNA2D1,FAT2,LGR4',
  purkinje_markers = 'CALB1,FOXP2,FOXP4,DAB1,ITPR1'),
  file.path(out, 'provenance.csv'), row.names = FALSE)
writeLines(c('Read-only co-detection and QC check completed.',
  'Observed/expected is conditional on sample and transcript-depth bin.',
  'No cell labels or analysis objects were changed.'),
  file.path(out, 'ARTIFACT_CHECK_COMPLETED.txt'))
