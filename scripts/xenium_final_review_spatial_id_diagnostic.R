#!/usr/bin/env Rscript
# Read-only comparison of merged cell IDs with one spatial source's coordinate IDs.
args <- commandArgs(trailingOnly = TRUE)
opt <- function(k, d) {
  x <- args[startsWith(args, paste0(k, '='))]
  if (length(x) > 1L) stop('Repeated option: ', k)
  if (length(x)) substring(x, nchar(k) + 2L) else d
}
sample_id <- opt('--sample', 'FB124_X_G')
manifest <- opt('--manifest', 'config/final_review_spatial_inputs.csv')
cache <- opt('--cache', 'outputs/xenium/subcluster_label_troubleshooting/final_label_review_20261215/review_cache.rds')
out <- opt('--out', 'outputs/xenium/subcluster_label_troubleshooting/final_review_spatial_id_diagnostic_20261215')
if (any(!args %in% '--dry-run' &
        !grepl('^--(sample|manifest|cache|out)=.+$', args))) stop('Unknown argument')
if (!grepl('^[A-Za-z0-9_-]+$', sample_id)) stop('Invalid sample ID')
if (!file.exists(manifest) || !file.exists(cache)) stop('Missing manifest or review cache')
if (file.exists(out)) stop('Output exists; choose a new --out: ', out)
m <- read.csv(manifest, stringsAsFactors = FALSE)
if (!identical(names(m), c('sample', 'path')) || anyDuplicated(m$sample) ||
    sum(m$sample == sample_id) != 1L) stop('Invalid manifest or sample mapping')
source_path <- m$path[m$sample == sample_id]
if (!file.exists(source_path)) stop('Missing spatial source: ', source_path)
if ('--dry-run' %in% args) {
  message('DRY RUN PASS: paths and manifest only; no RDS loaded')
  quit(save = 'no')
}
if (!requireNamespace('Seurat', quietly = TRUE)) stop('Missing package: Seurat')
z <- readRDS(cache)
if (!is.data.frame(z$info) || !all(c('cell', 'sample') %in% names(z$info)))
  stop('Invalid review cache')
merged_ids <- as.character(z$info$cell[z$info$sample == sample_id])
rm(z)
invisible(gc())
if (!length(merged_ids) || anyNA(merged_ids) || anyDuplicated(merged_ids))
  stop('Invalid merged IDs for sample')
object <- readRDS(source_path)
xy <- Seurat::GetTissueCoordinates(object, type = 'Xenium')
rm(object)
invisible(gc())
if (!is.data.frame(xy) || !nrow(xy)) stop('Missing tissue coordinates')
source_ids <- if ('cell' %in% names(xy)) as.character(xy$cell) else rownames(xy)
if (is.null(source_ids) || anyNA(source_ids) || anyDuplicated(source_ids))
  stop('Missing or duplicate coordinate IDs')
prefixes <- c(paste0(sample_id, '_'), paste0(sample_id, '-'),
              paste0(sample_id, ':'))
checks <- list(exact = source_ids)
for (prefix in prefixes) {
  checks[[paste0('source_plus_', substring(prefix, nchar(prefix)))]] <-
    paste0(prefix, source_ids)
  checks[[paste0('merged_without_', substring(prefix, nchar(prefix)))]] <-
    ifelse(startsWith(merged_ids, prefix),
           substring(merged_ids, nchar(prefix) + 1L), merged_ids)
}
comparison <- do.call(rbind, lapply(names(checks), function(name) {
  if (startsWith(name, 'merged_without_')) {
    candidate <- checks[[name]]
    overlap <- sum(candidate %in% source_ids)
    duplicate_candidates <- anyDuplicated(candidate) > 0L
  } else {
    candidate <- checks[[name]]
    overlap <- sum(merged_ids %in% candidate)
    duplicate_candidates <- anyDuplicated(candidate) > 0L
  }
  data.frame(candidate = name, matched_merged_cells = overlap,
             merged_cells = length(merged_ids), coordinate_rows = length(source_ids),
             duplicate_candidates = duplicate_candidates)
}))
examples <- data.frame(sample = sample_id,
  kind = rep(c('merged_cell', 'coordinate_cell'), each = 10L),
  id = c(head(merged_ids, 10L), rep(NA_character_, max(0L, 10L-length(merged_ids))),
         head(source_ids, 10L), rep(NA_character_, max(0L, 10L-length(source_ids)))))
dir.create(out, recursive = TRUE, showWarnings = FALSE)
write.csv(comparison, file.path(out, 'id_overlap_candidates.csv'), row.names = FALSE)
write.csv(examples, file.path(out, 'id_examples.csv'), row.names = FALSE)
write.csv(data.frame(sample = sample_id, cache = normalizePath(cache),
  spatial_source = normalizePath(source_path), coordinate_columns =
    paste(names(xy), collapse = ';'), merged_cells = length(merged_ids),
  coordinate_rows = nrow(xy)), file.path(out, 'provenance.csv'), row.names = FALSE)
writeLines('Diagnostic only. No IDs or labels were changed.',
           file.path(out, 'ID_DIAGNOSTIC_COMPLETED.txt'))
