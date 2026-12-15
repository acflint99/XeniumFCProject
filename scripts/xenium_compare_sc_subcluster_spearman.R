#!/usr/bin/env Rscript

args <- commandArgs(trailingOnly = TRUE)
usage <- paste(
  "Usage: Rscript --max-ppsize=500000 scripts/xenium_compare_sc_subcluster_spearman.R",
  "  --sc=ANNOTATED_SC.rds --out=NEW_DIRECTORY [--xenium=MERGED_XENIUM.rds]",
  "  [--sc-cluster-column=seurat_clusters] [--dry-run]",
  "",
  "Plot only: Rscript scripts/xenium_compare_sc_subcluster_spearman.R --plot-only --out=EXISTING_DIRECTORY",
  "Pools raw counts by existing scRNA-seq cluster and Xenium comb_subcluster.",
  "Writes raw Spearman scores and ranked matches over shared Xenium panel genes.",
  sep = "\n"
)
if ("--help" %in% args) {
  cat(usage, "\n")
  quit(save = "no")
}
arg_value <- function(name, default = NULL) {
  matches <- args[startsWith(args, paste0(name, "="))]
  if (!length(matches)) return(default)
  value <- sub("^[^=]+=", "", matches)
  if (length(value) != 1L || !nzchar(trimws(value))) stop("Invalid or repeated option: ", name)
  value
}
# Plotting uses base R graphics and Cairo export; no Seurat objects are needed.
plot_results <- function(out) {
  options(bitmapType = "cairo")
  if (!capabilities("cairo") || !requireNamespace("Cairo", quietly = TRUE))
    stop("Plotting requires Cairo support and the Cairo R package in the project environment.")
  path <- file.path(out, "all_spearman_matches.csv")
  if (!file.exists(path)) stop("Missing CSV: ", path)
  d <- read.csv(path, colClasses = "character", check.names = FALSE)
  required <- c("sc_cluster", "xenium_subcluster", "spearman_rho", "rank")
  if (!all(required %in% names(d)) || !nrow(d)) stop("Invalid matches CSV.")
  d$spearman_rho <- as.numeric(d$spearman_rho)
  d$rank <- as.integer(d$rank)
  if (any(!is.finite(d$spearman_rho) | abs(d$spearman_rho) > 1) ||
      anyNA(d$rank) || any(d$rank < 1) || anyNA(d$sc_cluster) ||
      anyNA(d$xenium_subcluster) || any(!nzchar(d$sc_cluster)) ||
      any(!nzchar(d$xenium_subcluster))) stop("Invalid match values.")
  sc <- sort(unique(d$sc_cluster), method = "radix")
  xe <- sort(unique(d$xenium_subcluster), method = "radix")
  ij <- cbind(match(d$sc_cluster, sc), match(d$xenium_subcluster, xe))
  if (anyDuplicated(as.data.frame(ij)) || nrow(d) != length(sc)*length(xe) ||
      min(length(sc), length(xe)) < 2) stop("Expected a complete correlation matrix.")
  rho <- matrix(NA_real_, length(sc), length(xe), dimnames = list(sc, xe))
  rho[ij] <- d$spearman_rho
  groups <- lapply(sc, function(s) {
    z <- d[d$sc_cluster == s, , drop = FALSE]
    z <- z[order(z$rank), , drop = FALSE]
    if (!identical(z$rank, seq_len(nrow(z))) || any(diff(z$spearman_rho) > 1e-12))
      stop("Invalid ranks for cluster ", s)
    z
  })
  dest <- file.path(out, "plots")
  dir.create(dest, recursive = TRUE, showWarnings = FALSE)
  if (!dir.exists(dest)) stop("Cannot create ", dest)
  save_plot <- function(name, draw, w = 10, h = 7) {
    for (ext in c("pdf", "tif")) {
      target <- file.path(dest, paste0(name, ".", ext))
      tmp <- tempfile(tmpdir = dest, fileext = paste0(".", ext))
      if (ext == "pdf") grDevices::cairo_pdf(tmp, width = w, height = h)
      else Cairo::CairoTIFF(tmp, width = w, height = h, units = "in", res = 600)
      tryCatch(draw(), finally = grDevices::dev.off())
      if (!file.rename(tmp, target)) stop("Cannot save ", target)
    }
  }
  pal <- colorRampPalette(c("#2166AC", "#F7F7F7", "#B2182B"))(101)
  heat <- function(m, heading) {
    layout(matrix(c(1, 2), 1), widths = c(8, 1))
    par(mar = c(10, 10, 4, 1))
    image(seq_len(ncol(m)), seq_len(nrow(m)), t(m[nrow(m):1, , drop = FALSE]),
          col = pal, zlim = c(-1, 1), axes = FALSE, xlab = "", ylab = "", main = heading)
    axis(1, at = seq_len(ncol(m)), labels = colnames(m), las = 2, cex.axis = min(0.85, 45/ncol(m)))
    axis(2, at = seq_len(nrow(m)), labels = rev(rownames(m)), las = 2, cex.axis = min(0.85, 45/nrow(m)))
    mtext("Xenium comb_subcluster", 1, line = 8.5)
    mtext("scRNA-seq cluster", 2, line = 8.5)
    box()
    par(mar = c(10, 0, 4, 4))
    image(1, seq(-1, 1, length.out = 101), matrix(seq(-1, 1, length.out = 101), 1),
          col = pal, zlim = c(-1, 1), axes = FALSE, xlab = "", ylab = "")
    axis(4, at = seq(-1, 1, .5), las = 1); mtext("rho", 4, line = 2.5)
  }
  w <- min(30, max(10, 5 + .25*length(xe)))
  h <- min(30, max(8, 5 + .25*length(sc)))
  save_plot("spearman_heatmap", function() heat(rho, "Spearman correlation"), w, h)
  ro <- hclust(dist(rho))$order; co <- hclust(dist(t(rho)))$order
  save_plot("spearman_clustered_heatmap", function() heat(rho[ro, co, drop = FALSE], "Hierarchically ordered Spearman correlation"), w, h)
  # Paginate cluster-level plots to keep labels legible.
  pages <- split(seq_along(sc), ceiling(seq_along(sc)/12))
  for (p in seq_along(pages)) {
    idx <- pages[[p]]; z <- groups[idx]; y <- rev(seq_along(z))
    best <- vapply(z, function(a) a$spearman_rho[1], numeric(1))
    second <- vapply(z, function(a) a$spearman_rho[2], numeric(1))
    labels <- vapply(z, function(a) paste(a$sc_cluster[1], "->", a$xenium_subcluster[1]), character(1))
    suffix <- sprintf("_%02d", p)
    save_plot(paste0("best_matches", suffix), function() {
      par(mar = c(5, 13, 4, 2)); plot(best, y, xlim = c(-1, 1), ylim = c(.5, length(y)+.5),
        yaxt = "n", pch = 19, col = "#2166AC", xlab = "Spearman rho", ylab = "", main = "Best Xenium matches")
      axis(2, at = y, labels = labels, las = 2, cex.axis = .8); abline(v = 0, lty = 3)
    }, 12, max(5, 2 + .4*length(y)))
    save_plot(paste0("best_vs_runner_up", suffix), function() {
      par(mar = c(5, 7, 4, 2)); plot(best, y, xlim = c(-1, 1), ylim = c(.5, length(y)+.5),
        yaxt = "n", pch = 19, col = "#2166AC", xlab = "Spearman rho", ylab = "", main = "Best vs. runner-up")
      axis(2, at = y, labels = sc[idx], las = 2); segments(second, y, best, y, col = "grey50")
      points(second, y, pch = 1, col = "#B2182B"); legend("bottomright", c("Best", "Runner-up"), pch = c(19, 1), col = c("#2166AC", "#B2182B"), bty = "n")
    }, 10, max(5, 2 + .4*length(y)))
  }
  for (p in seq_along(groups)) {
    z <- head(groups[[p]], 5)
    save_plot(sprintf("top5_cluster_%03d", p), function() {
      par(mar = c(5, 12, 4, 2)); barplot(rev(z$spearman_rho), names.arg = rev(z$xenium_subcluster),
        horiz = TRUE, las = 1, xlim = c(-1, 1), col = "#2166AC", xlab = "Spearman rho",
        main = paste("Top matches: scRNA-seq cluster", z$sc_cluster[1])); abline(v = 0)
    }, 10, 5)
  }
  save_plot("correlation_distribution", function() {
    hist(d$spearman_rho, breaks = seq(-1, 1, by = .05), xlim = c(-1, 1), col = "#2166AC",
         main = "All pairwise Spearman correlations", xlab = "Spearman rho")
  })
  message("Saved plots to ", dest)
}

if ("--plot-only" %in% args) {
  if (any(!grepl("^--out=", args) & args != "--plot-only")) stop(usage)
  out <- arg_value("--out")
  if (is.null(out) || !dir.exists(out)) stop("--plot-only requires an existing --out directory.")
  plot_results(out)
  quit(save = "no")
}

valid <- args == "--dry-run" | grepl("^--(sc|xenium|out|sc-cluster-column)=", args)
sc_path <- arg_value("--sc")
out <- arg_value("--out")
if (any(!valid) || is.null(sc_path) || is.null(out)) stop(usage)
sc_cluster_column <- arg_value("--sc-cluster-column", "seurat_clusters")

here::i_am("scripts/xenium_compare_sc_subcluster_spearman.R")
source(here::here("scripts", "R", "config.R"))
config <- load_pipeline_config()
project_path <- function(path) {
  if (startsWith(path, "/")) path else here::here(path)
}
sc_path <- project_path(sc_path)
xenium_path <- project_path(arg_value("--xenium", file.path(
  config$project$outputs_dir, "xenium", "vz_rl", "nonspatial",
  "03_merged", "rds", "Xenium_VZRL_merged.rds"
)))
out <- project_path(out)
inputs <- c(
  scrna = sc_path, xenium = xenium_path,
  panel = resolve_config_path(config$inputs$xenium_panel_genes, config),
  manifest = resolve_config_path(config$manifests$samples, config)
)
input_info <- file.info(inputs)[, c("isdir", "size", "mtime")]
checks <- c(regular_nonempty_inputs = all(!is.na(input_info$size) &
              input_info$size > 0 & !input_info$isdir),
            distinct_objects = normalizePath(sc_path, mustWork = FALSE) !=
              normalizePath(xenium_path, mustWork = FALSE),
            fresh_output_directory = !file.exists(out))
cat("scRNA-seq:", sc_path, "\nCluster column:", sc_cluster_column,
    "\nXenium:", xenium_path, "\nXenium group: comb_subcluster",
    "\nOutput:", out, "\n")
if ("--dry-run" %in% args) {
  ok <- compact_dry_run("Pooled Spearman comparison (paths only; no RDS loaded)",
                        inputs, out, checks)
  quit(save = "no", status = if (ok) 0L else 1L)
}
if (!all(checks)) stop("Input or output checks failed. Run --dry-run for details.")

suppressPackageStartupMessages(library(SeuratObject))
source(here::here("scripts", "R", "metaneighbor_original_io.R"))
panel <- readRDS(inputs[["panel"]])
if (!is.character(panel) || !mn_text(panel) || anyDuplicated(panel)) stop("Invalid Xenium panel genes.")
samples <- as.character(load_sample_manifest(config)$sample_id)
if (!mn_text(samples) || anyDuplicated(samples)) stop("Invalid Xenium sample manifest.")

pool_counts <- function(path, assay, group_column, dataset) {
  message("Loading ", dataset, ": ", path)
  object <- readRDS(path)
  if (!inherits(object, "Seurat")) stop(dataset, ": expected a Seurat object.")
  metadata <- mn_metadata(object)
  ids <- rownames(metadata)
  if (!identical(colnames(object), ids)) stop(dataset, ": metadata and cell IDs differ.")
  if (!group_column %in% names(metadata)) stop(dataset, ": missing saved cluster column ", group_column)
  labels <- as.character(metadata[[group_column]])
  if (!mn_text(labels) || any(labels != trimws(labels))) stop(dataset, ": missing or invalid labels.")
  if (dataset == "Xenium" &&
      (!mn_text(metadata$orig.ident) || !setequal(as.character(metadata$orig.ident), samples))) {
    stop("Xenium sample IDs differ from the authoritative manifest.")
  }
  groups <- sort(unique(labels), method = "radix")
  group_id <- match(labels, groups)
  if (length(groups) < 2L) stop(dataset, ": at least two populated groups are required.")

  blocks <- mn_raw_blocks(object, assay)
  original_genes <- rownames(blocks[[1L]])
  if (!mn_text(original_genes) || anyDuplicated(original_genes)) stop(dataset, ": invalid gene IDs.")
  genes <- intersect(panel, original_genes)
  if (length(genes) < 3L) stop(dataset, ": fewer than three exact panel-gene matches.")
  pooled <- matrix(0, length(genes), length(groups), dimnames = list(genes, groups))
  seen <- integer(length(ids))
  for (layer in names(blocks)) {
    block <- blocks[[layer]]
    block_ids <- colnames(block)
    if (!mn_text(block_ids) || anyDuplicated(block_ids) ||
        !identical(rownames(block), original_genes)) {
      stop(dataset, ": invalid gene or cell IDs in ", layer)
    }
    cell_index <- match(block_ids, ids)
    if (anyNA(cell_index)) stop(dataset, ": count cells absent from metadata in ", layer)
    seen[cell_index] <- seen[cell_index] + 1L
    counts <- block[genes, , drop = FALSE]
    values <- if (inherits(counts, "sparseMatrix")) methods::slot(counts, "x") else as.vector(counts)
    if (any(!is.finite(values) | values < 0 | values != trunc(values))) {
      stop(dataset, ": expected finite nonnegative integer counts in ", layer)
    }
    design <- Matrix::sparseMatrix(i = seq_along(cell_index), j = group_id[cell_index], x = 1,
                                   dims = c(length(cell_index), length(groups)))
    pooled <- pooled + as.matrix(counts %*% design)
  }
  if (any(seen != 1L)) stop(dataset, ": each cell must occur in exactly one raw count layer.")
  cells <- setNames(tabulate(group_id, length(groups)), groups)
  message(dataset, ": pooled ", length(ids), " cells into ", length(groups), " groups.")
  list(counts = pooled, cells = cells)
}

sc <- pool_counts(sc_path, "RNA", sc_cluster_column, "scRNA-seq")
gc()
xenium <- pool_counts(xenium_path, "Xenium", "comb_subcluster", "Xenium")
gc()
shared <- intersect(rownames(sc$counts), rownames(xenium$counts))
if (length(shared) < 3L) stop("Fewer than three genes were measured in both datasets.")
sc_counts <- sc$counts[shared, , drop = FALSE]
xenium_counts <- xenium$counts[shared, , drop = FALSE]
measured <- rowSums(sc_counts) > 0 | rowSums(xenium_counts) > 0
genes <- shared[measured]
if (length(genes) < 3L) stop("Fewer than three shared genes were detected.")

log_cpm <- function(counts, dataset) {
  totals <- colSums(counts)
  if (any(!is.finite(totals) | totals <= 0)) {
    stop(dataset, ": no shared-gene counts for ", paste(colnames(counts)[totals <= 0], collapse = ", "))
  }
  result <- log1p(sweep(counts, 2L, totals / 1e6, "/"))
  constant <- apply(result, 2L, function(profile) all(profile == profile[[1L]]))
  if (any(constant)) stop(dataset, ": constant profiles for ", paste(colnames(result)[constant], collapse = ", "))
  result
}
rho <- stats::cor(log_cpm(sc_counts[genes, , drop = FALSE], "scRNA-seq"),
                  log_cpm(xenium_counts[genes, , drop = FALSE], "Xenium"), method = "spearman")
if (any(!is.finite(rho))) stop("Non-finite Spearman correlation.")
matches <- lapply(seq_len(nrow(rho)), function(i) {
  cluster <- rownames(rho)[[i]]
  ranked <- order(-rho[i, ], colnames(rho), method = "radix")
  labels <- colnames(rho)[ranked]
  data.frame(sc_cluster = cluster, sc_cells = unname(sc$cells[cluster]),
             xenium_subcluster = labels, xenium_cells = unname(xenium$cells[labels]),
             spearman_rho = unname(rho[i, ranked]), rank = seq_along(ranked))
})
best <- lapply(matches, function(rows) {
  data.frame(sc_cluster = rows$sc_cluster[[1]], sc_cells = rows$sc_cells[[1]],
             best_match = rows$xenium_subcluster[[1]], best_xenium_cells = rows$xenium_cells[[1]],
             best_rho = rows$spearman_rho[[1]], runner_up = rows$xenium_subcluster[[2]],
             runner_up_xenium_cells = rows$xenium_cells[[2]], runner_up_rho = rows$spearman_rho[[2]],
             rho_gap = rows$spearman_rho[[1]] - rows$spearman_rho[[2]],
             tied_best_count = sum(abs(rows$spearman_rho - rows$spearman_rho[[1]]) < 1e-12))
})
if (!identical(file.info(inputs)[, c("isdir", "size", "mtime")], input_info)) {
  stop("An input changed during comparison. Review the source files before retrying.")
}
if (!dir.create(out, recursive = TRUE)) stop("Cannot create fresh output directory: ", out)
write.csv(do.call(rbind, matches), file.path(out, "all_spearman_matches.csv"), row.names = FALSE)
write.csv(do.call(rbind, best), file.path(out, "best_matches.csv"), row.names = FALSE)
write.csv(data.frame(gene = shared, used = measured), file.path(out, "shared_genes.csv"), row.names = FALSE)
write.csv(data.frame(input = names(inputs), path = unname(inputs),
                     size_bytes = input_info$size, mtime = input_info$mtime),
          file.path(out, "input_provenance.csv"), row.names = FALSE)
writeLines(c(
  paste("scRNA-seq assay: RNA; existing cluster column:", sc_cluster_column),
  "Xenium assay: Xenium; pooled by exact comb_subcluster across source branches.",
  "Count sums per group, log1p CPM over shared panel genes detected in either dataset; raw Spearman rho.",
  "Rank ties sort by label. tied_best_count records correlations within 1e-12 of first place.",
  paste("Genes scored:", length(genes))
), file.path(out, "COMPLETED.txt"))
message("Wrote ", nrow(rho) * ncol(rho), " comparisons across ", length(genes), " genes to ", out)

plot_results(out)
