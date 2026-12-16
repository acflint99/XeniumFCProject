#!/usr/bin/env Rscript
# Compare mature UBC and granule markers on the saved RL UMAP.
# Expected 2-6 minutes on Cheaha, chiefly the reviewed RL RDS read.
args <- commandArgs(trailingOnly = TRUE)
out_arg <- grep("^--out=.+$", args, value = TRUE)
if (length(out_arg) != 1L || any(!args %in% c(out_arg, "--dry-run"))) {
  stop("Supply --out=NEW_PROJECT_RELATIVE_DIRECTORY and optionally --dry-run.")
}
here::i_am("scripts/xenium_rl_mature_ubc_granule_coexpression.R")
source(here::here("scripts", "R", "config.R"))
source(here::here("scripts", "R", "rl_analysis_variant.R"))
config <- load_pipeline_config()
rl_root <- rl_analysis_root(here::here(config$project$outputs_dir), "without_ecn")
stage <- file.path(rl_root, "06_subclusters")
query <- file.path(stage, "rds", "Xenium_RL_subclusters.rds")
annotation <- file.path(stage, "tables", "Xenium_RL_subcluster_labels.csv")
qc <- file.path(stage, "tables", "Xenium_RL_Subcluster_QC_Summary.csv")
out <- here::here(sub("^--out=", "", out_arg))
inputs <- c(query, annotation, qc)
if (any(!file.exists(inputs))) stop("Missing input: ", paste(inputs[!file.exists(inputs)], collapse = "; "))
if (file.exists(out)) stop("Output already exists: ", out)
message("Query: ", query, "\nOutput: ", out)
if ("--dry-run" %in% args) {
  message("DRY-RUN PASS | paths only; no expression object loaded.")
  quit(save = "no")
}

suppressPackageStartupMessages(library(SeuratObject))
info <- file.info(inputs)[, c("size", "mtime")]
labels <- read.csv(annotation, stringsAsFactors = FALSE)
groups <- c("Mature UBCs 3", "Mature UBCs 2", "Mature UBCs 1", "Mature GCs")
cluster_ids <- c("10", "2", "0", "11")
cluster_column <- "Xenium_snn_res.0.8"
idx <- match(cluster_ids, as.character(labels$cluster_id))
if (anyNA(idx) || anyDuplicated(labels$cluster_id) ||
    !identical(as.character(labels$RL_subcluster[idx]), groups) ||
    !all(labels$source_column[idx] == cluster_column)) stop("Unexpected reviewed RL labels or partition.")
summary <- read.csv(qc, stringsAsFactors = FALSE)
if (anyDuplicated(summary$RL_subcluster)) stop("Duplicate RL QC summary labels.")
expected <- summary$cell_count[match(groups, summary$RL_subcluster)]
if (anyNA(expected) || any(expected < 1)) stop("Missing group in RL QC summary.")

message("Loading reviewed RL object and saved umap_clean embedding.")
obj <- readRDS(query)
md <- obj[[]]
embedding <- Embeddings(obj, "umap_clean")
required <- c("orig.ident", "consensus_label", "RL_subcluster", cluster_column)
if (!all(required %in% names(md)) || anyDuplicated(rownames(md)) ||
    !identical(rownames(md), colnames(obj)) || !identical(rownames(md), rownames(embedding)) ||
    ncol(embedding) < 2L || any(!is.finite(embedding[, 1:2])) ||
    !setequal(md$orig.ident, load_sample_manifest(config)$sample_id)) stop("Invalid RL metadata or UMAP alignment.")
for (i in seq_along(groups)) {
  if (!identical(which(as.character(md[[cluster_column]]) == cluster_ids[i]),
                 which(md$RL_subcluster == groups[i]))) stop("Raw cluster and reviewed label disagree: ", groups[i])
}
selected <- which(md$RL_subcluster %in% groups)
cells <- data.frame(cell_id = rownames(md)[selected], sample = md$orig.ident[selected],
                    group = as.character(md$RL_subcluster[selected]),
                    consensus_label = as.character(md$consensus_label[selected]),
                    umap_1 = embedding[selected, 1L], umap_2 = embedding[selected, 2L])
if (!identical(as.integer(table(factor(cells$group, levels = groups))), as.integer(expected)) ||
    anyNA(cells$consensus_label) || any(!nzchar(cells$consensus_label))) {
  stop("Selected group counts or consensus labels disagree with the RL source.")
}

granule <- c("NEUROD1", "SLC17A7", "GABRA6")
anchors <- c("FAT2", "LGR4", "TRPC3", "PTPRM")
ubc <- c(anchors, "RELN", "TRH", "CBLN1")
context <- c("GRIA2", "VSTM2L", "EOMES", "OTX2", "CNTN2", "SLC17A6")
assay <- obj[["Xenium"]]
genes <- intersect(c(granule, ubc, context), rownames(assay))
required_genes <- c(granule, ubc)
if (!all(required_genes %in% genes)) stop("Missing primary markers: ", paste(setdiff(required_genes, genes), collapse = ", "))
layers <- Layers(assay, search = "^counts($|\\.)")
if (!length(layers)) stop("No raw Xenium count layer.")
marker_counts <- matrix(NA_real_, nrow(cells), length(genes), dimnames = list(NULL, genes))
depth <- rep(NA_real_, nrow(cells))
for (layer in layers) {
  ids <- intersect(Cells(assay, layer = layer), cells$cell_id)
  if (!length(ids)) next
  i <- match(ids, cells$cell_id)
  if (any(!is.na(depth[i]))) stop("A cell occurs in multiple count layers.")
  counts <- LayerData(assay, layer = layer, cells = ids)
  if (!identical(colnames(counts), ids) || !all(genes %in% rownames(counts))) stop("Count IDs differ.")
  depth[i] <- Matrix::colSums(counts)
  marker_counts[i, ] <- t(as.matrix(counts[genes, , drop = FALSE]))
}
if (any(!is.finite(depth) | depth <= 0) || any(!is.finite(marker_counts) | marker_counts < 0 |
                                             marker_counts != floor(marker_counts))) stop("Missing or invalid counts.")
rm(obj, assay, counts, md)
gc()


cells$total_umis <- depth
cells$depth_bin <- floor(4 * log2(depth))
g <- marker_counts[, granule, drop = FALSE]
u <- marker_counts[, ubc, drop = FALSE]
a <- marker_counts[, anchors, drop = FALSE]
b <- marker_counts[, c("RELN", "TRH", "CBLN1"), drop = FALSE]
summarize_detection <- function(granule_positive, ubc_positive, rule) {
  strata <- interaction(cells$group, cells$sample, cells$depth_bin, drop = TRUE)
  g <- granule_positive
  u <- ubc_positive
  counts <- rowsum(cbind(n = 1, granule = g, ubc = u, both = g & u,
                         granule_only = g & !u, ubc_only = u & !g, neither = !u & !g), strata)
  first <- match(rownames(counts), as.character(strata))
  data.frame(rule = rule, cells[first, c("group", "sample", "depth_bin")], counts,
             expected_both = counts[, "granule"] * counts[, "ubc"] / counts[, "n"],
             row.names = NULL)
}
g2 <- rowSums(g > 0) >= 2
u2 <- rowSums(u > 0) >= 2 & rowSums(a > 0) >= 1
gs <- rowSums(g >= 2) >= 2
us <- rowSums(u >= 2) >= 2 & rowSums(a >= 2) >= 1
rules <- rbind(
  summarize_detection(g2, u2, "two_genes_with_ubc_anchor"),
  summarize_detection(gs, us, "two_genes_two_umis_with_ubc_anchor"),
  summarize_detection(g2, rowSums(b > 0) >= 2, "two_shared_ubc_markers_without_anchor"),
  summarize_detection(g2, rowSums(a > 0) >= 2, "two_ubc_anchors")
)
profile <- function(g, u) ifelse(g & u, "Both", ifelse(g, "Granule only", ifelse(u, "UBC only", "Neither")))
cells$two_genes <- profile(g2, u2)
cells$strict <- profile(gs, us)
cells$granule_log_cpm <- log1p(1e6 * rowSums(g) / depth)
cells$ubc_anchor_log_cpm <- log1p(1e6 * rowSums(a) / depth)
if (!identical(file.info(inputs)[, c("size", "mtime")], info)) stop("An input changed during the audit.")
if (!dir.create(out, recursive = TRUE)) stop("Cannot create protected output.")
write.csv(cbind(cells, marker_counts), file.path(out, "cell_marker_counts_umap.csv"), row.names = FALSE)
write.csv(rules, file.path(out, "marker_detection_by_sample_depth.csv"), row.names = FALSE)
write.csv(data.frame(path = inputs, info), file.path(out, "input_provenance.csv"), row.names = FALSE)

colors <- c("Neither" = "#CBCFD5", "Granule only" = "#087A73", "UBC only" = "#A44C37", "Both" = "#50368F")
plot_path <- file.path(out, "RL_mature_UBC_granule_UMAP.png")
plot_device <- if (capabilities("aqua")) "quartz" else "cairo"
grDevices::png(plot_path, width = 2100, height = 1820, res = 165, type = plot_device)
graphics::par(mfrow = c(2, 2), mar = c(3.1, 3.1, 3, 1), mgp = c(1.7, 0.5, 0))
background <- embedding[unique(round(seq(1, nrow(embedding), length.out = min(nrow(embedding), 60000L)))), 1:2]
for (group in groups) {
  d <- cells[cells$group == group, ]
  graphics::plot(background, pch = 16, cex = .2, col = "#E6E8EB", asp = 1,
                 xlab = "UMAP 1", ylab = "UMAP 2", main = group)
  for (category in names(colors)) {
    i <- d$two_genes == category
    graphics::points(d$umap_1[i], d$umap_2[i], pch = 16, cex = .32,
                     col = grDevices::adjustcolor(colors[category], alpha.f = .65))
  }
  graphics::mtext(paste(format(nrow(d), big.mark = ","), "cells"), line = .2, cex = .72)
  if (group == groups[1]) graphics::legend("bottomleft", names(colors), col = colors, pch = 16, cex = .8, bty = "n")
}
invisible(grDevices::dev.off())

zoom_path <- file.path(out, "RL_mature_UBC_targets_UMAP.png")
grDevices::png(zoom_path, width = 2100, height = 1490, res = 165, type = plot_device)
graphics::par(mfrow = c(2, 3), mar = c(3.1, 3.1, 3, 1), mgp = c(1.7, 0.5, 0))
palette <- grDevices::colorRampPalette(c("#E5E8EB", "#60A8A1", "#123F5E"))(101)
fields <- c("ubc_anchor_log_cpm", "granule_log_cpm")
upper <- vapply(fields, function(field) max(1, stats::quantile(cells[[field]], .98)), 1.0)
for (group in groups[1:2]) {
  d <- cells[cells$group == group, ]
  graphics::plot(d$umap_1, d$umap_2, type = "n", asp = 1,
                 xlab = "UMAP 1", ylab = "UMAP 2", main = paste(group, "strict overlap"))
  for (category in names(colors)) {
    i <- d$strict == category
    graphics::points(d$umap_1[i], d$umap_2[i], pch = 16, cex = .25,
                     col = grDevices::adjustcolor(colors[category], alpha.f = .65))
  }
  if (group == groups[1]) graphics::legend("bottomleft", names(colors), col = colors, pch = 16, cex = .72, bty = "n")
  for (field in fields) {
    v <- d[[field]]
    order <- order(v)
    color <- palette[1L + floor(100 * pmin(v[order] / upper[[field]], 1))]
    graphics::plot(d$umap_1[order], d$umap_2[order], pch = 16, cex = .27,
                   col = color, asp = 1, xlab = "UMAP 1", ylab = "UMAP 2",
                   main = if (field == fields[1]) "UBC anchor markers" else "Granule markers")
    graphics::mtext(sprintf("log1p CPM, clipped at %.1f", upper[[field]]), line = .2, cex = .72)
  }
}
invisible(grDevices::dev.off())
if (any(!file.exists(c(plot_path, zoom_path))) ||
    any(file.info(c(plot_path, zoom_path))$size <= 0)) stop("UMAP rendering failed.")
file.copy(here::here("scripts", "xenium_rl_mature_ubc_granule_coexpression.R"), file.path(out, "script_snapshot.R"))
writeLines(c("Raw counts and saved umap_clean from the December 9 without_ecn RL source.",
             paste("Granule markers:", paste(granule, collapse = ", ")),
             paste("Mature UBC panel:", paste(ubc, collapse = ", ")),
             paste("Required anchor within mature UBC gate:", paste(anchors, collapse = ", ")),
             "Main gate requires two detected genes per program; strict gate requires two counts per detected gene.",
             "Expected overlap assumes independence within group, sample and quarter-log2 library depth bin."),
           file.path(out, "COMPLETED.txt"))
message("Completed marker and UMAP audit for ", nrow(cells), " cells across four groups.")
