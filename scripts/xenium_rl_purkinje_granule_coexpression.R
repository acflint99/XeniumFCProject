#!/usr/bin/env Rscript
# Compare granule and Purkinje markers in reviewed RL cluster 1.
# Expected 4-10 minutes on Cheaha, chiefly the validated RL RDS read.
args <- commandArgs(trailingOnly = TRUE)
out_arg <- grep("^--out=.+$", args, value = TRUE)
if (length(out_arg) != 1L || any(!args %in% c(out_arg, "--dry-run"))) {
  stop("Supply --out=NEW_PROJECT_RELATIVE_DIRECTORY and optionally --dry-run.")
}
here::i_am("scripts/xenium_rl_purkinje_granule_coexpression.R")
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
target <- "Late-born Purkinjes 1"
mapping <- labels[labels$cluster_id == 1, , drop = FALSE]
if (!identical(mapping$RL_subcluster, target) ||
    !identical(mapping$source_column, "Xenium_snn_res.0.8")) stop("Unexpected cluster 1 label or source.")
cluster_column <- mapping$source_column
groups <- c(target, "Differentiating GCs", "Mature GCs", "Maturing Purkinjes")
summary <- read.csv(qc, stringsAsFactors = FALSE)
if (anyDuplicated(summary$RL_subcluster)) stop("Duplicate RL QC summary labels.")
expected <- summary$cell_count[match(groups, summary$RL_subcluster)]
if (anyNA(expected) || any(expected < 1)) stop("Missing group in RL QC summary.")

message("Loading reviewed RL object and saved umap_clean embedding.")
obj <- readRDS(query)
md <- obj[[]]
embedding <- Embeddings(obj, "umap_clean")
required <- c("orig.ident", "RL_subcluster", cluster_column)
if (!all(required %in% names(md)) || anyDuplicated(rownames(md)) ||
    !identical(rownames(md), colnames(obj)) || !identical(rownames(md), rownames(embedding)) ||
    ncol(embedding) < 2L || any(!is.finite(embedding[, 1:2])) ||
    !setequal(md$orig.ident, load_sample_manifest(config)$sample_id)) stop("Invalid RL metadata or UMAP alignment.")
target_cells <- which(as.character(md[[cluster_column]]) == "1")
if (!identical(target_cells, which(md$RL_subcluster == target))) stop("Raw cluster 1 and reviewed label disagree.")
selected <- which(md$RL_subcluster %in% groups)
cells <- data.frame(cell_id = rownames(md)[selected], sample = md$orig.ident[selected],
                    group = as.character(md$RL_subcluster[selected]),
                    umap_1 = embedding[selected, 1L], umap_2 = embedding[selected, 2L])
if (!identical(unname(as.integer(table(factor(cells$group, levels = groups)))), as.integer(expected))) {
  stop("Selected group counts disagree with the RL QC summary.")
}

granule <- c("NEUROD1", "SLC17A7", "GABRA6")
purkinje <- c("FOXP4", "CALB1", "ITPR1")
context <- c("VSTM2L", "RPRM", "KCNC1", "PCP4", "CA8", "RORA", "GAD1", "GAD2", "EOMES", "SLC17A6")
assay <- obj[["Xenium"]]
genes <- intersect(c(granule, purkinje, context), rownames(assay))
required_genes <- c(granule, purkinje, "VSTM2L")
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
cells$depth_bin <- floor(log2(depth))
g <- marker_counts[, granule, drop = FALSE]
p <- marker_counts[, purkinje, drop = FALSE]
summarize_detection <- function(granule_positive, purkinje_positive, rule) {
  strata <- interaction(cells$group, cells$sample, cells$depth_bin, drop = TRUE)
  a <- granule_positive
  b <- purkinje_positive
  counts <- rowsum(cbind(n = 1, granule = a, purkinje = b, both = a & b,
                         granule_only = a & !b, purkinje_only = b & !a, neither = !a & !b), strata)
  first <- match(rownames(counts), as.character(strata))
  data.frame(rule = rule, cells[first, c("group", "sample", "depth_bin")], counts,
             expected_both = counts[, "granule"] * counts[, "purkinje"] / counts[, "n"],
             row.names = NULL)
}
g2 <- rowSums(g > 0) >= 2
p2 <- rowSums(p > 0) >= 2
gs <- rowSums(g >= 2) >= 2
ps <- rowSums(p >= 2) >= 2
rules <- rbind(
  summarize_detection(rowSums(g > 0) >= 1, rowSums(p > 0) >= 1, "one_gene_each"),
  summarize_detection(g2, p2, "two_genes_each"),
  summarize_detection(gs, ps, "two_genes_each_two_umis"),
  summarize_detection(gs, marker_counts[, "VSTM2L"] >= 2, "strong_granule_and_VSTM2L_two_umis")
)
profile <- function(a, b) ifelse(a & b, "Both", ifelse(a, "Granule only", ifelse(b, "Purkinje only", "Neither")))
cells$two_genes <- profile(g2, p2)
cells$strict <- profile(gs, ps)
cells$granule_log_cpm <- log1p(1e6 * rowSums(g) / depth)
cells$purkinje_log_cpm <- log1p(1e6 * rowSums(p) / depth)
cells$VSTM2L_log_cpm <- log1p(1e6 * marker_counts[, "VSTM2L"] / depth)
if (!identical(file.info(inputs)[, c("size", "mtime")], info)) stop("An input changed during the audit.")
if (!dir.create(out, recursive = TRUE)) stop("Cannot create protected output.")
write.csv(cbind(cells, marker_counts), file.path(out, "cell_marker_counts_umap.csv"), row.names = FALSE)
write.csv(rules, file.path(out, "marker_detection_by_sample_depth.csv"), row.names = FALSE)
write.csv(data.frame(path = inputs, info), file.path(out, "input_provenance.csv"), row.names = FALSE)

display <- cells[cells$group == target, ]
full <- embedding[unique(round(seq(1, nrow(embedding), length.out = min(nrow(embedding), 60000L)))), 1:2]
colors <- c("Neither" = "#C8CFD5", "Granule only" = "#087A73", "Purkinje only" = "#AF355E", "Both" = "#533A9C")
plot_path <- file.path(out, "RL_cluster1_marker_UMAP.png")
plot_device <- if (capabilities("aqua")) "quartz" else "cairo"
grDevices::png(plot_path, width = 2100, height = 1430, res = 175, type = plot_device)
graphics::par(mfrow = c(2, 3), mar = c(3.3, 3.5, 3, 1), mgp = c(1.7, 0.5, 0))
graphics::plot(full, pch = 16, cex = .21, col = "#D9DFE4", xlab = "UMAP 1", ylab = "UMAP 2",
               asp = 1, main = "Cluster 1 within the RL UMAP")
graphics::points(display$umap_1, display$umap_2, pch = 16, cex = .24, col = "#164C65")
for (rule in c("two_genes", "strict")) {
  graphics::plot(display$umap_1, display$umap_2, type = "n", asp = 1,
                 xlab = "UMAP 1", ylab = "UMAP 2",
                 main = if (rule == "strict") "Two genes each, >=2 UMIs per gene" else "Two detected genes per program")
  for (category in names(colors)) {
    i <- display[[rule]] == category
    graphics::points(display$umap_1[i], display$umap_2[i], pch = 16, cex = .24,
                     col = grDevices::adjustcolor(colors[category], alpha.f = .6))
  }
  if (rule == "strict") graphics::legend("bottomleft", names(colors), col = colors, pch = 16, cex = .73, bty = "n")
}
palette <- grDevices::colorRampPalette(c("#E5E8EB", "#59A9A0", "#0D4658"))(101)
for (field in c("granule_log_cpm", "purkinje_log_cpm", "VSTM2L_log_cpm")) {
  v <- display[[field]]
  upper <- max(1, stats::quantile(v, .98))
  order <- order(v)
  color <- palette[1L + floor(100 * pmin(v[order] / upper, 1))]
  graphics::plot(display$umap_1[order], display$umap_2[order], pch = 16, cex = .24,
                 col = color, asp = 1, xlab = "UMAP 1", ylab = "UMAP 2",
                 main = switch(field, granule_log_cpm = "Granule marker signal",
                               purkinje_log_cpm = "Purkinje marker signal", "VSTM2L"))
  graphics::mtext(sprintf("log1p CPM, 0-%.1f (top 2%% clipped)", upper), line = .2, cex = .65)
}
invisible(grDevices::dev.off())
if (!file.exists(plot_path) || file.info(plot_path)$size <= 0) stop("UMAP rendering did not produce a PNG.")
file.copy(here::here("scripts", "xenium_rl_purkinje_granule_coexpression.R"), file.path(out, "script_snapshot.R"))
writeLines(c("Raw counts and saved umap_clean from the reviewed without_ecn RL object.",
             paste("Granule markers:", paste(granule, collapse = ", ")),
             paste("Purkinje markers:", paste(purkinje, collapse = ", ")),
             "VSTM2L is shown separately. UMAP embeddings and original labels are preserved.",
             "Expected overlap assumes independence within group, sample and log2 library depth bin."),
           file.path(out, "COMPLETED.txt"))
message("Completed marker and UMAP audit for ", nrow(display), " RL cluster 1 cells.")
