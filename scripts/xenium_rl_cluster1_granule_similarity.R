#!/usr/bin/env Rscript
# Compare RL cluster 1 to existing granule subclusters by held-out-sample Spearman.
# Expected 2-6 minutes on Cheaha, chiefly the RL RDS read and count aggregation.
args <- commandArgs(trailingOnly = TRUE)
out_arg <- grep("^--out=.+$", args, value = TRUE)
if (length(out_arg) != 1L || any(!args %in% c(out_arg, "--dry-run"))) {
  stop("Supply --out=NEW_PROJECT_RELATIVE_DIRECTORY and optionally --dry-run.")
}
here::i_am("scripts/xenium_rl_cluster1_granule_similarity.R")
source(here::here("scripts", "R", "config.R"))
source(here::here("scripts", "R", "rl_analysis_variant.R"))
source(here::here("scripts", "R", "reference_similarity_plots.R"))
config <- load_pipeline_config()
stage <- file.path(rl_analysis_root(here::here(config$project$outputs_dir), "without_ecn"), "06_subclusters")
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
input_info <- file.info(inputs)[, c("size", "mtime")]
target <- "Late-born Purkinjes 1"
labels <- read.csv(annotation, stringsAsFactors = FALSE)
mapping <- labels[labels$cluster_id == 1, , drop = FALSE]
if (!identical(mapping$RL_subcluster, target) ||
    !identical(mapping$source_column, "Xenium_snn_res.0.8")) stop("Unexpected cluster 1 label or source.")
candidates <- c("Prolif GCPs 1", "Prolif GCPs 2", "Cycling GCPs",
                "Differentiating GCs", "Migrating GCs 1", "Migrating GCs 2", "Mature GCs")
controls <- c(candidates, "Maturing Purkinjes")
obj <- readRDS(query)
md <- obj[[]]
required <- c("orig.ident", "RL_subcluster", mapping$source_column)
if (!all(required %in% names(md)) || anyDuplicated(rownames(md)) ||
    !identical(rownames(md), colnames(obj)) ||
    !setequal(md$orig.ident, load_sample_manifest(config)$sample_id)) stop("Invalid RL metadata or sample manifest.")
if (!identical(which(md$RL_subcluster == target), which(as.character(md[[mapping$source_column]]) == "1"))) {
  stop("Raw cluster 1 and reviewed label disagree.")
}
counts_manifest <- read.csv(qc, stringsAsFactors = FALSE)
label <- as.character(md$RL_subcluster)
if (anyNA(label) || anyDuplicated(counts_manifest$RL_subcluster) ||
    !setequal(label, counts_manifest$RL_subcluster) ||
    !identical(as.integer(table(factor(label, levels = counts_manifest$RL_subcluster))),
               as.integer(counts_manifest$cell_count))) stop("RL labels and count manifest disagree.")
idx <- which(label != "Unresolved")
cells <- rownames(md)[idx]
group <- data.frame(label = label[idx], sample = as.character(md$orig.ident[idx]))
pairs <- unique(group)
key <- function(g) paste(g$sample, g$label, sep = "\n")
grouping <- match(key(group), key(pairs))
stopifnot(!anyNA(grouping), all(c(target, controls) %in% pairs$label))

assay <- obj[["Xenium"]]
genes <- rownames(assay)
layers <- Layers(assay, search = "^counts($|\\.)")
if (!length(layers) || anyDuplicated(genes)) stop("Invalid Xenium count layers or genes.")
pb <- matrix(0, nrow = length(genes), ncol = nrow(pairs), dimnames = list(genes, NULL))
seen <- integer(length(cells))
for (layer in layers) {
  ids <- intersect(Cells(assay, layer = layer), cells)
  if (!length(ids)) next
  loc <- match(ids, cells)
  counts <- LayerData(assay, layer = layer, cells = ids)
  if (!identical(colnames(counts), ids) || !setequal(rownames(counts), genes) ||
      any(!is.finite(counts@x) | counts@x < 0 | counts@x != floor(counts@x))) stop("Invalid raw count layer: ", layer)
  design <- Matrix::sparseMatrix(i = seq_along(loc), j = grouping[loc], x = 1,
                                  dims = c(length(loc), nrow(pairs)))
  seen[loc] <- seen[loc] + 1L
  pb <- pb + as.matrix(counts[genes, , drop = FALSE] %*% design)
}
if (any(seen != 1L) || any(colSums(pb) <= 0)) stop("Invalid count-layer coverage or empty pseudobulk.")
pairs$cells <- tabulate(grouping, nbins = nrow(pairs))
rm(obj, md, assay, counts, design)
gc()

expression <- log1p(sweep(pb, 2, colSums(pb) / 1e6, "/"))
samples <- unique(pairs$sample[pairs$label == target])
training_groups <- setdiff(unique(pairs$label), target)
held_out <- lapply(samples, function(s) {
  train <- which(pairs$sample != s & pairs$label != target)
  ref <- vapply(training_groups, function(label) {
    rowMeans(expression[, train[pairs$label[train] == label], drop = FALSE])
  }, numeric(nrow(expression)))
  keep <- apply(ref, 1L, stats::sd) > 0
  ref <- ref[keep, , drop = FALSE]
  background <- rowMeans(ref)
  test <- which(pairs$sample == s & pairs$label %in% c(target, controls))
  observed <- expression[keep, test, drop = FALSE]
  ref <- ref[, controls, drop = FALSE]
  raw <- make_reference_spearman(ref)(observed)
  specificity <- make_reference_spearman(ref - background)(observed - background)
  results <- expand.grid(query_group = pairs$label[test], reference_group = controls, stringsAsFactors = FALSE)
  data.frame(sample = s, results, spearman = as.vector(raw), specificity = as.vector(specificity))
})
scores <- do.call(rbind, held_out)
if (any(!is.finite(scores$spearman) | !is.finite(scores$specificity)) ||
    anyDuplicated(scores[c("sample", "query_group", "reference_group")])) stop("Invalid held-out score matrix.")
if (!identical(file.info(inputs)[, c("size", "mtime")], input_info)) stop("An input changed during analysis.")
if (!dir.create(out, recursive = TRUE)) stop("Cannot create protected output.")
write.csv(scores, file.path(out, "held_out_sample_similarity.csv"), row.names = FALSE)
write.csv(pairs, file.path(out, "sample_cluster_cell_counts.csv"), row.names = FALSE)
write.csv(data.frame(path = inputs, input_info), file.path(out, "input_provenance.csv"), row.names = FALSE)
file.copy(here::here("scripts", "xenium_rl_cluster1_granule_similarity.R"), file.path(out, "script_snapshot.R"))
writeLines(c("Compared raw-count sample pseudobulks from the approved RL without_ecn annotation.",
             "References use equally weighted log1p CPM sample profiles, excluding the query sample and cluster 1.",
             "Specificity subtracts the per-gene average over all other named RL groups before Spearman correlation.",
             "Known annotation groups were scored with the same held-out procedure to benchmark label separation."),
           file.path(out, "COMPLETED.txt"))
message("Completed held-out comparison for ", length(samples), " cluster-1 samples.")
