#!/usr/bin/env Rscript
# Raw marker co-detection in VZ cluster 20, with UBC and glial controls.
# Expected 3-10 minutes on Cheaha, chiefly for reading the December merge.
args <- commandArgs(trailingOnly = TRUE)
out_arg <- grep("^--out=.+$", args, value = TRUE)
if (length(out_arg) != 1L || any(!args %in% c(out_arg, "--dry-run"))) {
  stop("Supply --out=NEW_PROJECT_RELATIVE_DIRECTORY and optionally --dry-run.")
}
here::i_am("scripts/xenium_vz20_ubc_glial_coexpression.R")
source(here::here("scripts", "R", "config.R"))
config <- load_pipeline_config()
samples <- load_sample_manifest(config)$sample_id
query <- here::here(config$project$outputs_dir, "xenium", "vz_rl", "nonspatial",
                   "03_merged", "rds", "Xenium_VZRL_merged.rds")
vz_root <- here::here(config$project$outputs_dir, "xenium", "vz", "06_subclusters", "tables")
annotation <- file.path(vz_root, "Xenium_VZ_subcluster_labels.csv")
vz_counts <- file.path(vz_root, "Xenium_VZ_Subcluster_QC_Summary.csv")
out <- here::here(sub("^--out=", "", out_arg))
inputs <- c(query, annotation, vz_counts)
if (any(!file.exists(inputs))) stop("Missing input: ", paste(inputs[!file.exists(inputs)], collapse = "; "))
if (file.exists(out)) stop("Output already exists: ", out)
message("Query: ", query, "\nOutput: ", out)
if ("--dry-run" %in% args) {
  message("DRY-RUN PASS | paths only; no expression object loaded.")
  quit(save = "no")
}

suppressPackageStartupMessages(library(SeuratObject))
input_info <- file.info(inputs)[, c("size", "mtime")]
labels <- read.csv(annotation, stringsAsFactors = FALSE)
cluster20 <- labels[labels$cluster_id == 20, "VZ_subcluster"]
if (!identical(cluster20, "Immature UBCs")) stop("VZ cluster 20 is not uniquely annotated Immature UBCs.")
branch_counts <- read.csv(vz_counts, stringsAsFactors = FALSE)
expected <- branch_counts$cell_count[branch_counts$VZ_subcluster == cluster20]
message("Loading merged Xenium object.")
obj <- readRDS(query)
md <- obj[[]]
required <- c("orig.ident", "regional_assignment", "comb_subcluster", "VZ_subcluster")
if (!all(required %in% names(md)) || anyDuplicated(rownames(md)) ||
    !identical(rownames(md), colnames(obj)) || !setequal(md$orig.ident, samples)) {
  stop("Invalid merge metadata, cell alignment or sample coverage.")
}
if (anyNA(md$regional_assignment) || anyNA(md$comb_subcluster)) stop("Missing branch or fine labels.")
vz_immature <- md$regional_assignment == "VZ" & md$comb_subcluster == cluster20
if (length(expected) != 1L || is.na(expected) || sum(vz_immature) != expected ||
    !all(md$VZ_subcluster[vz_immature] == cluster20)) stop("VZ cluster 20 disagrees with its upstream count or label.")
group <- rep(NA_character_, nrow(md))
group[vz_immature] <- "VZ cluster 20"
group[md$regional_assignment == "Residual" & md$comb_subcluster == cluster20] <- "Residual immature UBCs"
rl_controls <- md$regional_assignment == "RL" & md$comb_subcluster %in% c("Immature UBCs 1", "Immature UBCs 2")
group[rl_controls] <- paste("RL", md$comb_subcluster[rl_controls])
glial_controls <- md$regional_assignment == "VZ" & md$comb_subcluster %in%
  c("Astroglia", "Bergmann Glia", "Radial Glia")
group[glial_controls] <- paste("VZ", md$comb_subcluster[glial_controls])
selected <- which(!is.na(group))
if (length(unique(group[selected])) != 7L) stop("A UBC or glial control group is missing.")
cells <- data.frame(cell_id = rownames(md)[selected], sample = md$orig.ident[selected],
                    group = group[selected], stringsAsFactors = FALSE)

ubc <- c("EOMES", "OTX2", "RSPO3")
glial <- c("SLC1A3", "SOX9", "TNC", "SLC1A2", "AQP4", "FABP7")
genes <- c(ubc, glial, "PAX6", "ZIC2", "GRIA2", "TRPC3", "CBLN1")
assay <- obj[["Xenium"]]
available <- intersect(genes, rownames(assay))
if (!all(c(ubc, glial) %in% available)) stop("Missing required markers: ", paste(setdiff(c(ubc, glial), available), collapse = ", "))
layers <- SeuratObject::Layers(assay, search = "^counts($|\\.)")
if (!length(layers)) stop("Missing Xenium raw count layers.")
marker_counts <- matrix(NA_real_, nrow(cells), length(available), dimnames = list(NULL, available))
total_umis <- rep(NA_real_, nrow(cells))
for (layer in layers) {
  ids <- intersect(SeuratObject::Cells(assay, layer = layer), cells$cell_id)
  if (!length(ids)) next
  loc <- match(ids, cells$cell_id)
  if (any(!is.na(total_umis[loc]))) stop("Cell occurs in more than one count layer.")
  counts <- SeuratObject::LayerData(assay, layer = layer, cells = ids)
  if (!identical(colnames(counts), ids) || !all(available %in% rownames(counts))) {
    stop("Raw counts do not align with selected cells or genes in ", layer)
  }
  total_umis[loc] <- Matrix::colSums(counts)
  marker_counts[loc, ] <- t(as.matrix(counts[available, , drop = FALSE]))
}
if (anyNA(marker_counts) || any(!is.finite(total_umis) | total_umis < 1) ||
    any(!is.finite(marker_counts) | marker_counts < 0 | marker_counts != floor(marker_counts))) {
  stop("Missing or invalid raw counts in selected cells.")
}
cells$total_umis <- total_umis
cells$depth_bin <- floor(log2(total_umis))
rm(obj, assay, md, counts)
gc()

summarize_detection <- function(cells, u, g, rule) {
  strata <- interaction(cells$group, cells$sample, cells$depth_bin, drop = TRUE)
  totals <- rowsum(cbind(n = 1L, ubc = u, glial = g, both = u & g,
                         ubc_only = u & !g, glial_only = g & !u, neither = !u & !g), strata)
  first <- match(rownames(totals), as.character(strata))
  data.frame(rule = rule, cells[first, c("group", "sample", "depth_bin")], totals,
             expected_both = totals[, "ubc"] * totals[, "glial"] / totals[, "n"],
             row.names = NULL)
}

primary <- rowSums(marker_counts[, ubc, drop = FALSE] > 0)
glia <- rowSums(marker_counts[, glial, drop = FALSE] > 0)
strict_ubc <- rowSums(marker_counts[, ubc, drop = FALSE] >= 2)
strict_glia <- rowSums(marker_counts[, glial, drop = FALSE] >= 2)
rules <- rbind(
  summarize_detection(cells, primary >= 1, glia >= 1, "one_gene_each"),
  summarize_detection(cells, primary >= 2, glia >= 2, "two_genes_each"),
  summarize_detection(cells, strict_ubc >= 2, strict_glia >= 2, "two_genes_each_two_umis"),
  summarize_detection(cells, marker_counts[, "EOMES"] > 0, glia >= 2, "EOMES_and_two_glial_genes"),
  summarize_detection(cells, marker_counts[, "EOMES"] > 0 & marker_counts[, "OTX2"] > 0,
                      glia >= 2, "EOMES_OTX2_and_two_glial_genes")
)
pairs <- do.call(rbind, lapply(ubc, function(u) {
  do.call(rbind, lapply(glial, function(g) {
    summarize_detection(cells, marker_counts[, u] > 0, marker_counts[, g] > 0, paste(u, g, sep = "+"))
  }))
}))
gene_detection <- do.call(rbind, lapply(available, function(g) {
  observed <- marker_counts[, g]
  tab <- aggregate(cbind(cells = 1L, detected = observed > 0, umi = observed),
                   cells[c("group", "sample")], sum)
  data.frame(gene = g, tab)
}))
if (!identical(file.info(inputs)[, c("size", "mtime")], input_info)) stop("An input changed during analysis.")
if (!dir.create(out, recursive = TRUE)) stop("Cannot create protected output.")
write.csv(cbind(cells, marker_counts), file.path(out, "cell_marker_counts.csv"), row.names = FALSE)
write.csv(rules, file.path(out, "marker_detection_by_sample_depth.csv"), row.names = FALSE)
write.csv(pairs, file.path(out, "marker_pair_detection_by_sample_depth.csv"), row.names = FALSE)
write.csv(gene_detection, file.path(out, "gene_detection_by_sample.csv"), row.names = FALSE)
write.csv(data.frame(path = inputs, input_info), file.path(out, "input_provenance.csv"), row.names = FALSE)
file.copy(here::here("scripts", "xenium_vz20_ubc_glial_coexpression.R"), file.path(out, "script_snapshot.R"))
writeLines(c("VZ cluster 20 and branch-specific UBC and glial controls.",
             "Raw detected markers in the same segmented cell. The stricter rule requires two markers per family, each with at least two UMIs.",
             "Expected overlap assumes independence within comparison group, biological sample and log2 library-size bin.",
             "Co-detection in a segmented cell does not distinguish genuine coexpression from segmentation overlap or ambient transcript."),
           file.path(out, "COMPLETED.txt"))
message("Completed marker co-detection for ", sum(vz_immature), " VZ cluster 20 cells.")
