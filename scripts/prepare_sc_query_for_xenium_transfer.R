#!/usr/bin/env Rscript
# Create a panel-matched, reprocessed single-cell query for Xenium -> single-cell
# label transfer. Source RDS is read-only; output names are protected.
# Expected HPC runtime: 1-4 h for ~316k cells and ~5k genes (low confidence;
# RDS I/O, scaling, PCA, and neighbor search dominate). --dry-run is path-only.

args <- commandArgs(trailingOnly = TRUE)
usage <- paste(
  "Usage: Rscript --max-ppsize=500000 scripts/prepare_sc_query_for_xenium_transfer.R",
  "       --input=SC.rds --out=QUERY.rds [--panel=PANEL.rds] [--assay=RNA] [--dry-run]",
  "",
  "Creates a new query containing the panel counts, normalized data, 2,000 variable",
  "features, scaled panel genes, 50-PC PCA, SNN graph, and seeded UMAP.",
  "It preserves cell IDs and metadata; it does not modify the source RDS.", sep = "\n"
)
if ("--help" %in% args) { cat(usage, "\n"); quit(save = "no") }

arg_value <- function(name, default = NULL) {
  hit <- args[startsWith(args, paste0(name, "="))]
  if (length(hit) > 1L) stop("Repeated option: ", name)
  if (!length(hit)) return(default)
  value <- sub(paste0("^", name, "="), "", hit)
  if (!nzchar(value)) stop("Empty option: ", name)
  value
}
input <- arg_value("--input")
out <- arg_value("--out")
panel <- arg_value("--panel", "inputs/xenium_5k_genes.rds")
assay <- arg_value("--assay", "RNA")
dry_run <- "--dry-run" %in% args
valid <- args == "--dry-run" | startsWith(args, "--input=") |
  startsWith(args, "--out=") | startsWith(args, "--panel=") | startsWith(args, "--assay=")
if (any(!valid) || is.null(input) || is.null(out)) stop(usage)
if (file.exists(out)) stop("Refusing to overwrite existing output: ", out)
if (identical(normalizePath(input, mustWork = FALSE), normalizePath(out, mustWork = FALSE))) {
  stop("--input and --out must differ.")
}
paths <- c(input = input, panel = panel)
cat("Input:", input, "\nPanel:", panel, "\nOutput:", out, "\n")
cat("Inputs exist:", paste(names(paths), file.exists(paths), sep = "=", collapse = "; "), "\n")
if (!all(file.exists(paths))) stop("Missing required input(s).")
if (dry_run) { cat("Dry run successful: no RDS object was loaded.\n"); quit(save = "no") }

suppressPackageStartupMessages(library(Seurat))
set.seed(42L)
source_object <- readRDS(input)
if (!inherits(source_object, "Seurat")) stop("Input is not a Seurat object.")
if (!assay %in% Assays(source_object)) stop("Input lacks assay: ", assay)
if (anyDuplicated(Cells(source_object))) stop("Input has duplicate cell IDs.")
if (!identical(rownames(source_object[[]]), Cells(source_object))) stop("Input metadata does not align with cell IDs.")
layers <- Layers(source_object[[assay]])
if (!"counts" %in% layers) stop("Input assay lacks a counts layer: ", assay)
panel_genes <- unique(as.character(readRDS(panel)))
panel_genes <- panel_genes[!is.na(panel_genes) & nzchar(panel_genes)]
if (!length(panel_genes) || anyDuplicated(panel_genes)) stop("Panel must be a non-empty, unique character vector.")
shared_genes <- intersect(panel_genes, rownames(source_object[[assay]]))
if (length(shared_genes) < 50L) stop("Fewer than 50 panel genes occur in the single-cell input.")

# Rebuild from counts so old Harmony/reductions/graphs cannot be reused after
# the feature-space change. Metadata and cell IDs are retained exactly.
counts <- GetAssayData(source_object, assay = assay, layer = "counts")[shared_genes, , drop = FALSE]
metadata <- source_object[[]]
query <- CreateSeuratObject(counts = counts, assay = "RNA", meta.data = metadata,
                            min.cells = 0, min.features = 0)
if (!identical(Cells(query), Cells(source_object))) stop("Cell IDs changed while rebuilding the query.")
rm(counts, metadata, source_object)
invisible(gc(verbose = FALSE))

query <- NormalizeData(query, normalization.method = "LogNormalize", scale.factor = 10000,
                       verbose = FALSE)
query <- FindVariableFeatures(query, selection.method = "vst",
                              nfeatures = min(2000L, nrow(query)), verbose = FALSE)
query <- ScaleData(query, features = rownames(query), verbose = FALSE)
query <- RunPCA(query, features = VariableFeatures(query), npcs = min(50L, nrow(query) - 1L),
                seed.use = 42L, verbose = FALSE)
usable_dims <- seq_len(min(50L, ncol(Embeddings(query, "pca"))))
if (length(usable_dims) < 2L) stop("Panel query produced fewer than two usable PCs.")
query <- FindNeighbors(query, dims = usable_dims, verbose = FALSE)
query <- RunUMAP(query, dims = usable_dims, seed.use = 42L, verbose = FALSE)
query@misc$xenium_query_preparation <- list(
  source_rds = normalizePath(input), panel_rds = normalizePath(panel), assay = assay,
  panel_genes = length(panel_genes), shared_panel_genes = length(shared_genes),
  variable_features = length(VariableFeatures(query)), pca_dimensions = length(usable_dims),
  random_seed = 42L, created_at = format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")
)
dir.create(dirname(out), recursive = TRUE, showWarnings = FALSE)
saveRDS(query, out)
cat("Wrote panel-matched single-cell query:", out, "\nCells:", ncol(query),
    "\nShared panel genes:", length(shared_genes), "\n")
