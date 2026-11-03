#!/usr/bin/env Rscript
# Lightweight synthetic checks; no project RDS or biological analysis is loaded.
suppressPackageStartupMessages(library(here))
here::i_am("scripts/test_rl_resolution_efficiency.R")
source(here("scripts", "R", "rl_resolution_efficiency.R"))
expect_error <- function(expr) stopifnot(inherits(tryCatch(force(expr), error = identity), "error"))
stopifnot(identical(rl_comparison_marker_workers("1", "1"), 1L))
stopifnot(identical(rl_comparison_marker_workers("2", "2"), 2L))
expect_error(rl_comparison_marker_workers("0", "2"))
expect_error(rl_comparison_marker_workers("3", "2"))
if (!requireNamespace("Seurat", quietly = TRUE)) stop("Seurat is required for the slimming check.")
set.seed(42)
counts <- matrix(rpois(40 * 120, 1), 40, 120,
  dimnames = list(paste0("gene", 1:40), paste0("cell", 1:120)))
obj <- SeuratObject::CreateSeuratObject(Matrix::Matrix(counts, sparse = TRUE), assay = "Xenium")
obj <- Seurat::NormalizeData(obj, verbose = FALSE)
obj$cluster <- rep(as.character(0:2), each = 40)
coords <- matrix(rnorm(240), 120, 2, dimnames = list(colnames(obj), paste0("UMAP_", 1:2)))
obj[["umap_clean"]] <- SeuratObject::CreateDimReducObject(coords, key = "UMAP_", assay = "Xenium")
obj <- Seurat::FindNeighbors(obj, reduction = "umap_clean", dims = 1:2, k.param = 10, verbose = FALSE)
slim <- rl_comparison_slim(obj)
stopifnot(identical(colnames(obj), colnames(slim)), identical(obj[[]], slim[[]]),
  identical(SeuratObject::Embeddings(obj[["umap_clean"]]), SeuratObject::Embeddings(slim[["umap_clean"]])),
  identical(SeuratObject::LayerData(obj, assay = "Xenium", layer = "counts"),
            SeuratObject::LayerData(slim, assay = "Xenium", layer = "counts")),
  identical(SeuratObject::LayerData(obj, assay = "Xenium", layer = "data"),
            SeuratObject::LayerData(slim, assay = "Xenium", layer = "data")),
  length(slim@graphs) == 0, identical(names(slim@reductions), "umap_clean"))
cat("RL marker-worker validation and slimming preservation passed.\n")
