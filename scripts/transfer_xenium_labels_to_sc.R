#!/usr/bin/env Rscript
# Reverse label transfer: Xenium is the labelled reference; single-cell is query.
# Neither input RDS is modified. Expected HPC runtime: 1-6 h (low confidence;
# depends chiefly on Xenium source size, 316k-cell query, and anchor count).

args <- commandArgs(trailingOnly = TRUE)
usage <- paste(
  "Usage: Rscript --max-ppsize=500000 scripts/transfer_xenium_labels_to_sc.R",
  "       --xenium=XENIUM_LABELLED.rds --query=SC_QUERY.rds --label-column=COLUMN --out=ANNOTATED_SC.rds",
  "       [--xenium-assay=Xenium] [--query-assay=RNA] [--dry-run]",
  "",
  "Xenium is the reference and must already contain reviewed labels in --label-column.",
  "Writes a new annotated single-cell RDS plus a protected per-label cell-count TSV.", sep = "\n"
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
xenium_path <- arg_value("--xenium")
query_path <- arg_value("--query")
label_column <- arg_value("--label-column")
out <- arg_value("--out")
xenium_assay <- arg_value("--xenium-assay", "Xenium")
query_assay <- arg_value("--query-assay", "RNA")
dry_run <- "--dry-run" %in% args
valid <- args == "--dry-run" | startsWith(args, "--xenium=") | startsWith(args, "--query=") |
  startsWith(args, "--label-column=") | startsWith(args, "--out=") |
  startsWith(args, "--xenium-assay=") | startsWith(args, "--query-assay=")
if (any(!valid) || any(vapply(list(xenium_path, query_path, label_column, out), is.null, logical(1)))) stop(usage)
summary_out <- sub("\\.[Rr][Dd][Ss]$", "_xenium_label_counts.tsv", out)
if (identical(summary_out, out)) summary_out <- paste0(out, "_xenium_label_counts.tsv")
if (any(file.exists(c(out, summary_out)))) stop("Refusing to overwrite existing output: ", paste(c(out, summary_out)[file.exists(c(out, summary_out))], collapse = "; "))
paths <- c(xenium = xenium_path, query = query_path)
cat("Xenium reference:", xenium_path, "\nSingle-cell query:", query_path,
    "\nLabel column:", label_column, "\nOutput:", out, "\n")
if (!all(file.exists(paths))) stop("Missing required input(s): ", paste(paths[!file.exists(paths)], collapse = "; "))
if (dry_run) { cat("Dry run successful: no RDS object was loaded.\n"); quit(save = "no") }

suppressPackageStartupMessages(library(Seurat))
set.seed(42L)
xenium <- readRDS(xenium_path)
query <- readRDS(query_path)
if (!inherits(xenium, "Seurat") || !inherits(query, "Seurat")) stop("Both inputs must be Seurat objects.")
if (!xenium_assay %in% Assays(xenium) || !query_assay %in% Assays(query)) stop("Requested assay is absent from an input object.")
if (!label_column %in% colnames(xenium[[]])) stop("Xenium reference lacks label column: ", label_column)
reference_labels <- trimws(as.character(xenium[[label_column, drop = TRUE]]))
if (anyNA(reference_labels) || any(!nzchar(reference_labels))) stop("Xenium label column has blank or missing labels.")
if (length(unique(reference_labels)) < 2L) stop("Xenium label column must have at least two labels.")
for (item in list(xenium = xenium, query = query)) {
  if (anyDuplicated(Cells(item))) stop("An input object has duplicate cell IDs.")
  if (!identical(rownames(item[[]]), Cells(item))) stop("An input object's metadata does not align with cell IDs.")
}
if (!all(c("counts") %in% Layers(xenium[[xenium_assay]])) || !all(c("counts") %in% Layers(query[[query_assay]]))) {
  stop("Both selected assays must contain a counts layer.")
}
features <- intersect(rownames(xenium[[xenium_assay]]), rownames(query[[query_assay]]))
if (length(features) < 500L) stop("Fewer than 500 shared genes; refusing anchor transfer.")

# The 61-GiB processed Xenium object already has normalized data, a scaled
# variable-feature matrix, and a 30-PC PCA. Recomputing ScaleData across every
# shared panel feature transiently materialized a much larger dense matrix and
# exhausted 600 GiB. Reuse that reviewed feature space instead; only the query
# PCA is rebuilt to use exactly the same transfer features.
if (!"pca" %in% Reductions(xenium)) stop("Processed Xenium reference lacks its required pca reduction.")
source_variable_features <- intersect(VariableFeatures(xenium), features)
if (length(source_variable_features) < 500L) {
  stop("Processed Xenium reference has fewer than 500 variable features shared with the query.")
}
source_layers <- Layers(xenium[[xenium_assay]])
if (!"scale.data" %in% source_layers) stop("Processed Xenium reference lacks scaled variable-feature data.")
if (!all(source_variable_features %in% rownames(GetAssayData(xenium, assay = xenium_assay, layer = "scale.data")))) {
  stop("Processed Xenium scale.data does not contain every selected variable feature.")
}
message("Reusing processed Xenium PCA and ", length(source_variable_features), " variable features; source is not renormalized or rescaled.")
if ("pca" %in% Reductions(query)) query[["pca"]] <- NULL
query <- RunPCA(query, assay = query_assay, features = source_variable_features,
                npcs = min(30L, length(source_variable_features) - 1L),
                seed.use = 42L, verbose = FALSE, reduction.name = "pca")
dims <- seq_len(min(30L, ncol(Embeddings(xenium, "pca")), ncol(Embeddings(query, "pca"))))
if (length(dims) < 2L) stop("Fewer than two usable shared-feature PCs.")
message("Finding RPCA anchors using ", length(source_variable_features), " features and ", length(dims), " PCs.")
anchors <- FindTransferAnchors(reference = xenium, query = query, normalization.method = "LogNormalize",
                               reduction = "rpca", reference.reduction = "pca",
                               features = source_variable_features, dims = dims, k.anchor = 20L, k.score = 30L,
                               approx.pca = TRUE, verbose = FALSE)
message("Transferring corrected Xenium labels to ", ncol(query), " single-cell query cells.")
predictions <- TransferData(anchorset = anchors, refdata = reference_labels, dims = dims,
                            k.weight = 50L, store.weights = FALSE, verbose = FALSE)
if (!identical(rownames(predictions), Cells(query))) predictions <- predictions[Cells(query), , drop = FALSE]
names(predictions) <- paste0("xenium_", make.names(names(predictions)))
query <- AddMetaData(query, predictions)
query@misc$xenium_to_sc_transfer <- list(
  xenium_rds = normalizePath(xenium_path), xenium_label_column = label_column,
  xenium_assay = xenium_assay, query_source_rds = normalizePath(query_path),
  query_assay = query_assay, shared_features = length(source_variable_features), dimensions = length(dims),
  k_anchor = 20L, k_score = 30L, k_weight = 50L, random_seed = 42L,
  created_at = format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")
)
predicted_column <- "xenium_predicted.id"
if (!predicted_column %in% colnames(query[[]])) stop("TransferData did not produce expected predicted labels.")
summary_table <- as.data.frame(table(predicted_label = query[[predicted_column, drop = TRUE]]), stringsAsFactors = FALSE)
names(summary_table)[[2]] <- "cell_count"
dir.create(dirname(out), recursive = TRUE, showWarnings = FALSE)
saveRDS(query, out)
write.table(summary_table, summary_out, row.names = FALSE, quote = FALSE, sep = "\t")
cat("Wrote annotated single-cell query:", out, "\nWrote label counts:", summary_out,
    "\nTransfer features:", length(source_variable_features), "\n")
