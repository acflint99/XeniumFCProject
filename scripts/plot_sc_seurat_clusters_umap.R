#!/usr/bin/env Rscript
args <- commandArgs(trailingOnly = TRUE)
usage <- 'Usage: Rscript scripts/plot_sc_seurat_clusters_umap.R [--input=RDS] [--out-dir=DIR] [--reduction=umap] [--dry-run|--overwrite]'
if ('--help' %in% args) { cat(usage, '\n'); quit(save='no') }
arg <- function(key, default) {
  x <- args[startsWith(args, paste0(key, '='))]
  if (!length(x)) return(default)
  if (length(x) != 1L || !nzchar(sub('^[^=]+=', '', x))) stop('Invalid option: ', key)
  sub('^[^=]+=', '', x)
}
if (any(!grepl('^--(input|out-dir|reduction)=.+$', args) & !args %in% c('--dry-run','--overwrite')) || all(c('--dry-run','--overwrite') %in% args)) stop(usage)
input <- arg('--input', '/data/project/zluo_lab/02_seurat_harmony_res2.5_dims50.rds')
out <- arg('--out-dir', 'outputs/xenium/sc/sc_subcluster_spearman_multimethod_20261214/umap')
reduction <- arg('--reduction', 'umap')
paths <- file.path(out, paste0('ZluoSC_Original_Seurat_Clusters_UMAP.', c('tif','pdf')))
cat('Input:', input, '\nReduction:', reduction, '\nOutputs:\n', paste(paths, collapse='\n'), '\n')
if (!file.exists(input) || isTRUE(file.info(input)$isdir) || file.info(input)$size <= 0) stop('Missing or empty input RDS')
if (any(file.exists(paths)) && !'--overwrite' %in% args) stop('Output exists; use --overwrite only after review.')
for (pkg in c('Seurat','ggplot2','Cairo','ggrepel')) if (!requireNamespace(pkg, quietly=TRUE)) stop('Missing package: ', pkg)
if (!capabilities('cairo')) stop('R lacks Cairo support')
if ('--dry-run' %in% args) { cat('Dry run passed; no RDS loaded.\n'); quit(save='no') }
options(bitmapType='cairo')
sc <- readRDS(input)
if (!inherits(sc,'Seurat')) stop('Expected Seurat object')
cat('Available reductions:', paste(Seurat::Reductions(sc), collapse=', '), '\n')
if (!reduction %in% Seurat::Reductions(sc)) stop('Saved reduction not found; no embedding will be recalculated.')
meta <- sc[[]]
if (!'seurat_clusters' %in% names(meta)) stop('Missing seurat_clusters')
xy <- Seurat::Embeddings(sc, reduction)
if (ncol(xy)<2L || anyDuplicated(rownames(xy)) || !setequal(rownames(xy), rownames(meta)) || any(!is.finite(xy[,1:2]))) stop('Invalid or incomplete embedding')
labels <- as.character(meta[rownames(xy), 'seurat_clusters'])
if (anyNA(labels) || any(!nzchar(labels))) stop('Missing cluster labels')
lev <- unique(labels)
if (all(grepl('^[0-9]+$',lev))) lev <- lev[order(as.numeric(lev))] else lev <- sort(lev)
cat('Cells:', length(labels), '\nClusters:', length(lev), '\n'); print(table(factor(labels,levels=lev)))
# Draw saved coordinates directly, bypassing Seurat's scattermore raster layer.
plot_data <- data.frame(x=xy[,1], y=xy[,2], cluster=factor(labels, levels=lev))
centers <- stats::aggregate(cbind(x,y) ~ cluster, plot_data, stats::median)
set.seed(42)
plot_data <- plot_data[sample.int(nrow(plot_data)), , drop=FALSE]
rm(sc, meta, xy); invisible(gc())
colors <- setNames(grDevices::hcl.colors(length(lev), "Dynamic"), lev)
p <- ggplot2::ggplot(plot_data, ggplot2::aes(x,y,colour=cluster)) +
  ggplot2::geom_point(size=0.35, alpha=1, shape=16, stroke=0) +
  ggplot2::scale_colour_manual(values=colors, guide="none") +
  ggrepel::geom_label_repel(data=centers, ggplot2::aes(x,y,label=cluster),
    inherit.aes=FALSE, colour="black", fill="white", size=3.5,
    label.size=0, seed=42, max.overlaps=Inf, max.time=5,
    box.padding=0.2, point.padding=0.1, min.segment.length=0) +
  ggplot2::theme_classic(base_size=14) + ggplot2::coord_fixed() +
  ggplot2::labs(title="scRNA-seq Seurat clusters", x="UMAP 1", y="UMAP 2") +
  ggplot2::theme(legend.position="none")
dir.create(out, recursive=TRUE, showWarnings=FALSE)
for (i in seq_along(paths)) {
  tmp <- tempfile(tmpdir=out, fileext=paste0('.',c('tif','pdf')[i]))
  if (i==1L) Cairo::CairoTIFF(tmp,width=12,height=10,units='in',res=600) else grDevices::cairo_pdf(tmp,width=12,height=10)
  tryCatch(print(p), finally=grDevices::dev.off())
  if (!file.exists(tmp) || file.info(tmp)$size < 1000 || !file.rename(tmp,paths[i])) stop('Failed export: ',paths[i])
}
cat('Completed UMAP exports. Original RDS unchanged.\n')
