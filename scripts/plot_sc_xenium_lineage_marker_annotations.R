#!/usr/bin/env Rscript
# UMAP, DotPlot, and top-five-marker heatmap for marker-informed lineage labels.
# The annotated RDS is read-only; this script writes only plot artifacts.

args <- commandArgs(trailingOnly = TRUE)
usage <- "Usage: Rscript --max-ppsize=500000 scripts/plot_sc_xenium_lineage_marker_annotations.R --lineage=NAME --resolution=NUMBER [--dry-run] [--overwrite]"
if ("--help" %in% args) { cat(usage, "\n"); quit(save="no") }
arg <- function(name) { x <- args[startsWith(args, paste0(name,"="))]; if (length(x) != 1L) stop(usage); sub(paste0("^",name,"="),"",x) }
lineage <- toupper(arg("--lineage")); resolution_text <- arg("--resolution"); resolution <- suppressWarnings(as.numeric(resolution_text))
valid <- args == "--dry-run" | args == "--overwrite" | startsWith(args,"--lineage=") | startsWith(args,"--resolution=")
if (any(!valid) || !is.finite(resolution)) stop(usage)
dry_run <- "--dry-run" %in% args
overwrite <- "--overwrite" %in% args

suppressPackageStartupMessages(library(here))
source(here("scripts", "R", "config.R")); source(here("scripts", "R", "sc_xenium_lineage_contracts.R"))
contract <- sc_xenium_lineage_contract(lineage); config <- load_pipeline_config(); key <- tolower(lineage)
root <- here("outputs", "references", "zluo_fetal_sc", "lineage_refinement", key)
input <- file.path(root, "rds", paste0("02_xenium5k_xenium_", key, "_subclusters_cluster_consensus_res", resolution_text, "_marker_annotated.rds"))
out_dir <- file.path(root, paste0("cluster_consensus_res", resolution_text), "marker_annotation")
stem <- paste0("ZluoSC_", lineage, "_MarkerAnnotation_Res", resolution_text)
outputs <- file.path(out_dir, c(
  paste0(stem, "_UMAP.tif"), paste0(stem, "_UMAP.pdf"),
  paste0(stem, "_DotPlot.tif"), paste0(stem, "_DotPlot.pdf"),
  paste0(stem, "_Heatmap.tif"), paste0(stem, "_Heatmap.pdf"),
  paste0(stem, "_Top5Markers.csv"), paste0(stem, "_plot_manifest.csv"),
  paste0(stem, "_CanonicalMarkers_DotPlot.tif"),
  paste0(stem, "_CanonicalMarkers_DotPlot.pdf"),
  paste0(stem, "_CanonicalMarkers_availability.csv"),
  paste0(stem, "_CompactCanonicalMarkers_DotPlot.tif"),
  paste0(stem, "_CompactCanonicalMarkers_DotPlot.pdf"),
  paste0(stem, "_CompactCanonicalMarkers_availability.csv")
))
cat("Lineage:", lineage, "\nResolution:", resolution_text, "\nInput:", input, "\nPlot directory:", out_dir, "\n")
if (!file.exists(input)) stop("Marker-annotated RDS is missing: ", input)
if (any(file.exists(outputs)) && !overwrite) stop("Refusing to overwrite existing plot output(s): ", paste(outputs[file.exists(outputs)], collapse=", "))
if (dry_run) { cat("Dry run successful: input exists; no RDS was loaded.", if (overwrite) " Existing plot files would be replaced." else "", "\n", sep=""); quit(save="no") }

suppressPackageStartupMessages({ library(Seurat); library(Cairo); library(dplyr); library(ggplot2) })
source(here("scripts", "color_palette.R"))
source(here("scripts", "R", "subcluster_review_markers.R"))
object <- readRDS(input)
if (!inherits(object,"Seurat") || !"RNA" %in% Assays(object) || anyDuplicated(Cells(object)) || !identical(rownames(object[[]]),Cells(object))) stop("Input must be an aligned RNA Seurat object.")
if (!"umap_harmony" %in% Reductions(object)) stop("Input lacks Harmony UMAP.")
prefix <- paste0("xenium_", key, "_"); annotation_column <- paste0(prefix,"cluster_marker_annotation")
if (!annotation_column %in% colnames(object[[]])) stop("Input lacks marker annotation column: ", annotation_column)
labels <- trimws(as.character(object[[annotation_column,drop=TRUE]]))
if (anyNA(labels) || any(!nzchar(labels)) || length(unique(labels)) < 2L) stop("Marker annotations are invalid.")
base_labels <- sub("[*]$", "", unique(labels))
# Marker-only labels share the established color/order of their nearest
# subcluster family. Erythroid has no corresponding Xenium subcluster and is
# deliberately retained as a distinct, dark-red quality-control label.
palette_alias <- c("Immature GCs"="Maturing GCPs", "GABAergic Interneurons"="GABA Interneurons")
color_key <- unname(palette_alias[base_labels]); color_key[is.na(color_key)] <- base_labels[is.na(color_key)]
order_key <- match(color_key, master_subcluster_order)
order_key[base_labels == "Erythroid"] <- match("Immune", master_subcluster_order) + .5
order_key[base_labels == "Brainstem"] <- match("eCN", master_subcluster_order) + .5
order_key[is.na(order_key)] <- length(master_subcluster_order) + seq_len(sum(is.na(order_key)))
starred <- endsWith(unique(labels), "*")
label_levels <- unique(labels)[order(order_key, starred, base_labels, unique(labels))]
base_labels <- sub("[*]$", "", label_levels)
color_key <- unname(palette_alias[base_labels]); color_key[is.na(color_key)] <- base_labels[is.na(color_key)]
fallback <- grDevices::hcl.colors(length(label_levels), "Dynamic")
colors <- vapply(seq_along(label_levels), function(i) {
  if (base_labels[[i]] == "Erythroid") return("#B22222")
  if (base_labels[[i]] == "Brainstem") return("#6A3D9A")
  key <- color_key[[i]]
  if (key %in% names(subcluster_palette)) subcluster_palette[[key]] else fallback[[i]]
}, character(1))
names(colors) <- label_levels
object[[annotation_column]] <- factor(labels, levels=label_levels); DefaultAssay(object) <- "RNA"
dir.create(out_dir, recursive=TRUE, showWarnings=FALSE)
stage_dir <- file.path(out_dir, paste0(".marker_annotation_plot_staging_", Sys.getpid()))
if (dir.exists(stage_dir)) stop("Unexpected pre-existing staging directory: ", stage_dir)
dir.create(stage_dir, recursive=FALSE, showWarnings=FALSE)
stage_outputs <- file.path(stage_dir, basename(outputs))
on.exit(if (dir.exists(stage_dir)) unlink(stage_dir, recursive=TRUE, force=TRUE), add=TRUE)
save_plot <- function(p, tif, pdf, width, height) { Cairo::CairoTIFF(tif,width=width,height=height,units="in",res=600); tryCatch(print(p),finally=grDevices::dev.off()); ggsave(pdf,p,width=width,height=height,device=grDevices::cairo_pdf,limitsize=FALSE) }
p_umap <- DimPlot(object,reduction="umap_harmony",group.by=annotation_column,cols=colors,raster=TRUE,pt.size=.65,alpha=1)+ggtitle(paste0("Single-cell ",lineage,": marker-informed subcluster labels, resolution ",resolution_text))+theme_classic(base_size=12)+theme(plot.title=element_text(hjust=.5,face="bold"))
save_plot(p_umap,stage_outputs[[1]],stage_outputs[[2]],12,10)

set.seed(as.integer(config$runtime$random_seed))
marker_object <- subset(object,downsample=500)
marker_object[[annotation_column]] <- factor(as.character(marker_object[[annotation_column,drop=TRUE]]),levels=label_levels)
Idents(marker_object) <- annotation_column
# Use the project’s full Xenium subcluster-review panels, not the compact
# broad-lineage panels. These are the marker definitions used to review the
# original VZ/RL Xenium subclusters.
canonical_sets <- if (contract$region == "VZ") {
  vz_focused_review_markers
} else {
  rl_focused_review_markers
}
if ("Erythroid" %in% base_labels) canonical_sets$Erythroid <- c("GYPA", "HBG1", "HBZ", "SLC4A1")
if ("Brainstem" %in% base_labels) canonical_sets$Brainstem <- c("HOXB4", "PRDM6", "MAB21L2", "SOX8", "CNTN2", "HEY1")
if (!length(canonical_sets)) stop("No canonical marker panels apply to the observed annotations.")
canonical_requested <- unlist(canonical_sets, use.names=FALSE)
canonical_availability <- data.frame(
  lineage=lineage, resolution=resolution,
  marker_group=rep(names(canonical_sets), lengths(canonical_sets)),
  gene=canonical_requested,
  available=canonical_requested %in% rownames(marker_object[["RNA"]]),
  stringsAsFactors=FALSE
)
write.csv(canonical_availability, stage_outputs[[11]], row.names=FALSE)
canonical_sets <- lapply(canonical_sets, intersect, y=rownames(marker_object[["RNA"]]))
canonical_sets <- canonical_sets[lengths(canonical_sets) > 0L]
if (!length(canonical_sets)) stop("No canonical marker genes are present in the RNA assay.")
canonical_object <- marker_object
canonical_object[[annotation_column]] <- factor(as.character(canonical_object[[annotation_column,drop=TRUE]]),levels=rev(label_levels))
Idents(canonical_object) <- annotation_column
save_canonical_dotplot <- function(sets, title, tif, pdf) {
  p <- workflow_dotplot(canonical_object,features=sets,assay="RNA",cols=c("lightgrey","red"),dot.scale=6,cluster.idents=FALSE) +
    RotatedAxis() + ggtitle(title) +
    facet_grid(cols=vars(feature.groups),scales="free_x",space="free_x",labeller=labeller(feature.groups=label_wrap_gen(width=14))) +
    theme(strip.text.x=element_text(angle=0, size=9),
          axis.text.y=element_text(size=12),
          axis.text.x=element_text(size=11, angle=45, hjust=1)) +
    scale_y_discrete(limits=rev(label_levels), drop=FALSE)
  dimensions <- workflow_dotplot_dimensions(p, minimum_width=12, feature_spacing=.34)
  dimensions[["height"]] <- max(8, 5 + .45 * length(label_levels))
  grob <- workflow_dotplot_grob(p)
  Cairo::CairoTIFF(tif,width=dimensions[["width"]],height=dimensions[["height"]],units="in",res=600)
  tryCatch(grid::grid.draw(grob),finally=grDevices::dev.off())
  ggsave(pdf,grob,width=dimensions[["width"]],height=dimensions[["height"]],device=grDevices::cairo_pdf,limitsize=FALSE)
}
save_canonical_dotplot(canonical_sets,paste0("Xenium subcluster-review markers: ",lineage),stage_outputs[[9]],stage_outputs[[10]])

# Restore the compact Xenium palette panel as a separate plot.
canonical_alias <- c("Immature GCs"="Differentiating GCs", "Migrating GCs"="Migrating GCs", "GABAergic Interneurons"="GABA Progenitors", "Immune"="Microglia")
canonical_identities <- unname(canonical_alias[base_labels])
canonical_identities[is.na(canonical_identities)] <- base_labels[is.na(canonical_identities)]
if (contract$region == "VZ") {
  compact_sets <- active_vz_dotplot_markers(unique(canonical_identities))
} else {
  compact_ids <- intersect(unique(canonical_identities), rl_subcluster_order)
  compact_sets <- if (length(compact_ids)) rl_merged_marker_panel(compact_ids) else list()
}
if ("Immune" %in% base_labels) compact_sets$Immune <- c("P2RY12", "TREM2", "C1QA")
if ("Erythroid" %in% base_labels) compact_sets$Erythroid <- c("GYPA", "HBG1", "HBZ", "SLC4A1")
if ("Brainstem" %in% base_labels) compact_sets$Brainstem <- c("HOXB4", "PRDM6", "MAB21L2", "SOX8", "CNTN2", "HEY1")
if (!length(compact_sets)) stop("No compact marker panels apply to the observed annotations.")
compact_requested <- unlist(compact_sets,use.names=FALSE)
write.csv(data.frame(lineage=lineage,resolution=resolution,marker_group=rep(names(compact_sets),lengths(compact_sets)),gene=compact_requested,available=compact_requested %in% rownames(marker_object[["RNA"]]),stringsAsFactors=FALSE),stage_outputs[[14]],row.names=FALSE)
compact_sets <- lapply(compact_sets,intersect,y=rownames(marker_object[["RNA"]]))
compact_sets <- compact_sets[lengths(compact_sets)>0L]
if (!length(compact_sets)) stop("No compact marker genes are present in the RNA assay.")
save_canonical_dotplot(compact_sets,paste0("Xenium compact canonical markers: ",lineage),stage_outputs[[12]],stage_outputs[[13]])

markers <- FindAllMarkers(marker_object,only.pos=TRUE,min.pct=.25,logfc.threshold=.25,max.cells.per.ident=500,random.seed=as.integer(config$runtime$random_seed),verbose=FALSE)
if (!nrow(markers)) stop("No positive markers found for marker-based heatmap.")
top <- markers |> group_by(cluster) |> slice_max(n=5,order_by=avg_log2FC,with_ties=FALSE) |> ungroup()
top_summary <- data.frame(label=label_levels,stringsAsFactors=FALSE) |> left_join(top |> group_by(cluster) |> summarise(markers=paste(gene,collapse="; "),markers_selected=n(),.groups="drop") |> rename(label=cluster),by="label")
top_summary$markers_selected[is.na(top_summary$markers_selected)] <- 0L; top_summary$markers[is.na(top_summary$markers)] <- ""
write.csv(top_summary,stage_outputs[[7]],row.names=FALSE)
feature_groups <- split(as.character(top$gene), as.character(top$cluster)); feature_groups <- feature_groups[label_levels[label_levels %in% names(feature_groups)]]
dot_features <- unique(unlist(feature_groups, use.names=FALSE))
if (!length(dot_features)) stop("No marker features are available for DotPlot.")
# Seurat's DotPlot cannot receive duplicated feature names. A gene shared by
# several top-five lists is shown once, while the CSV/heatmap retain each
# label's complete top-five list.
# DotPlot renders factor levels bottom-to-top; reverse only this display axis
# so the first label in the shared subcluster order appears at the top.
dot_object <- marker_object
dot_object[[annotation_column]] <- factor(as.character(dot_object[[annotation_column,drop=TRUE]]),levels=rev(label_levels))
Idents(dot_object) <- annotation_column
p_dot <- DotPlot(dot_object,features=dot_features,assay="RNA",cols=c("lightgrey","red"),dot.scale=6,cluster.idents=FALSE)+RotatedAxis()+ggtitle(paste0("Top five markers per ",lineage," marker-informed label"))
dot_width <- max(12, 3 + .34 * length(dot_features)); dot_height <- max(8, 3 + .32 * length(label_levels))
save_plot(p_dot,stage_outputs[[3]],stage_outputs[[4]],dot_width,dot_height)

genes <- unique(as.character(top$gene)); heatmap_object <- ScaleData(marker_object,features=genes,verbose=FALSE)
set.seed(as.integer(config$runtime$random_seed)); heatmap_object <- subset(heatmap_object,downsample=100)
heatmap_object[[annotation_column]] <- factor(as.character(heatmap_object[[annotation_column,drop=TRUE]]),levels=label_levels)
Idents(heatmap_object) <- annotation_column
present <- label_levels[label_levels %in% as.character(heatmap_object[[annotation_column,drop=TRUE]])]
ordered_genes <- unlist(lapply(present,function(label) as.character(top$gene[as.character(top$cluster)==label])),use.names=FALSE)
p_heatmap <- DoHeatmap(heatmap_object,features=ordered_genes,group.by=annotation_column,group.colors=unname(colors[present]),size=3.5,angle=45,draw.lines=TRUE,raster=FALSE)+scale_fill_viridis_c(option="viridis",name="Z-Score",na.value="white")+guides(color="none")+theme(axis.text.y=element_text(size=6,face="italic"),plot.title=element_text(hjust=.5,face="bold"))+ggtitle(paste0("Top 5 markers per ",lineage," marker-informed label"))
save_plot(p_heatmap,stage_outputs[[5]],stage_outputs[[6]],max(16,2+.8*length(present)),12)
write.csv(data.frame(filename=basename(outputs),lineage=lineage,resolution=resolution,input_rds=normalizePath(input),stringsAsFactors=FALSE),stage_outputs[[8]],row.names=FALSE)
if (any(file.exists(outputs))) unlink(outputs[file.exists(outputs)], force=TRUE)
if (!all(file.rename(stage_outputs, outputs))) stop("Unable to publish the complete marker-annotation plot set.")
cat("Wrote marker-informed plots to: ",out_dir,"\n",sep="")
