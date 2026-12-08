#!/usr/bin/env Rscript
# UMAP, regional-marker DotPlot, and balanced top-five-marker heatmap for an
# approved lineage cluster consensus. Inputs are never modified.

args <- commandArgs(trailingOnly = TRUE)
usage <- "Usage: Rscript --max-ppsize=500000 scripts/plot_sc_xenium_lineage_cluster_consensus.R --lineage=NAME --resolution=NUMBER [--dry-run]"
if ("--help" %in% args) { cat(usage, "\n"); quit(save="no") }
arg <- function(name) { x <- args[startsWith(args, paste0(name,"="))]; if (length(x) != 1L) stop(usage); sub(paste0("^",name,"="),"",x) }
lineage <- toupper(arg("--lineage")); resolution_text <- arg("--resolution"); resolution <- suppressWarnings(as.numeric(resolution_text))
valid <- args == "--dry-run" | startsWith(args,"--lineage=") | startsWith(args,"--resolution=")
if (any(!valid) || !is.finite(resolution)) stop(usage)
dry_run <- "--dry-run" %in% args
suppressPackageStartupMessages(library(here))
source(here("scripts", "R", "config.R")); source(here("scripts", "R", "sc_xenium_lineage_contracts.R"))
contract <- sc_xenium_lineage_contract(lineage); config <- load_pipeline_config(); key <- tolower(lineage)
root <- here("outputs", "references", "zluo_fetal_sc", "lineage_refinement", key)
input <- file.path(root, "rds", paste0("02_xenium5k_xenium_", key, "_subclusters_cluster_consensus_res", resolution_text, ".rds"))
out_dir <- file.path(root, paste0("cluster_consensus_res", resolution_text)); stem <- paste0("ZluoSC_", lineage, "_XeniumConsensus_Res", resolution_text)
outputs <- file.path(out_dir, c(paste0(stem,"_UMAP.tif"),paste0(stem,"_UMAP.pdf"),paste0(stem,"_DotPlot.tif"),paste0(stem,"_DotPlot.pdf"),paste0(stem,"_Heatmap.tif"),paste0(stem,"_Heatmap.pdf"),paste0(stem,"_Heatmap_marker_summary.csv"),paste0(stem,"_Marker_availability.csv"),paste0(stem,"_plot_manifest.csv")))
cat("Lineage:", lineage, "\nResolution:", resolution_text, "\nInput:", input, "\nPlot directory:", out_dir, "\n")
if (!file.exists(input)) stop("Lineage consensus RDS is missing: ", input)
if (any(file.exists(outputs))) stop("Refusing to overwrite existing plot output(s): ", paste(outputs[file.exists(outputs)], collapse=", "))
if (dry_run) { cat("Dry run successful: input exists; no RDS was loaded.\n"); quit(save="no") }
suppressPackageStartupMessages({ library(Seurat); library(Cairo); library(dplyr); library(ggplot2) })
source(here("scripts", "color_palette.R"))
object <- readRDS(input)
if (!inherits(object,"Seurat") || !"RNA" %in% Assays(object) || anyDuplicated(Cells(object)) || !identical(rownames(object[[]]),Cells(object))) stop("Input must be an aligned RNA Seurat object.")
if (!"umap_harmony" %in% Reductions(object)) stop("Input lacks Harmony UMAP.")
prefix <- paste0("xenium_", key, "_"); weighted_column <- paste0(prefix,"cluster_weighted")
provenance <- object@misc[[paste0(prefix,"cluster_consensus")]]
if (!weighted_column %in% colnames(object[[]]) || !is.list(provenance) || !identical(as.numeric(provenance$selected_resolution), resolution)) stop("Input lacks matching lineage consensus metadata.")
labels <- trimws(as.character(object[[weighted_column, drop=TRUE]])); if (anyNA(labels) || any(!nzchar(labels)) || length(unique(labels)) < 2L) stop("Consensus labels are invalid.")
palette <- subcluster_palette; palette["Unknown"] <- "#808080"; label_levels <- c(intersect(master_subcluster_order, unique(labels)), setdiff(sort(unique(labels)), master_subcluster_order))
if (length(missing <- setdiff(label_levels,names(palette)))) stop("Consensus labels lack palette colors: ",paste(missing,collapse=", "))
colors <- unname(palette[label_levels]); names(colors) <- label_levels; object[[weighted_column]] <- factor(labels, levels=label_levels); DefaultAssay(object) <- "RNA"
dir.create(out_dir, recursive=TRUE, showWarnings=FALSE)
save_plot <- function(p, tif, pdf, width, height) { Cairo::CairoTIFF(tif,width=width,height=height,units="in",res=600); tryCatch(print(p),finally=grDevices::dev.off()); ggsave(pdf,p,width=width,height=height,device=grDevices::cairo_pdf,limitsize=FALSE) }
p_umap <- DimPlot(object,reduction="umap_harmony",group.by=weighted_column,cols=colors,raster=TRUE,pt.size=.65,alpha=1)+ggtitle(paste0("Single-cell ",lineage,": Xenium cluster consensus, resolution ",resolution_text))+theme_classic(base_size=12)+theme(plot.title=element_text(hjust=.5,face="bold"))
save_plot(p_umap,outputs[[1]],outputs[[2]],12,10)
marker_sets <- if (contract$region == "VZ") active_vz_dotplot_markers(setdiff(label_levels,"Unknown")) else rl_merged_marker_panel(setdiff(label_levels,"Unknown"))
if (!length(marker_sets)) stop("No registered marker panel applies to observed consensus labels.")
requested <- unlist(marker_sets,use.names=FALSE); availability <- data.frame(lineage=lineage,resolution=resolution,marker_group=rep(names(marker_sets),lengths(marker_sets)),gene=requested,available=requested %in% rownames(object[["RNA"]]),stringsAsFactors=FALSE); write.csv(availability,outputs[[8]],row.names=FALSE)
marker_sets <- lapply(marker_sets,intersect,y=rownames(object[["RNA"]])); marker_sets <- marker_sets[lengths(marker_sets)>0L]; if (!length(marker_sets)) stop("No marker genes are present in RNA assay.")
Idents(object) <- factor(labels,levels=rev(label_levels)); p_dot <- workflow_dotplot(object,features=marker_sets,assay="RNA",cols=c("lightgrey","red"),dot.scale=6,cluster.idents=FALSE)+RotatedAxis()+ggtitle(paste0("Single-cell ",lineage," consensus markers"))
dimensions <- workflow_dotplot_dimensions(p_dot); grob <- workflow_dotplot_grob(p_dot); Cairo::CairoTIFF(outputs[[3]],width=dimensions[["width"]],height=dimensions[["height"]],units="in",res=600); tryCatch(grid::grid.draw(grob),finally=grDevices::dev.off()); ggsave(outputs[[4]],grob,width=dimensions[["width"]],height=dimensions[["height"]],device=grDevices::cairo_pdf,limitsize=FALSE)
set.seed(as.integer(config$runtime$random_seed)); marker_object <- subset(object,downsample=500); marker_object[[weighted_column]] <- factor(as.character(marker_object[[weighted_column,drop=TRUE]]),levels=label_levels); Idents(marker_object) <- weighted_column
markers <- FindAllMarkers(marker_object,only.pos=TRUE,min.pct=.25,logfc.threshold=.25,max.cells.per.ident=500,random.seed=as.integer(config$runtime$random_seed),verbose=FALSE); if (!nrow(markers)) stop("No positive markers found for heatmap.")
top <- markers |> group_by(cluster) |> slice_max(n=5,order_by=avg_log2FC,with_ties=FALSE) |> ungroup(); marker_summary <- data.frame(label=label_levels,stringsAsFactors=FALSE) |> left_join(top |> group_by(cluster) |> summarise(markers=paste(gene,collapse="; "),markers_selected=n(),.groups="drop") |> rename(label=cluster),by="label"); marker_summary$markers_selected[is.na(marker_summary$markers_selected)] <- 0L; marker_summary$markers[is.na(marker_summary$markers)] <- ""; write.csv(marker_summary,outputs[[7]],row.names=FALSE)
genes <- unique(as.character(top$gene)); heatmap_object <- ScaleData(marker_object,features=genes,verbose=FALSE); set.seed(as.integer(config$runtime$random_seed)); heatmap_object <- subset(heatmap_object,downsample=100); heatmap_object[[weighted_column]] <- factor(as.character(heatmap_object[[weighted_column,drop=TRUE]]),levels=label_levels); Idents(heatmap_object) <- weighted_column; present <- label_levels[label_levels %in% as.character(heatmap_object[[weighted_column,drop=TRUE]])]; ordered_genes <- unlist(lapply(present,function(label) as.character(top$gene[as.character(top$cluster)==label])),use.names=FALSE)
p_heatmap <- DoHeatmap(heatmap_object,features=ordered_genes,group.by=weighted_column,group.colors=unname(colors[present]),size=3.5,angle=45,draw.lines=TRUE,raster=FALSE)+scale_fill_viridis_c(option="viridis",name="Z-Score",na.value="white")+guides(color="none")+theme(axis.text.y=element_text(size=6,face="italic"),plot.title=element_text(hjust=.5,face="bold"))+ggtitle(paste0("Top 5 markers per ",lineage," Xenium consensus label"))
save_plot(p_heatmap,outputs[[5]],outputs[[6]],max(16,2+.8*length(present)),12)
write.csv(data.frame(filename=basename(outputs),lineage=lineage,resolution=resolution,input_rds=normalizePath(input),stringsAsFactors=FALSE),outputs[[9]],row.names=FALSE)
cat("Wrote lineage consensus plots to: ",out_dir,"\n",sep="")
