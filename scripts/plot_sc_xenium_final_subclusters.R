#!/usr/bin/env Rscript
# Plot final Xenium-informed subcluster labels on a mapped single-cell object.

args <- commandArgs(trailingOnly=TRUE)
usage <- "Usage: Rscript --max-ppsize=500000 scripts/plot_sc_xenium_final_subclusters.R --input=RDS --out-dir=DIR --dataset=NAME [--dry-run]"
if ("--help" %in% args) { cat(usage,"\n"); quit(save="no") }
arg <- function(name) { x <- args[startsWith(args,paste0(name,"="))]; if(length(x)!=1L) stop(usage); sub(paste0("^",name,"="),"",x) }
input <- arg("--input"); out_dir <- arg("--out-dir"); dataset <- arg("--dataset"); dry_run <- "--dry-run" %in% args
valid <- args == "--dry-run" | startsWith(args,"--input=") | startsWith(args,"--out-dir=") | startsWith(args,"--dataset=")
if (any(!valid)) stop(usage)
stem <- paste0("ZluoSC_FinalSubclusters_",dataset)
outputs <- file.path(out_dir,c(paste0(stem,"_UMAP.tif"),paste0(stem,"_UMAP.pdf"),paste0(stem,"_CanonicalMarkers_DotPlot.tif"),paste0(stem,"_CanonicalMarkers_DotPlot.pdf"),paste0(stem,"_Heatmap.tif"),paste0(stem,"_Heatmap.pdf"),paste0(stem,"_Top5Markers.csv"),paste0(stem,"_plot_manifest.csv")))
cat("Input:",input,"\nPlot directory:",out_dir,"\n")
if (!file.exists(input)) stop("Mapped final-label RDS is missing: ",input)
if (any(file.exists(outputs))) stop("Refusing to overwrite existing plot output(s): ",paste(outputs[file.exists(outputs)],collapse=", "))
if (dry_run) { cat("Dry run successful: input exists; no RDS was loaded.\n"); quit(save="no") }
suppressPackageStartupMessages({ library(here); library(Seurat); library(Cairo); library(dplyr); library(ggplot2) })
source(here("scripts","color_palette.R")); source(here("scripts","R","subcluster_review_markers.R")); source(here("scripts","R","sc_xenium_lineage_contracts.R"))
object <- readRDS(input)
if (!inherits(object,"Seurat") || !"RNA" %in% Assays(object) || anyDuplicated(Cells(object)) || !identical(rownames(object[[]]),Cells(object))) stop("Input must be an aligned Seurat object with RNA assay.")
column <- "xenium_final_subcluster_label"; if (!column %in% colnames(object[[]])) stop("Input lacks ",column)
labels <- trimws(as.character(object[[column,drop=TRUE]])); if(anyNA(labels)||any(!nzchar(labels))) stop("Final labels are missing or blank.")
base <- sub("[*]$","",unique(labels)); alias <- c("Immature GCs"="Maturing GCPs","GABAergic Interneurons"="GABA Interneurons")
key <- unname(alias[base]); key[is.na(key)] <- base[is.na(key)]; rank <- match(key,master_subcluster_order); rank[base=="Erythroid"] <- match("Immune",master_subcluster_order)+.5; rank[base=="Brainstem"] <- match("eCN",master_subcluster_order)+.5; rank[is.na(rank)] <- length(master_subcluster_order)+seq_len(sum(is.na(rank)))
levels <- unique(labels)[order(rank,endsWith(unique(labels),"*"),base,unique(labels))]
base <- sub("[*]$","",levels); key <- unname(alias[base]); key[is.na(key)] <- base[is.na(key)]; fallback <- grDevices::hcl.colors(length(levels),"Dynamic")
colors <- vapply(seq_along(levels), function(i) {
  if (base[[i]] == "Erythroid") return("#B22222")
  if (base[[i]] == "Brainstem") return("#6A3D9A")
  if (key[[i]] %in% names(subcluster_palette)) return(subcluster_palette[[key[[i]]]])
  if (key[[i]] %in% names(cluster_colors)) return(cluster_colors[[key[[i]]]])
  fallback[[i]]
}, character(1)); names(colors) <- levels
object[[column]] <- factor(labels,levels=levels); DefaultAssay(object) <- "RNA"; reduction <- if("umap_harmony" %in% Reductions(object)) "umap_harmony" else if("umap" %in% Reductions(object)) "umap" else stop("Input lacks a UMAP reduction.")
dir.create(out_dir,recursive=TRUE,showWarnings=FALSE); save_plot <- function(p,tif,pdf,w,h) { Cairo::CairoTIFF(tif,width=w,height=h,units="in",res=600); tryCatch(print(p),finally=grDevices::dev.off()); ggsave(pdf,p,width=w,height=h,device=grDevices::cairo_pdf,limitsize=FALSE) }
p_umap <- DimPlot(object,reduction=reduction,group.by=column,cols=colors,raster=TRUE,pt.size=.65,alpha=1)+ggtitle(paste0("Single-cell final Xenium subcluster labels: ",dataset))+theme_classic(base_size=12)+theme(plot.title=element_text(hjust=.5,face="bold")); save_plot(p_umap,outputs[[1]],outputs[[2]],14,11)
canonical <- c(setNames(vz_focused_review_markers,paste0("VZ: ",names(vz_focused_review_markers))),setNames(rl_focused_review_markers,paste0("RL: ",names(rl_focused_review_markers))))
if(any(base=="Erythroid")) canonical$Erythroid <- c("GYPA","HBG1","HBZ","SLC4A1")
if(any(base=="Brainstem")) canonical$Brainstem <- c("HOXB4","PRDM6","MAB21L2","SOX8","CNTN2","HEY1")
canonical <- lapply(canonical,intersect,y=rownames(object[["RNA"]])); canonical <- canonical[lengths(canonical)>0L]; if(!length(canonical)) stop("No canonical markers occur in RNA.")
Idents(object) <- factor(as.character(object[[column,drop=TRUE]]),levels=rev(levels)); p_dot <- workflow_dotplot(object,features=canonical,assay="RNA",cols=c("lightgrey","red"),dot.scale=6,cluster.idents=FALSE)+RotatedAxis()+ggtitle(paste0("Xenium canonical subcluster markers: ",dataset)); dims <- workflow_dotplot_dimensions(p_dot); grob <- workflow_dotplot_grob(p_dot); Cairo::CairoTIFF(outputs[[3]],width=dims[["width"]],height=dims[["height"]],units="in",res=600); tryCatch(grid::grid.draw(grob),finally=grDevices::dev.off()); ggsave(outputs[[4]],grob,width=dims[["width"]],height=dims[["height"]],device=grDevices::cairo_pdf,limitsize=FALSE)
set.seed(42L); marker_object <- subset(object,downsample=500); Idents(marker_object) <- factor(as.character(marker_object[[column,drop=TRUE]]),levels=levels); markers <- FindAllMarkers(marker_object,only.pos=TRUE,min.pct=.25,logfc.threshold=.25,max.cells.per.ident=500,random.seed=42L,verbose=FALSE); if(!nrow(markers)) stop("No positive markers found.")
top <- markers |> group_by(cluster) |> slice_max(n=5,order_by=avg_log2FC,with_ties=FALSE) |> ungroup(); summary <- data.frame(label=levels,stringsAsFactors=FALSE) |> left_join(top |> group_by(cluster) |> summarise(markers=paste(gene,collapse="; "),markers_selected=n(),.groups="drop") |> rename(label=cluster),by="label"); summary$markers_selected[is.na(summary$markers_selected)] <- 0L; summary$markers[is.na(summary$markers)] <- ""; write.csv(summary,outputs[[7]],row.names=FALSE)
genes <- unique(as.character(top$gene)); heatmap_object <- ScaleData(marker_object,features=genes,verbose=FALSE); set.seed(42L); heatmap_object <- subset(heatmap_object,downsample=100); present <- levels[levels %in% as.character(heatmap_object[[column,drop=TRUE]])]; Idents(heatmap_object) <- factor(as.character(heatmap_object[[column,drop=TRUE]]),levels=present); ordered <- unlist(lapply(present,function(x) as.character(top$gene[as.character(top$cluster)==x])),use.names=FALSE); p_heat <- DoHeatmap(heatmap_object,features=ordered,group.by=column,group.colors=unname(colors[present]),size=3.5,angle=45,draw.lines=TRUE,raster=FALSE)+scale_fill_viridis_c(option="viridis",name="Z-Score",na.value="white")+guides(color="none")+theme(axis.text.y=element_text(size=6,face="italic"),plot.title=element_text(hjust=.5,face="bold"))+ggtitle(paste0("Top 5 markers per final Xenium label: ",dataset)); save_plot(p_heat,outputs[[5]],outputs[[6]],max(16,2+.8*length(present)),12)
write.csv(data.frame(filename=basename(outputs),input_rds=normalizePath(input),label_column=column,reduction=reduction,dataset=dataset,stringsAsFactors=FALSE),outputs[[8]],row.names=FALSE); cat("Wrote final-label plots to: ",out_dir,"\n",sep="")
