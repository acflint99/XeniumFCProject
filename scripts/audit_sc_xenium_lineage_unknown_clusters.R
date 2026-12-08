#!/usr/bin/env Rscript
# Read-only audit of lineage consensus clusters. Clusters that were abstained
# as Unknown retain distinct display identities for marker and confidence review.

args <- commandArgs(trailingOnly = TRUE)
usage <- "Usage: Rscript --max-ppsize=500000 scripts/audit_sc_xenium_lineage_unknown_clusters.R --lineage=NAME --resolution=NUMBER [--dry-run] [--overwrite]"
if ("--help" %in% args) { cat(usage, "\n"); quit(save="no") }
arg <- function(name) { x <- args[startsWith(args,paste0(name,"="))]; if (length(x)!=1L) stop(usage); sub(paste0("^",name,"="),"",x) }
lineage <- toupper(arg("--lineage")); resolution_text <- arg("--resolution"); resolution <- suppressWarnings(as.numeric(resolution_text))
valid <- args == "--dry-run" | args == "--overwrite" | startsWith(args,"--lineage=") | startsWith(args,"--resolution=")
if (any(!valid) || !is.finite(resolution)) stop(usage)
dry_run <- "--dry-run" %in% args
overwrite <- "--overwrite" %in% args
suppressPackageStartupMessages(library(here))
source(here("scripts","R","config.R")); source(here("scripts","R","sc_xenium_lineage_contracts.R"))
contract <- sc_xenium_lineage_contract(lineage); config <- load_pipeline_config(); key <- tolower(lineage)
root <- here("outputs","references","zluo_fetal_sc","lineage_refinement",key)
input <- file.path(root,"rds",paste0("02_xenium5k_xenium_",key,"_subclusters_cluster_consensus_res",resolution_text,".rds"))
out_dir <- file.path(root,paste0("cluster_consensus_res",resolution_text),"unknown_cluster_audit")
stem <- paste0("ZluoSC_",lineage,"_UnknownClusterAudit")
fixed_outputs <- file.path(out_dir,c(paste0(stem,"_cluster_annotation.csv"),paste0(stem,"_cluster_cell_prediction_composition.csv"),paste0(stem,"_cluster_confidence.csv"),paste0(stem,"_unknown_top10_markers.csv"),paste0(stem,"_UnknownClusters_UMAP.tif"),paste0(stem,"_UnknownClusters_UMAP.pdf"),paste0(stem,"_manifest.csv")))
all_marker_path <- file.path(out_dir,paste0(stem,"_all_clusters_top10_markers.csv"))
selected_cluster_umap_paths <- file.path(out_dir,paste0(stem,"_SelectedClusters_UMAP.",c("tif","pdf")))
cat("Lineage:",lineage,"\nResolution:",resolution_text,"\nInput:",input,"\nOutput directory:",out_dir,"\n")
if (!file.exists(input)) stop("Lineage consensus RDS is missing: ",input)
if ((dir.exists(out_dir) || any(file.exists(c(fixed_outputs,all_marker_path,selected_cluster_umap_paths)))) && !overwrite) stop("Refusing to overwrite existing unknown-cluster audit: ",out_dir)
if (dry_run) { cat("Dry run successful: input exists; no RDS was loaded.", if (overwrite) " Existing audit would be replaced." else "", "\n", sep=""); quit(save="no") }
if (dir.exists(out_dir) && overwrite) {
  if (basename(out_dir) != "unknown_cluster_audit") stop("Refusing to remove an unexpected directory: ",out_dir)
  unlink(out_dir, recursive=TRUE, force=TRUE)
}
suppressPackageStartupMessages({ library(Seurat); library(Cairo); library(dplyr); library(ggplot2) })
object <- readRDS(input)
if (!inherits(object,"Seurat") || !"RNA" %in% Assays(object) || anyDuplicated(Cells(object)) || !identical(rownames(object[[]]),Cells(object))) stop("Input must be an aligned RNA Seurat object.")
if (!"umap_harmony" %in% Reductions(object)) stop("Input lacks Harmony UMAP.")
prefix <- paste0("xenium_",key,"_"); cluster_column <- paste0(prefix,"cluster_id"); weighted_column <- paste0(prefix,"cluster_weighted"); prediction_column <- paste0(prefix,"predicted.id"); score_max_column <- paste0(prefix,"prediction.score.max")
required <- c(cluster_column,weighted_column,prediction_column,score_max_column)
if (length(missing <- setdiff(required,colnames(object[[]])))) stop("Input lacks: ",paste(missing,collapse=", "))
clusters <- as.character(object[[cluster_column,drop=TRUE]]); weighted <- trimws(as.character(object[[weighted_column,drop=TRUE]])); predicted <- trimws(as.character(object[[prediction_column,drop=TRUE]])); score_max <- as.numeric(object[[score_max_column,drop=TRUE]])
if (anyNA(clusters) || any(!nzchar(clusters)) || anyNA(weighted) || any(!nzchar(weighted)) || anyNA(predicted) || any(!nzchar(predicted)) || any(!is.finite(score_max))) stop("Invalid cluster/transfer metadata.")
ids <- unique(clusters); numeric_ids <- suppressWarnings(as.numeric(ids)); ids <- ids[order(is.na(numeric_ids),numeric_ids,ids)]
audit_label <- ifelse(weighted == "Unknown", paste0("Unknown cluster ",clusters), weighted)
unknown_ids <- ids[vapply(ids,function(id) all(weighted[clusters==id] == "Unknown"),logical(1))]
score_columns <- setdiff(grep(paste0("^",prefix,"prediction[.]score[.]"),colnames(object[[]]),value=TRUE),score_max_column)
if (length(score_columns)<2L) stop("Fewer than two transfer score columns found.")
scores <- as.matrix(object[[]][,score_columns,drop=FALSE]); storage.mode(scores) <- "double"; if (any(!is.finite(scores))) stop("Non-finite transfer scores.")
keys <- sub(paste0("^",prefix,"prediction[.]score[.]"),"",score_columns); labels <- sort(unique(predicted)); label_keys <- make.names(labels); display <- unname(setNames(labels,label_keys)[keys]); display[is.na(display)] <- gsub("[.]"," ",keys[is.na(display)]); colnames(scores) <- display
if (anyDuplicated(colnames(scores))) stop("Duplicate score display labels.")
threshold <- as.numeric(config$label_transfer$prediction_score_threshold)
annotation <- composition <- confidence <- vector("list",length(ids))
for (i in seq_along(ids)) {
  id <- ids[[i]]; cells <- which(clusters==id); votes <- sort(table(predicted[cells]),decreasing=TRUE); means <- colMeans(scores[cells,,drop=FALSE]); ranked <- order(means,decreasing=TRUE)
  annotation[[i]] <- data.frame(lineage=lineage,resolution=resolution,cluster=id,cells=length(cells),cluster_weighted_label=unique(weighted[cells]),audit_display_label=unique(audit_label[cells]),is_unknown_cluster=id %in% unknown_ids,stringsAsFactors=FALSE)
  composition[[i]] <- data.frame(lineage=lineage,resolution=resolution,cluster=id,audit_display_label=unique(audit_label[cells]),predicted_label=names(votes),cells=as.integer(votes),cell_fraction=as.numeric(votes/length(cells)),stringsAsFactors=FALSE)
  confidence[[i]] <- data.frame(lineage=lineage,resolution=resolution,cluster=id,audit_display_label=unique(audit_label[cells]),is_unknown_cluster=id %in% unknown_ids,score_winner=names(means)[ranked[[1]]],score_winner_mean=unname(means[[ranked[[1]]]]),score_runner_up=names(means)[ranked[[2]]],score_runner_up_mean=unname(means[[ranked[[2]]]]),top2_mean_score_margin=unname(means[[ranked[[1]]]]-means[[ranked[[2]]]]),mean_prediction_score_max=mean(score_max[cells]),median_prediction_score_max=median(score_max[cells]),fraction_cells_score_ge_threshold=mean(score_max[cells]>=threshold),stringsAsFactors=FALSE)
}
annotation <- do.call(rbind,annotation); composition <- do.call(rbind,composition); confidence <- do.call(rbind,confidence)
dir.create(out_dir,recursive=TRUE,showWarnings=FALSE); write.csv(annotation,fixed_outputs[[1]],row.names=FALSE); write.csv(composition,fixed_outputs[[2]],row.names=FALSE); write.csv(confidence,fixed_outputs[[3]],row.names=FALSE)
audit_levels <- c(
  setdiff(sort(unique(audit_label)), grep("^Unknown cluster ", sort(unique(audit_label)), value=TRUE)),
  intersect(paste0("Unknown cluster ", unknown_ids), unique(audit_label))
)
object$lineage_cluster_audit_display <- factor(audit_label,levels=audit_levels)
cluster_display <- paste0("Cluster ",clusters)
object$lineage_cluster_audit_cluster_id <- factor(cluster_display, levels=paste0("Cluster ",ids))
palette <- grDevices::hcl.colors(length(audit_levels),"Dynamic"); names(palette) <- audit_levels
unknown_palette_indices <- grep("^Unknown cluster ",names(palette))
if (length(unknown_palette_indices)) palette[unknown_palette_indices] <- grDevices::hcl.colors(length(unknown_palette_indices),"Oslo",rev=TRUE)
p_umap <- DimPlot(object,reduction="umap_harmony",group.by="lineage_cluster_audit_display",cols=palette,raster=TRUE,pt.size=.3,alpha=.8)+ggtitle(paste0("Single-cell ",lineage,": cluster consensus; Unknown clusters kept separate"))+theme_classic(base_size=12)+theme(plot.title=element_text(hjust=.5,face="bold"))
Cairo::CairoTIFF(fixed_outputs[[5]],width=14,height=10,units="in",res=600); tryCatch(print(p_umap),finally=grDevices::dev.off()); ggsave(fixed_outputs[[6]],p_umap,width=14,height=10,device=grDevices::cairo_pdf,limitsize=FALSE)
cluster_palette <- grDevices::hcl.colors(length(ids),"Dynamic"); names(cluster_palette) <- levels(object$lineage_cluster_audit_cluster_id)
p_selected_clusters <- DimPlot(object,reduction="umap_harmony",group.by="lineage_cluster_audit_cluster_id",cols=cluster_palette,raster=TRUE,pt.size=.3,alpha=.8,label=TRUE,label.box=TRUE)+ggtitle(paste0("Single-cell ",lineage,": selected clusters before consensus-label grouping"))+theme_classic(base_size=12)+theme(plot.title=element_text(hjust=.5,face="bold"))
Cairo::CairoTIFF(selected_cluster_umap_paths[[1]],width=14,height=10,units="in",res=600); tryCatch(print(p_selected_clusters),finally=grDevices::dev.off()); ggsave(selected_cluster_umap_paths[[2]],p_selected_clusters,width=14,height=10,device=grDevices::cairo_pdf,limitsize=FALSE)
marker_outputs <- character()
set.seed(as.integer(config$runtime$random_seed)); marker_object <- subset(object,downsample=500); marker_object$lineage_cluster_audit_cluster_id <- factor(as.character(marker_object$lineage_cluster_audit_cluster_id),levels=levels(object$lineage_cluster_audit_cluster_id)); Idents(marker_object) <- "lineage_cluster_audit_cluster_id"
markers <- FindAllMarkers(marker_object,only.pos=TRUE,min.pct=.25,logfc.threshold=.25,max.cells.per.ident=500,random.seed=as.integer(config$runtime$random_seed),verbose=FALSE)
if (!nrow(markers)) stop("No positive selected-cluster markers were found.")
top_all <- markers |> group_by(cluster) |> slice_max(n=10,order_by=avg_log2FC,with_ties=FALSE) |> ungroup()
cluster_lookup <- annotation[,c("cluster","cluster_weighted_label","audit_display_label","is_unknown_cluster")]
cluster_lookup$cluster <- paste0("Cluster ",cluster_lookup$cluster)
top_all <- left_join(top_all,cluster_lookup,by="cluster")
write.csv(top_all,all_marker_path,row.names=FALSE)
if (length(unknown_ids)) {
  unknown_labels <- paste0("Cluster ",unknown_ids); top <- top_all |> filter(cluster %in% unknown_labels)
  write.csv(top,fixed_outputs[[4]],row.names=FALSE)
  if (nrow(top)) {
    heatmap_object <- subset(marker_object,cells=Cells(marker_object)[as.character(marker_object$lineage_cluster_audit_cluster_id) %in% unknown_labels]); genes <- unique(as.character(top$gene)); heatmap_object <- ScaleData(heatmap_object,features=genes,verbose=FALSE); Idents(heatmap_object) <- "lineage_cluster_audit_cluster_id"; ordered <- unlist(lapply(unknown_labels,function(label) as.character(top$gene[as.character(top$cluster)==label])),use.names=FALSE)
    heatmap_paths <- file.path(out_dir,paste0(stem,"_UnknownClusters_Top10Markers.",c("tif","pdf"))); p_heat <- DoHeatmap(heatmap_object,features=ordered,group.by="lineage_cluster_audit_display",size=3.5,angle=45,draw.lines=TRUE,raster=FALSE)+scale_fill_viridis_c(option="viridis",name="Z-Score",na.value="white")+guides(color="none")+theme(axis.text.y=element_text(size=6,face="italic"),plot.title=element_text(hjust=.5,face="bold"))+ggtitle(paste0("Top 10 markers per separate Unknown ",lineage," cluster")); Cairo::CairoTIFF(heatmap_paths[[1]],width=max(12,2+.9*length(unknown_labels)),height=12,units="in",res=600); tryCatch(print(p_heat),finally=grDevices::dev.off()); ggsave(heatmap_paths[[2]],p_heat,width=max(12,2+.9*length(unknown_labels)),height=12,device=grDevices::cairo_pdf,limitsize=FALSE); marker_outputs <- heatmap_paths
  }
} else write.csv(data.frame(),fixed_outputs[[4]],row.names=FALSE)
manifest <- data.frame(filename=basename(c(fixed_outputs,all_marker_path,selected_cluster_umap_paths,marker_outputs)),lineage=lineage,resolution=resolution,input_rds=normalizePath(input),unknown_clusters=length(unknown_ids),stringsAsFactors=FALSE); write.csv(manifest,fixed_outputs[[7]],row.names=FALSE)
cat("Wrote unknown-cluster audit for ",lineage,"; distinct Unknown clusters=",length(unknown_ids),"\n",sep="")
