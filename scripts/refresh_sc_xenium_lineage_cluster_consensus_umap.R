#!/usr/bin/env Rscript
# Refresh only existing lineage-consensus UMAPs with the current visual style.
# Consensus RDS objects and non-UMAP plot artifacts are never modified.

args <- commandArgs(trailingOnly = TRUE)
usage <- "Usage: Rscript --max-ppsize=500000 scripts/refresh_sc_xenium_lineage_cluster_consensus_umap.R --lineage=NAME --resolution=NUMBER [--dry-run] --overwrite"
if ("--help" %in% args) { cat(usage, "\n"); quit(save="no") }
arg <- function(name) { x <- args[startsWith(args,paste0(name,"="))]; if (length(x) != 1L) stop(usage); sub(paste0("^",name,"="),"",x) }
lineage <- toupper(arg("--lineage")); resolution_text <- arg("--resolution"); resolution <- suppressWarnings(as.numeric(resolution_text))
valid <- args == "--dry-run" | args == "--overwrite" | startsWith(args,"--lineage=") | startsWith(args,"--resolution=")
if (any(!valid) || !is.finite(resolution) || !"--overwrite" %in% args) stop(usage)
dry_run <- "--dry-run" %in% args

suppressPackageStartupMessages(library(here))
source(here("scripts", "R", "sc_xenium_lineage_contracts.R"))
contract <- sc_xenium_lineage_contract(lineage)
key <- tolower(lineage)
root <- here("outputs", "references", "zluo_fetal_sc", "lineage_refinement", key)
input <- file.path(root,"rds",paste0("02_xenium5k_xenium_",key,"_subclusters_cluster_consensus_res",resolution_text,".rds"))
out_dir <- file.path(root,paste0("cluster_consensus_res",resolution_text))
stem <- paste0("ZluoSC_",lineage,"_XeniumConsensus_Res",resolution_text)
outputs <- file.path(out_dir,paste0(stem,"_UMAP.",c("tif","pdf")))
cat("Lineage:",lineage,"\nResolution:",resolution_text,"\nInput:",input,"\nUMAP outputs:",paste(outputs,collapse="; "),"\n")
if (!file.exists(input)) stop("Lineage consensus RDS is missing: ",input)
if (dry_run) { cat("Dry run successful: input exists; existing UMAP files would be replaced; no RDS was loaded.\n"); quit(save="no") }

suppressPackageStartupMessages({ library(Seurat); library(Cairo); library(ggplot2) })
source(here("scripts","color_palette.R"))
object <- readRDS(input)
if (!inherits(object,"Seurat") || !"RNA" %in% Assays(object) || anyDuplicated(Cells(object)) || !identical(rownames(object[[]]),Cells(object))) stop("Input must be an aligned RNA Seurat object.")
if (!"umap_harmony" %in% Reductions(object)) stop("Input lacks Harmony UMAP.")
prefix <- paste0("xenium_",key,"_"); weighted_column <- paste0(prefix,"cluster_weighted")
provenance <- object@misc[[paste0(prefix,"cluster_consensus")]]
if (!weighted_column %in% colnames(object[[]]) || !is.list(provenance) || !identical(as.numeric(provenance$selected_resolution),resolution)) stop("Input lacks matching lineage consensus metadata.")
labels <- trimws(as.character(object[[weighted_column,drop=TRUE]])); if (anyNA(labels) || any(!nzchar(labels)) || length(unique(labels)) < 2L) stop("Consensus labels are invalid.")
palette <- subcluster_palette; palette["Unknown"] <- "#808080"; label_levels <- c(intersect(master_subcluster_order,unique(labels)),setdiff(sort(unique(labels)),master_subcluster_order))
if (length(missing <- setdiff(label_levels,names(palette)))) stop("Consensus labels lack palette colors: ",paste(missing,collapse=", "))
colors <- unname(palette[label_levels]); names(colors) <- label_levels; object[[weighted_column]] <- factor(labels,levels=label_levels)
p_umap <- DimPlot(object,reduction="umap_harmony",group.by=weighted_column,cols=colors,raster=TRUE,pt.size=.65,alpha=1)+ggtitle(paste0("Single-cell ",lineage,": Xenium cluster consensus, resolution ",resolution_text))+theme_classic(base_size=12)+theme(plot.title=element_text(hjust=.5,face="bold"))
stage_dir <- file.path(out_dir, paste0(".consensus_umap_staging_", Sys.getpid()))
if (dir.exists(stage_dir)) stop("Unexpected pre-existing staging directory: ", stage_dir)
dir.create(stage_dir, recursive=FALSE, showWarnings=FALSE)
stage_outputs <- file.path(stage_dir, basename(outputs))
on.exit(if (dir.exists(stage_dir)) unlink(stage_dir, recursive=TRUE, force=TRUE), add=TRUE)
Cairo::CairoTIFF(stage_outputs[[1]],width=12,height=10,units="in",res=600); tryCatch(print(p_umap),finally=grDevices::dev.off())
ggsave(stage_outputs[[2]],p_umap,width=12,height=10,device=grDevices::cairo_pdf,limitsize=FALSE)
if (any(file.exists(outputs))) unlink(outputs[file.exists(outputs)],force=TRUE)
if (!all(file.rename(stage_outputs, outputs))) stop("Unable to publish the complete refreshed consensus UMAP pair.")
cat("Refreshed lineage-consensus UMAPs: ",paste(outputs,collapse="; "),"\n",sep="")
