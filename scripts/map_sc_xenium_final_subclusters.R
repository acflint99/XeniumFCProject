#!/usr/bin/env Rscript
# Join final marker-informed lineage annotations back to the panel-matched and
# all-gene single-cell objects by cell ID. Inputs remain read-only.

args <- commandArgs(trailingOnly=TRUE)
usage <- "Usage: Rscript --max-ppsize=500000 scripts/map_sc_xenium_final_subclusters.R [--fivek=RDS] [--full=RDS] [--broad=RDS] [--out-dir=DIR] [--dry-run]"
if ("--help" %in% args) { cat(usage, "\n"); quit(save="no") }
arg <- function(name, default) { x <- args[startsWith(args,paste0(name,"="))]; if (length(x)>1L) stop(usage); if (!length(x)) return(default); sub(paste0("^",name,"="),"",x) }
fivek <- arg("--fivek", here::here("outputs","references","zluo_fetal_sc","rds","02_xenium5k_query.rds"))
full <- arg("--full", "/data/project/zluo_lab/02_seurat_harmony_res2.5_dims50.rds")
broad <- arg("--broad", here::here("outputs","references","zluo_fetal_sc","rds","02_xenium5k_xenium_broad_labels.rds"))
out_dir <- arg("--out-dir", here::here("outputs","references","zluo_fetal_sc","final_subcluster_labels"))
dry_run <- "--dry-run" %in% args
valid <- args == "--dry-run" | startsWith(args,"--fivek=") | startsWith(args,"--full=") | startsWith(args,"--broad=") | startsWith(args,"--out-dir=")
if (any(!valid)) stop(usage)
suppressPackageStartupMessages(library(here))
source(here("scripts","R","sc_xenium_lineage_contracts.R"))

branches <- data.frame(
  lineage=c("VZ_PURKINJE","VZ_GLIA_PROGENITOR","VZ_GABA","RL_GC_RL","RL_UBC"),
  resolution=c("0.8","0.8","0.8","0.4","0.4"), stringsAsFactors=FALSE
)
branch_paths <- vapply(seq_len(nrow(branches)), function(i) {
  key <- tolower(branches$lineage[[i]])
  here("outputs","references","zluo_fetal_sc","lineage_refinement",key,"rds",paste0("02_xenium5k_xenium_",key,"_subclusters_cluster_consensus_res",branches$resolution[[i]],"_marker_annotated.rds"))
}, character(1))
out_fivek <- file.path(out_dir,"rds","02_xenium5k_final_subcluster_labels.rds")
out_full <- file.path(out_dir,"rds","02_allgenes_final_subcluster_labels.rds")
summary_path <- file.path(out_dir,"tables","final_subcluster_label_counts.tsv")
manifest_path <- file.path(out_dir,"tables","final_subcluster_mapping_manifest.csv")
outputs <- c(out_fivek,out_full,summary_path,manifest_path)
inputs <- c(fivek=fivek,full=full,broad=broad,branch_paths)
cat("5k input:",fivek,"\nAll-gene input:",full,"\nBroad labels:",broad,"\nOutput directory:",out_dir,"\n")
if (any(!file.exists(inputs))) stop("Missing required input(s): ",paste(inputs[!file.exists(inputs)],collapse=", "))
if (any(file.exists(outputs))) stop("Refusing to overwrite existing final-label output(s): ",paste(outputs[file.exists(outputs)],collapse=", "))
if (dry_run) { cat("Dry run successful: all input paths exist; no RDS object was loaded.\n"); quit(save="no") }

suppressPackageStartupMessages(library(Seurat))
validate_object <- function(x, label) {
  if (!inherits(x,"Seurat") || !"RNA" %in% Assays(x) || anyDuplicated(Cells(x)) || !identical(rownames(x[[]]),Cells(x))) stop(label," must be an aligned Seurat object with an RNA assay.")
}
broad_object <- readRDS(broad); validate_object(broad_object,"Broad-label input")
if (!"xenium_predicted.id" %in% colnames(broad_object[[]])) stop("Broad-label input lacks xenium_predicted.id.")
broad_cells <- Cells(broad_object); broad_labels <- trimws(as.character(broad_object$xenium_predicted.id))
if (anyNA(broad_labels) || any(!nzchar(broad_labels))) stop("Broad labels contain missing or blank values.")
names(broad_labels) <- broad_cells
fine_labels <- setNames(rep(NA_character_,length(broad_cells)),broad_cells)
fine_branch <- setNames(rep(NA_character_,length(broad_cells)),broad_cells)
rm(broad_object); invisible(gc(FALSE))
for (i in seq_len(nrow(branches))) {
  lineage <- branches$lineage[[i]]; key <- tolower(lineage); object <- readRDS(branch_paths[[i]]); validate_object(object,paste0(lineage," marker-annotation input"))
  column <- paste0("xenium_",key,"_cluster_marker_annotation")
  if (!column %in% colnames(object[[]])) stop(lineage," lacks marker annotation column: ",column)
  cells <- Cells(object); labels <- trimws(as.character(object[[column,drop=TRUE]]))
  if (any(!cells %in% broad_cells) || anyNA(labels) || any(!nzchar(labels))) stop(lineage," has invalid cell IDs or marker annotations.")
  if (any(!is.na(fine_labels[cells]))) stop("A cell occurs in more than one final lineage branch: ",lineage)
  fine_labels[cells] <- labels; fine_branch[cells] <- lineage
  rm(object); invisible(gc(FALSE))
}
apply_labels <- function(input_path,out_path,dataset) {
  object <- readRDS(input_path); validate_object(object,dataset)
  if (!setequal(Cells(object),broad_cells)) stop(dataset," cell IDs do not exactly match the broad-label object. Missing=",sum(!broad_cells %in% Cells(object))," extra=",sum(!Cells(object) %in% broad_cells))
  ids <- Cells(object); use_fine <- !is.na(fine_labels[ids]); final <- broad_labels[ids]; final[use_fine] <- fine_labels[ids][use_fine]
  source <- ifelse(use_fine,ifelse(endsWith(final,"*"),"marker_based_subcluster","transferred_subcluster"),"transferred_broad")
  metadata <- data.frame(
    xenium_final_broad_label=unname(broad_labels[ids]),
    xenium_final_subcluster_label=unname(final),
    xenium_final_label_source=source,
    xenium_final_lineage_branch=ifelse(use_fine,fine_branch[ids],"broad_only"),
    row.names=ids, stringsAsFactors=FALSE
  )
  object <- AddMetaData(object,metadata)
  object@misc$xenium_final_subcluster_mapping <- list(
    broad_label_rds=normalizePath(broad), branch_rds=normalizePath(branch_paths),
    label_column="xenium_final_subcluster_label", source_column="xenium_final_label_source",
    dataset=dataset, cells=ncol(object), created_at=format(Sys.time(),"%Y-%m-%d %H:%M:%S %Z")
  )
  saveRDS(object,out_path)
  data.frame(dataset=dataset,label=final,source=source,stringsAsFactors=FALSE)
}
dir.create(dirname(out_fivek),recursive=TRUE,showWarnings=FALSE); dir.create(dirname(summary_path),recursive=TRUE,showWarnings=FALSE)
summary <- rbind(apply_labels(fivek,out_fivek,"xenium5k"),apply_labels(full,out_full,"all_genes"))
summary <- as.data.frame(table(summary$dataset,summary$label,summary$source),stringsAsFactors=FALSE); names(summary) <- c("dataset","label","source","cells")
write.table(summary,summary_path,row.names=FALSE,quote=FALSE,sep="\t")
write.csv(data.frame(filename=basename(outputs),fivek_input=normalizePath(fivek),full_input=normalizePath(full),broad_input=normalizePath(broad),stringsAsFactors=FALSE),manifest_path,row.names=FALSE)
cat("Wrote final subcluster labels to:\n",out_fivek,"\n",out_full,"\n",sep="")
