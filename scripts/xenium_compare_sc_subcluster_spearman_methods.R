#!/usr/bin/env Rscript

args <- commandArgs(trailingOnly = TRUE)
usage <- "Use --sc=FILE --out=NEW_DIR [--xenium=FILE] [--sc-cluster-column=seurat_clusters] [--method=all|raw|standardized|variable|variable-standardized] [--variable-n=500] [--min-detected=2] [--min-sd=0.1] [--dry-run]; or --cache=FILE --out=NEW_DIR; or --plot-only --out=EXISTING_DIR"
if ("--help" %in% args) {
  cat(usage, "\n")
  quit(save = "no")
}
arg_value <- function(name, default = NULL) {
  matches <- args[startsWith(args, paste0(name, "="))]
  if (!length(matches)) return(default)
  value <- sub("^[^=]+=", "", matches)
  if (length(value) != 1L || !nzchar(trimws(value))) stop("Invalid or repeated option: ", name)
  value
}
options(bitmapType="cairo")
methods_all <- c("raw", "standardized", "variable", "variable-standardized")
method <- arg_value("--method", "all")
if (!method %in% c("all", methods_all)) stop(usage)
selected <- if (method == "all") methods_all else method
out <- arg_value("--out")
if (is.null(out)) stop(usage)
check_graphics <- function() {
  if (!capabilities("cairo") || !all(vapply(c("Cairo", "ComplexHeatmap", "circlize"), requireNamespace, logical(1), quietly=TRUE))) stop("Need Cairo, ComplexHeatmap and circlize in project R environment")
}
ordered <- function(x) if (all(grepl("^[0-9]+$", x))) x[order(as.numeric(x), x)] else sort(x)
plot_results <- function(folder, method) {
  check_graphics()
  d <- read.csv(file.path(folder,"all_spearman_matches.csv"), colClasses="character")
  a <- ordered(unique(d$sc_cluster)); b <- sort(unique(d$xenium_subcluster))
  ij <- cbind(match(d$sc_cluster,a),match(d$xenium_subcluster,b))
  m <- matrix(NA_real_,length(a),length(b),dimnames=list(a,b)); m[ij] <- as.numeric(d$spearman_rho)
  ranks <- m; ranks[ij] <- as.integer(d$rank)
  if (anyDuplicated(as.data.frame(ij)) || any(!is.finite(m)) || anyNA(ranks)) stop("Invalid comparison CSV")
  dest <- file.path(folder,"plots"); dir.create(dest,showWarnings=FALSE)
  save <- function(name, draw, w=15,h=17) {
    for (ext in c("pdf","tif")) {
      tmp <- tempfile(tmpdir=dest,fileext=paste0(".",ext))
      if (ext=="pdf") grDevices::cairo_pdf(tmp,width=w,height=h) else Cairo::CairoTIFF(tmp,width=w,height=h,units="in",res=600)
      tryCatch(draw(),finally=grDevices::dev.off())
      if (!file.rename(tmp,file.path(dest,paste0(name,".",ext)))) stop("Cannot save plot")
    }
  }
  fixed <- circlize::colorRamp2(c(-1,0,1),c("#2166AC","white","#B2182B"))
  limits <- range(m); if(diff(limits)==0) limits <- limits+c(-.001,.001)
  observed <- circlize::colorRamp2(seq(limits[1],limits[2],length.out=3),c("#fff7ec","#fc8d59","#990000"))
  heat <- function(mat, colors, title, cluster=FALSE, legend="rho", mark=FALSE) {
    ComplexHeatmap::draw(ComplexHeatmap::Heatmap(mat,name=legend,col=colors,na_col="grey95",cluster_rows=cluster,cluster_columns=cluster,
      row_names_side="left",row_names_gp=grid::gpar(fontsize=9),column_names_gp=grid::gpar(fontsize=9),column_names_rot=60,
      column_title=paste(method,title,sep=" | "),row_title="scRNA-seq cluster",column_title_gp=grid::gpar(fontsize=14),
      cell_fun=if(mark) function(j,i,x,y,width,height,fill) {if(ranks[i,j]==1) grid::grid.points(x,y,pch=16,size=grid::unit(1.5,"mm"),gp=grid::gpar(col="black"))} else NULL))
  }
  save("spearman_fixed_scale",function() heat(m,fixed,"rho (fixed scale)",mark=TRUE))
  save("spearman_observed_scale",function() heat(m,observed,"rho (observed scale)",mark=TRUE))
  save("spearman_clustered",function() heat(m,fixed,"clustered rho",TRUE))
  z <- t(scale(t(m))); z[!is.finite(z)] <- 0
  zcol <- circlize::colorRamp2(c(-3,0,3),c("#2166AC","white","#B2182B"))
  save("relative_similarity",function() heat(z,zcol,"row-wise relative similarity",legend="row Z",mark=TRUE))
  save("relative_clustered",function() heat(z,zcol,"clustered relative similarity",TRUE,"row Z"))
  top <- ranks; top[top>5] <- NA
  save("top5_ranks",function() heat(top,circlize::colorRamp2(c(1,5),c("#990000","#fee8c8")),"top five matches",legend="rank"))
  best <- apply(m,1,max); second <- apply(m,1,function(x) sort(x,decreasing=TRUE)[2]); gap <- best-second
  save("match_gaps",function(){par(mar=c(5,5,4,2)); barplot(gap,names.arg=a,las=2,cex.names=.75,ylab="Best minus runner-up rho",main=method,col="#2166AC")},15,6)
  save("correlation_distribution",function(){hist(as.vector(m),breaks=30,xlim=c(-1,1),main=method,xlab="Spearman rho",col="grey80"); abline(v=median(best),col="#B2182B",lwd=2);abline(v=median(second),col="#2166AC",lwd=2,lty=2);legend("topleft",c("Median best","Median runner-up"),col=c("#B2182B","#2166AC"),lty=c(1,2),bty="n")},9,6)
}
if ("--plot-only" %in% args) {
  if(any(!grepl("^--(out|method)=",args) & args!="--plot-only")) stop(usage)
  found <- selected[file.exists(file.path(out,selected,"all_spearman_matches.csv"))]
  if (!length(found) || (method!="all" && length(found)!=1)) stop("No requested method CSVs found")
  for (m in found) plot_results(file.path(out,m),m)
  quit(save="no")
}
if(any(!grepl("^--(sc|xenium|out|sc-cluster-column|method|variable-n|min-detected|min-sd|cache)=",args) & args!="--dry-run")) stop(usage)
num <- function(key,default,integer=FALSE) {x <- as.numeric(arg_value(key,default)); if(!is.finite(x)||x<=0||(integer && x!=floor(x))) stop("Invalid ",key); x}
nvar <- num("--variable-n",500,TRUE); ndet <- num("--min-detected",2,TRUE); minsd <- num("--min-sd",.1)
cache <- arg_value("--cache"); sc_path <- arg_value("--sc"); sc_cluster_column <- arg_value("--sc-cluster-column","seurat_clusters")
check_graphics()
if (!is.null(cache)) {
  if (!is.null(sc_path)||!is.null(arg_value("--xenium"))||!is.null(arg_value("--sc-cluster-column"))) stop("Cache mode cannot override source inputs")
  if (!file.exists(cache)||file.exists(out)) stop("Need existing cache and fresh output directory")
  if ("--dry-run" %in% args) quit(save="no")
  cached <- readRDS(cache); stopifnot(identical(cached$version,1L)); sc <- cached$sc; xenium <- cached$xenium; provenance <- cached$provenance
} else {
  if(is.null(sc_path)) stop(usage)
here::i_am("scripts/xenium_compare_sc_subcluster_spearman_methods.R")
source(here::here("scripts", "R", "config.R"))
config <- load_pipeline_config()
project_path <- function(path) {
  if (startsWith(path, "/")) path else here::here(path)
}
sc_path <- project_path(sc_path)
xenium_path <- project_path(arg_value("--xenium", file.path(
  config$project$outputs_dir, "xenium", "vz_rl", "nonspatial",
  "03_merged", "rds", "Xenium_VZRL_merged.rds"
)))
out <- project_path(out)
inputs <- c(
  scrna = sc_path, xenium = xenium_path,
  panel = resolve_config_path(config$inputs$xenium_panel_genes, config),
  manifest = resolve_config_path(config$manifests$samples, config)
)
input_info <- file.info(inputs)[, c("isdir", "size", "mtime")]
checks <- c(regular_nonempty_inputs = all(!is.na(input_info$size) &
              input_info$size > 0 & !input_info$isdir),
            distinct_objects = normalizePath(sc_path, mustWork = FALSE) !=
              normalizePath(xenium_path, mustWork = FALSE),
            fresh_output_directory = !file.exists(out),
            graphics = capabilities("cairo") && requireNamespace("Cairo", quietly=TRUE) && requireNamespace("ComplexHeatmap", quietly=TRUE) && requireNamespace("circlize", quietly=TRUE))
cat("scRNA-seq:", sc_path, "\nCluster column:", sc_cluster_column,
    "\nXenium:", xenium_path, "\nXenium group: comb_subcluster",
    "\nOutput:", out, "\n")
if ("--dry-run" %in% args) {
  ok <- compact_dry_run("Pooled Spearman comparison (paths only; no RDS loaded)",
                        inputs, out, checks)
  quit(save = "no", status = if (ok) 0L else 1L)
}
if (!all(checks)) stop("Input or output checks failed. Run --dry-run for details.")

suppressPackageStartupMessages(library(SeuratObject))
source(here::here("scripts", "R", "metaneighbor_original_io.R"))
panel <- readRDS(inputs[["panel"]])
if (!is.character(panel) || !mn_text(panel) || anyDuplicated(panel)) stop("Invalid Xenium panel genes.")
samples <- as.character(load_sample_manifest(config)$sample_id)
if (!mn_text(samples) || anyDuplicated(samples)) stop("Invalid Xenium sample manifest.")

pool_counts <- function(path, assay, group_column, dataset) {
  message("Loading ", dataset, ": ", path)
  object <- readRDS(path)
  if (!inherits(object, "Seurat")) stop(dataset, ": expected a Seurat object.")
  metadata <- mn_metadata(object)
  ids <- rownames(metadata)
  if (!identical(colnames(object), ids)) stop(dataset, ": metadata and cell IDs differ.")
  if (!group_column %in% names(metadata)) stop(dataset, ": missing saved cluster column ", group_column)
  labels <- as.character(metadata[[group_column]])
  if (!mn_text(labels) || any(labels != trimws(labels))) stop(dataset, ": missing or invalid labels.")
  if (dataset == "Xenium" &&
      (!mn_text(metadata$orig.ident) || !setequal(as.character(metadata$orig.ident), samples))) {
    stop("Xenium sample IDs differ from the authoritative manifest.")
  }
  groups <- sort(unique(labels), method = "radix")
  group_id <- match(labels, groups)
  if (length(groups) < 2L) stop(dataset, ": at least two populated groups are required.")

  blocks <- mn_raw_blocks(object, assay)
  original_genes <- rownames(blocks[[1L]])
  if (!mn_text(original_genes) || anyDuplicated(original_genes)) stop(dataset, ": invalid gene IDs.")
  genes <- intersect(panel, original_genes)
  if (length(genes) < 3L) stop(dataset, ": fewer than three exact panel-gene matches.")
  pooled <- matrix(0, length(genes), length(groups), dimnames = list(genes, groups))
  seen <- integer(length(ids))
  for (layer in names(blocks)) {
    block <- blocks[[layer]]
    block_ids <- colnames(block)
    if (!mn_text(block_ids) || anyDuplicated(block_ids) ||
        !identical(rownames(block), original_genes)) {
      stop(dataset, ": invalid gene or cell IDs in ", layer)
    }
    cell_index <- match(block_ids, ids)
    if (anyNA(cell_index)) stop(dataset, ": count cells absent from metadata in ", layer)
    seen[cell_index] <- seen[cell_index] + 1L
    counts <- block[genes, , drop = FALSE]
    values <- if (inherits(counts, "sparseMatrix")) methods::slot(counts, "x") else as.vector(counts)
    if (any(!is.finite(values) | values < 0 | values != trunc(values))) {
      stop(dataset, ": expected finite nonnegative integer counts in ", layer)
    }
    design <- Matrix::sparseMatrix(i = seq_along(cell_index), j = group_id[cell_index], x = 1,
                                   dims = c(length(cell_index), length(groups)))
    pooled <- pooled + as.matrix(counts %*% design)
  }
  if (any(seen != 1L)) stop(dataset, ": each cell must occur in exactly one raw count layer.")
  cells <- setNames(tabulate(group_id, length(groups)), groups)
  message(dataset, ": pooled ", length(ids), " cells into ", length(groups), " groups.")
  list(counts = pooled, cells = cells)
}

sc <- pool_counts(sc_path, "RNA", sc_cluster_column, "scRNA-seq")
gc()
xenium <- pool_counts(xenium_path, "Xenium", "comb_subcluster", "Xenium")
gc()
  if (!identical(file.info(inputs)[,c("isdir","size","mtime")],input_info)) stop("Input changed during pooling")
  provenance <- data.frame(input=names(inputs),path=unname(inputs),size_bytes=input_info$size,mtime=input_info$mtime)
}
if (!dir.create(out,recursive=TRUE)) stop("Cannot create fresh output directory")
saveRDS(list(version=1L,sc=sc,xenium=xenium,provenance=provenance),file.path(out,"pooled_counts.rds"))
write.csv(provenance,file.path(out,"input_provenance.csv"),row.names=FALSE)
shared <- intersect(rownames(sc$counts),rownames(xenium$counts)); A <- sc$counts[shared,,drop=FALSE]; B <- xenium$counts[shared,,drop=FALSE]
used <- rowSums(A)>0 | rowSums(B)>0
norm <- function(x) {if(any(colSums(x)<=0)) stop("Zero shared count library"); log1p(sweep(x,2,colSums(x)/1e6,"/"))}
X <- norm(A[used,,drop=FALSE]); Y <- norm(B[used,,drop=FALSE]); genes <- rownames(X)
sx <- apply(X,1,sd); sy <- apply(Y,1,sd)
eligible <- rowSums(A[genes,,drop=FALSE]>0)>=ndet & rowSums(B[genes,,drop=FALSE]>0)>=ndet & sx>=minsd & sy>=minsd
# Require variability in both datasets: conservative minimum percentile rank.
score <- rep(NA_real_,length(genes)); score[eligible] <- pmin(rank(sx[eligible],ties.method="average"),rank(sy[eligible],ties.method="average"))/sum(eligible)
idx <- which(eligible); idx <- idx[order(-score[idx],genes[idx])]; variable <- head(idx,nvar)
write.csv(data.frame(gene=genes,sd_sc=sx,sd_xenium=sy,detected_sc=rowSums(A[genes,,drop=FALSE]>0),detected_xenium=rowSums(B[genes,,drop=FALSE]>0),eligible=eligible,variability_score=score,variable=seq_along(genes)%in%variable),file.path(out,"gene_selection.csv"),row.names=FALSE)
writeLines(c(paste("variable_n",nvar),paste("min_detected_clusters",ndet),paste("min_logCPM_sd",minsd),"Normalization: shared detected panel library, before filtering; separate gene z-scores across equally weighted clusters; variable selection by minimum within-dataset SD percentile."),file.path(out,"settings.txt"))
summary <- list(); bests <- list()
for (m in selected) {
  i <- switch(m,raw=seq_along(genes),standardized=which(eligible),variable=variable,`variable-standardized`=variable)
  if(length(i)<3) stop("Too few genes for ",m)
  x <- X[i,,drop=FALSE]; y <- Y[i,,drop=FALSE]
  if(m %in% c("standardized","variable-standardized")) {x <- t(scale(t(x))); y <- t(scale(t(y)))}
  rho <- cor(x,y,method="spearman"); if(any(!is.finite(rho))) stop("Non-finite correlations for ",m)
  folder <- file.path(out,m); dir.create(folder)
  rows <- lapply(seq_len(nrow(rho)),function(j){k <- order(-rho[j,],colnames(rho),method="radix"); data.frame(sc_cluster=rownames(rho)[j],sc_cells=unname(sc$cells[rownames(rho)[j]]),xenium_subcluster=colnames(rho)[k],xenium_cells=unname(xenium$cells[colnames(rho)[k]]),spearman_rho=rho[j,k],rank=seq_along(k),row.names=NULL)})
  best <- do.call(rbind,lapply(rows,function(r){j <- match(r$sc_cluster[1],rownames(rho)); k <- match(r$xenium_subcluster[1],colnames(rho)); data.frame(sc_cluster=r$sc_cluster[1],best_match=r$xenium_subcluster[1],best_rho=r$spearman_rho[1],runner_up=r$xenium_subcluster[2],runner_up_rho=r$spearman_rho[2],rho_gap=r$spearman_rho[1]-r$spearman_rho[2],tied_best_count=sum(abs(r$spearman_rho-r$spearman_rho[1])<1e-12),reciprocal_best=abs(rho[j,k]-max(rho[,k]))<1e-12,reciprocal_unique=sum(abs(rho[,k]-max(rho[,k]))<1e-12)==1 && abs(rho[j,k]-max(rho[,k]))<1e-12 && sum(abs(r$spearman_rho-r$spearman_rho[1])<1e-12)==1)}))
  write.csv(do.call(rbind,rows),file.path(folder,"all_spearman_matches.csv"),row.names=FALSE);write.csv(best,file.path(folder,"best_matches.csv"),row.names=FALSE);write.csv(data.frame(gene=genes[i]),file.path(folder,"genes_used.csv"),row.names=FALSE)
  bests[[m]] <- best; summary[[m]] <- data.frame(method=m,genes=length(i),median_rho=median(rho),median_best=median(best$best_rho),median_gap=median(best$rho_gap),reciprocal_unique=sum(best$reciprocal_unique))
}
write.csv(do.call(rbind,summary),file.path(out,"method_summary.csv"),row.names=FALSE)
agreement <- do.call(rbind,lapply(names(bests),function(a) do.call(rbind,lapply(names(bests),function(b) data.frame(method_a=a,method_b=b,agreement=mean(bests[[a]]$best_match==bests[[b]]$best_match[match(bests[[a]]$sc_cluster,bests[[b]]$sc_cluster)]))))))
write.csv(agreement,file.path(out,"method_agreement.csv"),row.names=FALSE)
comparison <- Reduce(function(a,b) merge(a,b,by="sc_cluster",all=TRUE),lapply(names(bests),function(m){d<-bests[[m]];names(d)[-1]<-paste(m,names(d)[-1],sep=".");d}))
write.csv(comparison,file.path(out,"cluster_comparison.csv"),row.names=FALSE)
writeLines("Correlation tables complete; plots may be regenerated independently.",file.path(out,"TABLES_COMPLETED.txt"))
for(m in selected) plot_results(file.path(out,m),m)
writeLines("Tables and plots complete",file.path(out,"COMPLETED.txt"))
