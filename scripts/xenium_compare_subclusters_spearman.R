#!/usr/bin/env Rscript
options(bitmapType="cairo")
args <- commandArgs(TRUE)
arg <- function(key, default) {
  v <- args[startsWith(args,paste0(key,"="))]
  if(length(v)>1L) stop("Repeated argument: ",key)
  if(length(v)) sub("^[^=]+=", "", v) else default
}
if(any(!grepl("^--(base|cache|out)=.+$",args) & args!="--dry-run")) stop("Use --base=DIR --cache=FILE --out=NEW_DIR [--dry-run]")
base <- arg("--base","outputs/xenium/sc")
main <- file.path(base,"sc_subcluster_spearman_multimethod_20261214")
cache <- arg("--cache",file.path(main,"pooled_counts.rds"))
out <- arg("--out","outputs/xenium/subcluster_label_troubleshooting/subcluster_self_correlation_20261214")
methods <- c("raw","full_panel","top250","top500","top1000","top2000")
paths <- setNames(c(file.path(main,"raw","genes_used.csv"),file.path(main,"standardized","genes_used.csv"),file.path(base,"sc_subcluster_spearman_varstd_top250","variable-standardized","genes_used.csv"),file.path(main,"variable-standardized","genes_used.csv"),file.path(base,"sc_subcluster_spearman_varstd_top1000","variable-standardized","genes_used.csv"),file.path(base,"sc_subcluster_spearman_varstd_top2000","variable-standardized","genes_used.csv")),methods)
for(p in c(cache,paths)) if(!file.exists(p)||file.info(p)$size<=0) stop("Missing input: ",p)
if(file.exists(out)) stop("Output already exists; choose a new --out directory: ",out)
for(p in c("Cairo","ComplexHeatmap","circlize")) if(!requireNamespace(p,quietly=TRUE)) stop("Missing package: ",p)
if(!capabilities("cairo")) stop("R lacks Cairo support")
if("--dry-run" %in% args) {cat("DRY-RUN PASS: paths and packages checked; no cache loaded\n");quit(save="no")}
z <- readRDS(cache)
stopifnot(identical(z$version,1L))
A <- z$sc$counts; B <- z$xenium$counts
shared <- intersect(rownames(A),rownames(B)); A <- A[shared,,drop=FALSE]; B <- B[shared,,drop=FALSE]
used <- rowSums(A)>0 | rowSums(B)>0
B <- B[used,,drop=FALSE]
stopifnot(all(is.finite(B)),all(B>=0),all(colSums(B)>0),!anyDuplicated(colnames(B)),!anyDuplicated(rownames(B)))
Y <- log1p(sweep(B,2,colSums(B)/1e6,"/"))
sets <- lapply(paths,function(p) read.csv(p,colClasses="character")$gene)
for(m in methods) {g <- sets[[m]]; if(length(g)<3L||anyNA(g)||anyDuplicated(g)||!all(g %in% rownames(Y))) stop("Invalid gene set: ",m)}
stopifnot(setequal(sets$raw,rownames(Y)))
for(n in c(250,500,1000,2000)) stopifnot(length(sets[[paste0("top",n)]])==n)
ubc <- c("Immature UBCs","Immature UBCs 1","Immature UBCs 2","Mature UBCs","Mature UBCs 1","Mature UBCs 2","Mature UBCs 3")
stopifnot(all(ubc %in% colnames(Y)))
rl <- unique(c(ubc,grep("^(RL |.*GCs|.*GCPs|eCN$|Cycling RL)",colnames(Y),value=TRUE)))
glia <- unique(c(ubc,grep("Glia|Glial|OPCs|VZPs|Ependymal|^VZ",colnames(Y),value=TRUE)))
matrices <- lapply(methods,function(m){x <- Y[sets[[m]],,drop=FALSE]; if(m!="raw") {if(any(apply(x,1,sd)<=0)) stop("Constant gene: ",m);x <- t(scale(t(x)))}; r <- cor(x,method="spearman"); if(any(!is.finite(r))) stop("Nonfinite correlation: ",m);r})
names(matrices) <- methods
dir.create(out,recursive=TRUE)
write.csv(z$provenance,file.path(out,"input_provenance.csv"),row.names=FALSE)
write.csv(data.frame(method=methods,genes=lengths(sets),gene_file=unname(paths)),file.path(out,"gene_set_provenance.csv"),row.names=FALSE)
writeLines(c("Log1p CPM over shared detected genes before filtering; standardization across all Xenium groups before subsetting.","Exact cross-platform gene sets reused. Source branch not inferred from labels.","Hierarchical clustering: average linkage on 1-rho. Self matches excluded from neighbor tables."),file.path(out,"settings.txt"))
colors <- circlize::colorRamp2(c(-1,0,1),c("#2166AC","#F7F7F7","#B2182B"))
save_heat <- function(r,stem,title,cluster=FALSE,numbers=FALSE,observed=FALSE){
  n <- nrow(r); w <- max(8,5+n*.24); h <- max(7,4+n*.24)
  hc <- if(cluster) hclust(as.dist(pmax(0,1-r)),method="average") else FALSE
  off <- r[row(r)!=col(r)]; lo <- min(off); hi <- max(off)
  pal <- if(observed && hi>lo) circlize::colorRamp2(c(lo,(lo+hi)/2,hi),c("#FFF7EC","#FC8D59","#990000")) else colors
  draw <- function(){
    ht <- ComplexHeatmap::Heatmap(r,name="rho",col=pal,cluster_rows=hc,cluster_columns=hc,row_dend_reorder=FALSE,column_dend_reorder=FALSE,column_names_rot=55,row_names_gp=grid::gpar(fontsize=9),column_names_gp=grid::gpar(fontsize=9),column_title=title,rect_gp=grid::gpar(col="grey90",lwd=.25),cell_fun=if(numbers) function(j,i,x,y,width,height,fill) grid::grid.text(sprintf("%.2f",r[i,j]),x,y,gp=grid::gpar(fontsize=9,col=if(abs(r[i,j])>.65) "white" else "black")) else NULL)
    ComplexHeatmap::draw(ht,heatmap_legend_side="right")
  }
  for(ext in c("pdf","tif")) {
    dest <- paste0(stem,".",ext); tmp <- tempfile(tmpdir=dirname(dest),fileext=paste0(".",ext))
    if(ext=="pdf") grDevices::cairo_pdf(tmp,width=w,height=h) else Cairo::CairoTIFF(tmp,width=w,height=h,units="in",res=600)
    tryCatch(draw(),finally=grDevices::dev.off())
    if(!file.exists(tmp)||file.info(tmp)$size<=0||!file.rename(tmp,dest)) stop("Failed export: ",dest)
  }
}
all_neighbors <- list()
for(m in methods){
  message("Plotting ",m); r <- matrices[[m]]; folder <- file.path(out,m);dir.create(folder)
  write.csv(r,file.path(folder,"correlation_matrix.csv"));write.csv(data.frame(gene=sets[[m]]),file.path(folder,"genes_used.csv"),row.names=FALSE)
  ranks <- do.call(rbind,lapply(seq_len(nrow(r)),function(i){j <- setdiff(seq_len(ncol(r)),i);j <- j[order(-r[i,j],colnames(r)[j])];data.frame(subcluster=rownames(r)[i],neighbor=colnames(r)[j],rho=r[i,j],rank=seq_along(j))}))
  write.csv(ranks,file.path(folder,"all_neighbors.csv"),row.names=FALSE)
  write.csv(subset(ranks,rank<=5),file.path(folder,"top5_neighbors.csv"),row.names=FALSE)
  write.csv(subset(ranks,subcluster %in% ubc),file.path(folder,"ubc_neighbors.csv"),row.names=FALSE)
  all_neighbors[[m]] <- transform(subset(ranks,rank==1),method=m)
  title <- paste(m,"|",length(sets[[m]]),"genes")
  save_heat(r,file.path(folder,"all_fixed"),title)
  save_heat(r,file.path(folder,"all_clustered"),title,TRUE)
  if(m=="raw") save_heat(r,file.path(folder,"all_observed"),paste(title,"| observed off-diagonal scale"),TRUE,observed=TRUE)
  save_heat(r[ubc,ubc],file.path(folder,"ubc_only"),paste(title,"| UBCs"),numbers=TRUE)
  if(m %in% c("top1000","top2000")) {
    save_heat(r[rl,rl],file.path(folder,"ubc_rl"),paste(title,"| UBC and RL labels"),TRUE)
    save_heat(r[glia,glia],file.path(folder,"ubc_glia_vz"),paste(title,"| UBC and glial/VZ labels"),TRUE)
  }
}
write.csv(do.call(rbind,all_neighbors),file.path(out,"nearest_neighbors_all_methods.csv"),row.names=FALSE)
writeLines("Completed all within-Xenium matrices and figures",file.path(out,"COMPLETED.txt"))
