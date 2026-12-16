#!/usr/bin/env Rscript
options(bitmapType='cairo')
a <- commandArgs(TRUE)
arg <- function(k,d) {v <- a[startsWith(a,paste0(k,'='))]; if(length(v)>1) stop(k); if(length(v)) sub('^[^=]+=','',v) else d}
base <- 'outputs/xenium/sc'; main <- file.path(base,'sc_subcluster_spearman_multimethod_20261214')
out <- arg('--out','outputs/xenium/subcluster_label_troubleshooting/branch_resolved_spearman_20261214')
input <- arg('--xenium','outputs/xenium/vz_rl/nonspatial/relabel_20261210_metadata_only/03_merged/rds/Xenium_VZRL_merged.rds')
cache <- file.path(main,'pooled_counts.rds')
sets <- c(raw=file.path(main,'raw/genes_used.csv'),full_panel=file.path(main,'standardized/genes_used.csv'),top1000=file.path(base,'sc_subcluster_spearman_varstd_top1000/variable-standardized/genes_used.csv'),top2000=file.path(base,'sc_subcluster_spearman_varstd_top2000/variable-standardized/genes_used.csv'))
mincells <- as.integer(arg('--min-cells','100')); stopifnot(is.finite(mincells),mincells>=1)
if(any(!grepl('^--(out|xenium|min-cells)=.+$',a)&!a%in%c('--dry-run','--plot-only'))) stop('Unknown argument')
plotonly <- '--plot-only'%in%a
for(p in c('Cairo','ComplexHeatmap','circlize','ggplot2','Matrix','SeuratObject','here')) if(!requireNamespace(p,quietly=TRUE)) stop('Missing package: ',p)
stopifnot(capabilities('cairo'))
if(plotonly) {stopifnot(file.exists(file.path(out,'TABLES_COMPLETED.txt')))} else {stopifnot(all(file.exists(c(input,cache,sets))),!file.exists(out))}
if('--dry-run'%in%a) {message('DRY-RUN PASS');quit(save='no')}
write <- function(x,n) write.csv(x,file.path(out,n),row.names=FALSE)
markers <- list(UBC=c('EOMES','LMX1A','CALB2','GRM1','HCRTR2','CBLN1','RELN','CACNA2D1'),RL=c('ATOH1','PAX6','BARHL1'),Granule=c('NEUROD1','GABRA6','ZIC1','ZIC2'),Purkinje=c('CALB1','SKOR2','FOXP2','RORA','PCP2','ITPR1'),Glia=c('SOX9','SOX2','SLC1A3','FABP7','GFAP','AQP4','HOPX'),OPC=c('OLIG1','OLIG2','PDGFRA','SOX10','CSPG4'),GABA=c('GAD1','GAD2','PAX2','SLC32A1'),Immature=c('DCX','STMN2','TUBB3','NEUROD2'),Cycling=c('MKI67','TOP2A','PCNA','CENPF'),Immune=c('PTPRC','AIF1','CX3CR1','P2RY12','TYROBP','C1QA'),Vascular=c('PECAM1','CLDN5','VWF','RGS5','PDGFRB'))
marker <- data.frame(gene=unlist(markers,use.names=FALSE),family=rep(names(markers),lengths(markers)))
if(!plotonly){
  suppressPackageStartupMessages(library(SeuratObject))
  source(here::here('scripts','R','metaneighbor_original_io.R'))
  z <- readRDS(cache); stopifnot(identical(z$version,1L))
  p <- z$provenance[z$provenance$input=='xenium',]; stopifnot(nrow(p)==1,normalizePath(input)==normalizePath(p$path),file.info(input)$size==p$size_bytes,abs(as.numeric(file.info(input)$mtime)-as.numeric(as.POSIXct(p$mtime)))<1)
  obj <- readRDS(input); md <- obj[[]]; ids <- rownames(md); stopifnot(identical(ids,colnames(obj)),!anyDuplicated(ids))
  label <- as.character(md$comb_subcluster); branch <- as.character(md$regional_assignment); branch[is.na(branch)|!nzchar(trimws(branch))] <- 'Unassigned'; stopifnot(!anyNA(label),all(nzchar(label)))
  key <- paste(label,branch,sep=' | '); groups <- sort(unique(key)); gi <- match(key,groups); first <- match(groups,key)
  info <- data.frame(group=groups,subcluster=label[first],branch=branch[first],cells=tabulate(gi,length(groups))); info$included <- info$cells>=mincells
  blocks <- mn_raw_blocks(obj,'Xenium'); genes <- rownames(z$xenium$counts); present <- intersect(marker$gene,rownames(blocks[[1]])); stopifnot(length(present)>0)
  B <- matrix(0,length(genes),length(groups),dimnames=list(genes,groups)); S <- D <- matrix(0,length(present),length(groups),dimnames=list(present,groups)); seen <- integer(length(ids))
  for(block in blocks){
    stopifnot(all(c(genes,present)%in%rownames(block)))
    for(start in seq(1,ncol(block),by=10000L)){
      ix <- start:min(start+9999L,ncol(block)); b <- block[,ix,drop=FALSE]; j <- match(colnames(b),ids); stopifnot(!anyNA(j),!anyDuplicated(j)); seen[j] <- seen[j]+1L
      design <- Matrix::sparseMatrix(i=seq_along(j),j=gi[j],x=1,dims=c(length(j),length(groups)))
      B <- B+as.matrix(b[genes,,drop=FALSE]%*%design)
      m <- b[present,,drop=FALSE]; lib <- Matrix::colSums(b); scale <- ifelse(lib>0,1e4/lib,0)
      S <- S+as.matrix((m%*%Matrix::Diagonal(x=scale))%*%design); D <- D+as.matrix((m>0)%*%design)
    }
  }
  stopifnot(all(seen==1L)); collapsed <- sapply(colnames(z$xenium$counts),function(k) rowSums(B[,info$subcluster==k,drop=FALSE])); stopifnot(setequal(label,colnames(z$xenium$counts)),all(collapsed==z$xenium$counts))
  rm(obj,blocks,md,b,block);gc()
  dir.create(out,recursive=TRUE); write(info,'branch_groups.csv');write(z$provenance,'input_provenance.csv');write(transform(marker,present=gene%in%present),'marker_panel.csv')
  dot <- expand.grid(gene=present,group=groups,stringsAsFactors=FALSE); dot$mean_normalized <- as.vector(sweep(S,2,info$cells,'/'));dot$pct <- as.vector(100*sweep(D,2,info$cells,'/'));dot <- merge(dot,info,by='group');dot <- merge(dot,marker,by='gene');write(dot,'marker_dotplot_values.csv')
  saveRDS(list(counts=B,groups=info,sc=z$sc),file.path(out,'branch_pooled_counts.rds'))
  A <- z$sc$counts; shared <- intersect(rownames(A),rownames(B)); shared <- shared[rowSums(A[shared,,drop=FALSE])+rowSums(B[shared,,drop=FALSE])>0]; norm <- function(x){stopifnot(all(colSums(x)>0));log1p(sweep(x,2,colSums(x)/1e6,'/'))}
  X <- norm(A[shared,,drop=FALSE]); Y <- norm(B[shared,info$included,drop=FALSE]);
  rankpairs <- function(r,self=FALSE){do.call(rbind,lapply(seq_len(nrow(r)),function(i){j <- seq_len(ncol(r));if(self) j <- j[colnames(r)[j]!=rownames(r)[i]];j <- j[order(-r[i,j],colnames(r)[j])];data.frame(query=rownames(r)[i],match=colnames(r)[j],rho=r[i,j],rank=seq_along(j),reciprocal=if(self) NA else abs(r[i,j]-apply(r[,j,drop=FALSE],2,max))<1e-12 & abs(r[i,j]-max(r[i,]))<1e-12)}))}
  for(k in names(sets)){
    g <- read.csv(sets[[k]],colClasses='character')$gene;stopifnot(!anyDuplicated(g),all(g%in%shared));x <- X[g,,drop=FALSE];y <- Y[g,,drop=FALSE]
    keep <- rep(TRUE,length(g));if(k!='raw'){keep <- apply(x,1,sd)>0 & apply(y,1,sd)>0;x <- t(scale(t(x[keep,,drop=FALSE])));y <- t(scale(t(y[keep,,drop=FALSE])))}
    stopifnot(sum(keep)>=3);r <- cor(x,y,method='spearman');s <- cor(y,method='spearman');stopifnot(all(is.finite(r)),all(is.finite(s)))
    f <- file.path(out,k);dir.create(f);write.csv(r,file.path(f,'sc_vs_xenium.csv'));write.csv(s,file.path(f,'xenium_vs_xenium.csv'));write.csv(data.frame(gene=g,used=keep),file.path(f,'genes_used.csv'),row.names=FALSE)
    for(n in c('forward','reverse','self')){d <- switch(n,forward=rankpairs(r),reverse=rankpairs(t(r)),self=rankpairs(s,TRUE));write.csv(d,file.path(f,paste0(n,'_all.csv')),row.names=FALSE); best <- d[d$rank==1,];second <- d[d$rank==2,];best$runner_up <- second$match[match(best$query,second$query)];best$gap <- best$rho-second$rho[match(best$query,second$query)];write.csv(best,file.path(f,paste0(n,'_best.csv')),row.names=FALSE)}
  }
  writeLines('Tables complete',file.path(out,'TABLES_COMPLETED.txt'))
}
savefig <- function(stem,draw,w,h){for(ext in c('pdf','tif')){tmp <- tempfile(tmpdir=dirname(stem),fileext=paste0('.',ext));if(ext=='pdf') grDevices::cairo_pdf(tmp,width=w,height=h) else Cairo::CairoTIFF(tmp,width=w,height=h,units='in',res=600);tryCatch(draw(),finally=grDevices::dev.off());stopifnot(file.info(tmp)$size>0,file.rename(tmp,paste0(stem,'.',ext)))}}
heat <- function(r,stem,title,self=FALSE,numbers=FALSE){hc <- if(self) hclust(as.dist(pmax(1-r,0)),method='average') else TRUE;savefig(stem,function(){ComplexHeatmap::draw(ComplexHeatmap::Heatmap(r,name='rho',col=circlize::colorRamp2(c(-1,0,1),c('#2166AC','white','#B2182B')),cluster_rows=hc,cluster_columns=hc,row_dend_reorder=FALSE,column_dend_reorder=FALSE,column_names_rot=60,row_names_gp=grid::gpar(fontsize=9),column_names_gp=grid::gpar(fontsize=9),column_title=title,cell_fun=if(numbers) function(j,i,x,y,width,height,fill) grid::grid.text(sprintf('%.2f',r[i,j]),x,y,gp=grid::gpar(fontsize=8,col=if(abs(r[i,j])>.65)'white' else 'black')) else NULL))},max(9,6+ncol(r)*.22),max(8,5+nrow(r)*.22))}
for(k in names(sets)){f <- file.path(out,k);r <- as.matrix(read.csv(file.path(f,'sc_vs_xenium.csv'),row.names=1,check.names=FALSE));s <- as.matrix(read.csv(file.path(f,'xenium_vs_xenium.csv'),row.names=1,check.names=FALSE));heat(r,file.path(f,'cross_clustered'),paste(k,'sc vs Xenium'));heat(s,file.path(f,'self_clustered'),paste(k,'within Xenium'),TRUE);u <- grep('UBC',rownames(s));if(length(u)>1) heat(s[u,u,drop=FALSE],file.path(f,'UBC_only'),paste(k,'UBCs'),TRUE,TRUE)}
d <- read.csv(file.path(out,'marker_dotplot_values.csv'));d$scaled <- ave(log1p(d$mean_normalized),d$gene,FUN=function(x){if(sd(x)==0) rep(0,length(x)) else pmax(-2.5,pmin(2.5,as.numeric(scale(x))))});d$gene <- factor(d$gene,levels=marker$gene);d$family <- factor(d$family,levels=names(markers));
plotdot <- function(q,stem){q$group <- factor(q$group,levels=rev(sort(unique(q$group))));p <- ggplot2::ggplot(q,ggplot2::aes(gene,group,size=pct,color=scaled))+ggplot2::geom_point()+ggplot2::facet_grid(.~family,scales='free_x',space='free_x')+ggplot2::scale_size_area(max_size=4,limits=c(0,100),name='% detected')+ggplot2::scale_color_gradient2(low='#2166AC',mid='grey95',high='#B2182B',limits=c(-2.5,2.5),name='Gene Z')+ggplot2::theme_bw(base_size=10)+ggplot2::theme(axis.text.x=ggplot2::element_text(angle=60,hjust=1),strip.text=ggplot2::element_text(size=8))+ggplot2::labs(x=NULL,y=NULL);savefig(file.path(out,stem),function()print(p),max(16,length(unique(q$gene))*.29+5),max(7,length(unique(q$group))*.28+3))}
plotdot(d,'canonical_markers_all'); focus <- grepl('UBC|Purkinje|Glia|Glial|VZP|RL |GCs|GCPs|Immature Neurons|Cycling Cells|Microglia|Immune|Vascular|Unresolved|OPC|MLIs',d$subcluster);plotdot(d[focus,],'canonical_markers_focus');plotdot(d[grepl('UBC|Purkinje|Glia|Glial|RL SVZ|RL VZ',d$subcluster),],'canonical_markers_UBC_controls');writeLines('Complete',file.path(out,'COMPLETED.txt'))
