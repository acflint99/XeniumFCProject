#!/usr/bin/env Rscript
options(bitmapType='cairo')
a <- commandArgs(TRUE)
if(any(!a %in% c('--dry-run','--sc-only','--xenium-only'))) stop('Unknown argument')
if(all(c('--sc-only','--xenium-only') %in% a)) stop('Choose one dataset')
root <- 'outputs/xenium/subcluster_label_troubleshooting/marker_heterogeneity_project_markers_20261215'
paths <- c(xenium='outputs/xenium/vz_rl/nonspatial/relabel_20261210_metadata_only/03_merged/rds/Xenium_VZRL_merged.rds',sc='/data/project/zluo_lab/02_seurat_harmony_res2.5_dims50.rds')
if('--sc-only'%in%a) paths <- paths['sc']; if('--xenium-only'%in%a) paths <- paths['xenium']
for(p in c('Seurat','Matrix','ggplot2','Cairo','here')) if(!requireNamespace(p,quietly=TRUE)) stop('Missing package: ',p)
stopifnot(capabilities('cairo'),all(file.exists(paths)),file.exists('scripts/R/metaneighbor_original_io.R'))
if(any(file.exists(file.path(root,names(paths))))) stop('Output exists; choose a fresh directory or archive existing dataset output')

suppressPackageStartupMessages(library(Seurat)); library(ggplot2)
source(here::here('scripts','R','metaneighbor_original_io.R'))
canonical <- list(UBC=c('EOMES','LMX1A','CALB2','GRM1','HCRTR2','CBLN1','RELN','CACNA2D1'),Purkinje=c('CALB1','SKOR2','FOXP2','RORA','PCP2','ITPR1'),Immune=c('PTPRC','AIF1','CX3CR1','P2RY12','TYROBP','C1QA'),Glia=c('SOX9','SOX2','SLC1A3','FABP7','GFAP','AQP4','HOPX'),GABA=c('GAD1','GAD2','PAX2','SLC32A1'),Immature=c('DCX','STMN2','TUBB3','NEUROD2'),Cycling=c('MKI67','TOP2A','PCNA','CENPF'),RL=c('ATOH1','PAX6','BARHL1'),Granule=c('NEUROD1','GABRA6','ZIC1','ZIC2'),OPC=c('OLIG1','OLIG2','PDGFRA','SOX10','CSPG4'),Vascular=c('PECAM1','CLDN5','VWF','RGS5','PDGFRB'))
# Read only literal marker-list assignments from the project palette. Do not
# execute unrelated plotting helpers or palette initialization.
palette_path <- 'scripts/color_palette.R'
if (!file.exists(palette_path)) stop('Missing project palette: ', palette_path)
read_marker_list <- function(name) {
  expr <- Filter(function(x) is.call(x) && identical(x[[1]], as.name('<-')) &&
    identical(x[[2]], as.name(name)), as.list(parse(palette_path)))
  if(length(expr)!=1L) stop('Expected one marker definition: ',name)
  rhs <- expr[[1]][[3]]
  if(!is.call(rhs) || !identical(rhs[[1]],as.name('list'))) stop('Not a literal list: ',name)
  for(v in as.list(rhs)[-1]) if(!is.call(v) || !identical(v[[1]],as.name('c')) ||
    !all(vapply(as.list(v)[-1],is.character,logical(1)))) stop('Nonliteral marker vector: ',name)
  eval(rhs,envir=baseenv())
}
project <- list()
for(n in c('markers','vz_markers','rl_markers','vz_compact_lineage_markers','vz_other_markers','rl_compact_lineage_markers','rl_other_markers')) {
  z <- read_marker_list(n); names(z) <- paste(n,names(z),sep=': '); project <- c(project,z)
}
# Keep project panels and supplementary canonical panels distinct.
names(canonical) <- paste0('Canonical: ',names(canonical))
programs <- c(project,canonical)

pairs <- rbind(c('EOMES','P2RY12'),c('EOMES','CX3CR1'),c('RELN','P2RY12'),c('EOMES','CALB1'),c('EOMES','FOXP2'),c('CBLN1','GAD1'),c('RELN','FOXP2'),c('EOMES','CBLN1'),c('CALB1','FOXP2'),c('CX3CR1','P2RY12'),c('EOMES','SOX9'),c('EOMES','FABP7'),c('EOMES','MKI67'))
pairs <- rbind(pairs,c('EOMES','CACNA2D1'),c('EOMES','ZIC4'),c('FAT2','LGR4'),c('FAT2','CALB1'),c('LGR4','FOXP4'),c('FAT2','DAB1'),c('CALB1','DAB1'),c('FOXP2','FOXP4'),c('EOMES','SLCO2B1'),c('EOMES','OLFML3'),c('P2RY12','SLCO2B1'),c('P2RY12','OLFML3'))

if('--dry-run'%in%a) {message('Dry run passed; project marker lists parsed');quit(save='no')}
focus <- c('Immature UBCs | Residual','Mature UBCs | Residual','Mature UBCs | VZ','Maturing Purkinjes | RL','Glial Progenitors | VZ','Immature Neurons | VZ','Cycling Cells | Residual','Microglia | Residual')
run <- function(dataset,path){
 out <- file.path(root,dataset); dir.create(out,recursive=TRUE)
 wr <- function(x,n) write.csv(x,file.path(out,paste0(n,'.csv')),row.names=FALSE)
 savefig <- function(p,n,w,h){for(ext in c('pdf','tif')){f <- file.path(out,paste0(n,'.',ext)); if(ext=='pdf') grDevices::cairo_pdf(f,width=w,height=h) else Cairo::CairoTIFF(f,width=w,height=h,units='in',res=600);tryCatch(print(p),finally=dev.off())}}
 obj <- readRDS(path); md <- obj[[]]; stopifnot(identical(rownames(md),colnames(obj)),!anyDuplicated(rownames(md)))
 assay <- if(dataset=='xenium') 'Xenium' else 'RNA'
 branch <- as.character(md$regional_assignment); branch[is.na(branch)|!nzchar(trimws(branch))] <- 'Unassigned'
 group <- if(dataset=='xenium') paste(md$comb_subcluster,branch,sep=' | ') else as.character(md$seurat_clusters)
 stopifnot(!anyNA(group)); sample <- if('orig.ident'%in%names(md)) as.character(md$orig.ident) else rep('unknown',nrow(md)); sample[is.na(sample)] <- 'unknown'
 blocks <- mn_raw_blocks(obj,assay); genes <- intersect(unique(unlist(programs)),Reduce(intersect,lapply(blocks,rownames))); stopifnot(length(genes)>0)
 panel <- data.frame(program=rep(names(programs),lengths(programs)),gene=unlist(programs,use.names=FALSE)); panel$present <- panel$gene%in%genes; panel$source <- ifelse(startsWith(panel$program,'Canonical:'),'supplementary','project');wr(panel,'marker_availability'); wr(data.frame(gene_a=pairs[,1],gene_b=pairs[,2],available=pairs[,1]%in%genes & pairs[,2]%in%genes),'pair_availability'); wr(data.frame(path=normalizePath(palette_path),md5=unname(tools::md5sum(palette_path))),'palette_provenance')
 ids <- rownames(md); counts <- matrix(0L,length(genes),length(ids),dimnames=list(genes,NULL)); lib <- numeric(length(ids)); seen <- integer(length(ids))
 for(block in blocks) for(start in seq.int(1,ncol(block),by=10000L)){b <- block[,start:min(start+9999L,ncol(block)),drop=FALSE];j <- match(colnames(b),ids);stopifnot(!anyNA(j),!anyDuplicated(j));seen[j] <- seen[j]+1L;counts[,j] <- matrix(as.integer(as.matrix(b[genes,,drop=FALSE])),nrow=length(genes));lib[j] <- Matrix::colSums(b)}
 stopifnot(all(seen==1L),all(counts>=0),all(is.finite(lib)))
 xy <- NULL
 if(dataset=='sc' && 'umap'%in%Reductions(obj)){u <- Embeddings(obj,'umap');if(all(ids%in%rownames(u))) xy <- u[ids,1:2,drop=FALSE]}
 # Only use spatial coordinates if explicitly stored in metadata; never substitute UMAP.
 if(dataset=='xenium') for(nm in list(c('x_centroid','y_centroid'),c('x','y'),c('center_x','center_y'))){if(all(nm%in%names(md)) && all(vapply(md[nm],is.numeric,logical(1)))){xy <- as.matrix(md[nm]);break}}
 rm(obj,blocks,block,b);gc()
 qc <- intersect(c('nCount_Xenium','nFeature_Xenium','cell_area','percent_control','nCount_RNA','nFeature_RNA','percent.mt'),names(md))
 info <- data.frame(cell=ids,group=group,sample=sample,library_size=lib,stringsAsFactors=FALSE);for(n in qc) info[[n]] <- md[[n]]
 if('PCW'%in%names(md)) info$PCW <- md$PCW
 if('segmentation_method'%in%names(md)) info$segmentation_method <- md$segmentation_method
 wr(data.frame(path=normalizePath(path),size=file.info(path)$size,mtime=as.character(file.info(path)$mtime),cells=length(ids)),'input_provenance')
 idx <- split(seq_along(ids),group); sampleidx <- split(seq_along(ids),interaction(group,sample,drop=TRUE));
 pair_summary <- function(indices,threshold){res <- lapply(indices,function(j){do.call(rbind,lapply(seq_len(nrow(pairs)),function(k){g <- pairs[k,];if(!all(g%in%genes))return(NULL);x <- counts[g[1],j]>=threshold;y <- counts[g[2],j]>=threshold;n <- length(j);both <- sum(x&y);data.frame(group=group[j[1]],sample=if(length(unique(sample[j]))==1)sample[j[1]] else 'ALL',gene_a=g[1],gene_b=g[2],threshold=threshold,n=n,neither=sum(!x&!y),a_only=sum(x&!y),b_only=sum(!x&y),both=both,pct_both=100*both/n,expected_both_pct=100*mean(x)*mean(y),pct_b_given_a=if(sum(x))100*both/sum(x) else NA_real_)}))});do.call(rbind,res)}
 for(t in c(1L,2L)){wr(pair_summary(idx,t),paste0('pairwise_group_min',t));wr(pair_summary(sampleidx,t),paste0('pairwise_sample_min',t))}
 # Group means use per-cell library normalization, including zero-library cells as zero.
 dots <- do.call(rbind,lapply(idx,function(j){det <- norm <- numeric(length(genes));for(k in seq.int(1,length(j),by=10000L)){jj <- j[k:min(k+9999L,length(j))];m <- counts[,jj,drop=FALSE];det <- det+rowSums(m>0);norm <- norm+rowSums(sweep(m,2,pmax(lib[jj],1)/1e4,'/'))};data.frame(group=group[j[1]],gene=genes,n=length(j),pct=100*det/length(j),mean_normalized=norm/length(j))}));wr(dots,'marker_detection_all_groups')
 dots$z <- ave(log1p(dots$mean_normalized),dots$gene,FUN=function(x) if(sd(x)>0) pmax(-2.5,pmin(2.5,as.numeric(scale(x)))) else rep(0,length(x)))
 dots$gene <- factor(dots$gene,levels=genes)
 selected <- if(dataset=='xenium') grepl('UBC|Purkinje|Glia|Glial|Immune|Microglia|Cycling|Immature Neurons|RL SVZ|RL VZ|Unresolved|OPC|GCs|GCPs',dots$group) else dots$group%in%c('0','1','6','7','8','19','20','23','25','33','36','44','45','56','67')
 plotdot <- function(d,n){d$gene <- factor(as.character(d$gene),levels=unique(as.character(d$gene)));p <- ggplot(d,aes(gene,group,size=pct,color=z))+geom_point()+scale_size_area(max_size=4,limits=c(0,100))+scale_color_gradient2(low='#2166AC',mid='white',high='#B2182B',limits=c(-2.5,2.5))+theme_bw(base_size=10)+theme(axis.text.x=element_text(angle=60,hjust=1))+labs(x=NULL,y=NULL,color='Gene Z',size='% detected');savefig(p,n,max(14,length(unique(d$gene))*.29+4),max(7,length(unique(d$group))*.28+3))}
 panels <- list(canonical=unique(unlist(canonical)),project_broad=project[['markers: UBC']])
 panels$project_broad <- unique(unlist(project[startsWith(names(project),'markers: ')]))
 panels$project_UBC_controls <- unique(unlist(project[grepl('Immature UBC|Mature UBC|: UBC$|Purkinje core|: Maturing Purkinjes$|: Microglia$|RG / cycling glia',names(project))]))
 for(n in names(panels)) {d <- dots[dots$gene%in%panels[[n]],]; if(nrow(d)){plotdot(d[d$group%in%dots$group[selected],],paste0(n,'_markers_focus'));if(dataset=='sc')plotdot(d,paste0(n,'_markers_all70'))}}
 # Program breadth summarized in bounded chunks, separately for each panel.
 breadth <- lapply(names(programs),function(n){g <- intersect(programs[[n]],genes);if(!length(g))return(NULL);do.call(rbind,lapply(idx,function(j){hist <- integer(length(g)+1L);for(k in seq.int(1,length(j),by=10000L)){jj <- j[k:min(k+9999L,length(j))];v <- colSums(counts[g,jj,drop=FALSE]>0);hist <- hist+tabulate(v+1L,nbins=length(hist))};data.frame(group=group[j[1]],program=n,available_genes=length(g),detected_genes=0:length(g),cells=hist,pct=100*hist/length(j))}))})
 wr(do.call(rbind,breadth),'program_detection_breadth')
 # More specific competing programs, excluding shared CBLN1/RELN.
 core <- list(UBC=c('EOMES','CACNA2D1','FAT2','LGR4'),Purkinje=project[['vz_markers: Purkinje core']],Immune=unique(c(project[['vz_markers: Microglia']],canonical[['Canonical: Immune']])))
 wr(data.frame(program=rep(names(core),lengths(core)),gene=unlist(core,use.names=FALSE),present=unlist(core,use.names=FALSE)%in%genes),'core_marker_definitions')
 for(n in names(core)){g <- intersect(core[[n]],genes);info[[paste0(n,'_core')]] <- if(length(g)) {v <- logical(length(ids));for(k in seq.int(1,length(ids),by=10000L)){j <- k:min(k+9999L,length(ids));v[j] <- colSums(counts[g,j,drop=FALSE]>0)>0};v} else NA}
 focusidx <- if(dataset=='xenium') which(group%in%focus | grepl('UBC|Maturing Purkinjes',group)) else which(group%in%c('56','67','0','1','8','19','20','25','45'))
 f <- info[focusidx,,drop=FALSE];f$signature <- paste0('U',as.integer(f$UBC_core),' P',as.integer(f$Purkinje_core),' I',as.integer(f$Immune_core));
 sig <- aggregate(list(cells=rep(1L,nrow(f))),f[c('group','sample','signature')],sum);wr(sig,'signature_by_sample');sg <- aggregate(cells~group+signature,sig,sum);sg$pct <- 100*sg$cells/ave(sg$cells,sg$group,FUN=sum);wr(sg,'signature_by_group')
 savefig(ggplot(sg,aes(group,pct,fill=signature))+geom_col()+coord_flip()+theme_bw()+labs(x=NULL,y='% cells',fill='Detected core programs'),'signature_composition',12,9)
 qcols <- c('library_size',qc); qsum <- do.call(rbind,lapply(split(seq_len(nrow(f)),interaction(f$group,f$signature,drop=TRUE)),function(j) do.call(rbind,lapply(qcols,function(n){v <- f[[n]][j];data.frame(group=f$group[j[1]],signature=f$signature[j[1]],metric=n,n=length(j),median=median(v,na.rm=TRUE),q25=as.numeric(quantile(v,.25,na.rm=TRUE)),q75=as.numeric(quantile(v,.75,na.rm=TRUE)))}))));wr(qsum,'QC_by_signature')
 if('PCW'%in%names(f))wr(aggregate(list(cells=rep(1L,nrow(f))),f[c('group','PCW','signature')],sum),'signature_by_PCW')
 if('segmentation_method'%in%names(f))wr(aggregate(list(cells=rep(1L,nrow(f))),f[c('group','segmentation_method','signature')],sum),'signature_by_segmentation')
 if(!is.null(xy)){f$x <- xy[focusidx,1];f$y <- xy[focusidx,2];if(dataset=='sc'){savefig(ggplot(f,aes(x,y,color=signature))+geom_point(size=.3)+facet_wrap(~group)+coord_fixed()+theme_bw(),'sc_signature_umap',13,10)}else{for(s in unique(f$sample)){d <- f[f$sample==s,];if(nrow(d)<1)next;savefig(ggplot(d,aes(x,y,color=signature))+geom_point(size=.5)+coord_fixed()+scale_y_reverse()+theme_bw()+labs(title=s),paste0('spatial_',match(s,unique(f$sample))),9,8)}}}
 if(is.null(xy)){writeLines('No verified coordinate columns available; spatial plots skipped.',file.path(out,'coordinates_unavailable.txt'))}
 # Export individual marker counts for target populations and controls, not whole transcriptome.
 for(k in seq.int(1,nrow(f),by=10000L)){j <- k:min(k+9999L,nrow(f));write.table(cbind(f[j,,drop=FALSE],as.data.frame(t(counts[,focusidx[j],drop=FALSE]),check.names=FALSE)),file.path(out,'focused_cell_marker_counts.csv'),sep=',',row.names=FALSE,col.names=k==1L,append=k!=1L,qmethod='double')}
 pp <- pair_summary(idx,1L); pp <- pp[pp$group%in%unique(f$group),];pp$pair <- paste(pp$gene_a,pp$gene_b,sep=' + ');long <- rbind(transform(pp,state='Neither',pct=100*neither/n),transform(pp,state='A only',pct=100*a_only/n),transform(pp,state='B only',pct=100*b_only/n),transform(pp,state='Both',pct=100*both/n));pair_names <- unique(long$pair);for(k in seq.int(1,length(pair_names),by=6L)){d <- long[long$pair%in%pair_names[k:min(k+5L,length(pair_names))],];savefig(ggplot(d,aes(group,pct,fill=state))+geom_col()+coord_flip()+facet_wrap(~pair,ncol=2)+theme_bw(base_size=8)+labs(x=NULL,y='% cells'),sprintf('pairwise_coexpression_%02d',1L+(k-1L)%/%6L),16,15)}
 writeLines(c('Complete','Detection is raw count >= threshold; co-detection is not proof of biological coexpression.','Program signatures are descriptive; no cell identities changed.'),file.path(out,'COMPLETED.txt'))
}
for(n in names(paths)){run(n,paths[[n]]);gc()}
