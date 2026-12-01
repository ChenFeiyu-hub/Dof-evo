#!/usr/bin/env Rscript
# Refit only the WT discovery reference and a common-coordinate WT QC map.
# The returned server B/G/I estimates are not refitted here.
options(stringsAsFactors=FALSE)
script<-sub('^--file=','',grep('^--file=',commandArgs(),value=TRUE)[1])
root<-normalizePath(file.path(dirname(script),'..'),winslash='/')
for(p in c('DESeq2','ashr','jsonlite'))stopifnot(requireNamespace(p,quietly=TRUE))
repo <- root
root <- normalizePath(commandArgs(trailingOnly=TRUE)[1], mustWork=TRUE)
cfg<-jsonlite::fromJSON(file.path(repo,'../config/reference.json'))
source(file.path(repo,'lib/wt_model.R'))
check<-function(x,msg)if(!isTRUE(x))stop(msg,call.=FALSE)
bind<-function(x)do.call(rbind,x)
bh<-function(x){z<-rep(NA_real_,length(x));ok<-is.finite(x);z[ok]<-p.adjust(x[ok],'BH');z}
significant<-function(x,a)is.finite(x)&x<a
cell_design<-function(meta)model.matrix(~0+cell,meta)
rd<-function(p)read.delim(if(grepl('\\.gz$',p))gzfile(p)else p,check.names=FALSE)
wr<-function(d,p){dir.create(dirname(p),recursive=TRUE,showWarnings=FALSE);con<-if(grepl('\\.gz$',p))gzfile(p,'wt')else file(p,'wt');write.table(d,con,sep='\t',quote=FALSE,row.names=FALSE,na='NA');close(con)}
mat<-function(x)data.frame(gene=rownames(x),x,check.names=FALSE)
inp<-root;out<-file.path(root,'reference');dir.create(out,recursive=TRUE,showWarnings=FALSE)
raw<-rd(file.path(inp,'counts/dof_fragments.tsv.gz'));meta<-rd(file.path(inp,'metadata/dof_samples.tsv'))
meta<-meta[order(meta$genotype!='WT',meta$hour,meta$replicate),];rownames(meta)<-meta$sample
meta$cell<-factor(paste(meta$genotype,meta$hour,sep='__'),levels=unlist(lapply(c('WT','dof'),function(g)paste(g,cfg$hours,sep='__'))))
x<-as.matrix(raw[,meta$sample]);rownames(x)<-raw$gene;storage.mode(x)<-'integer'
message('Refitting WT-only discovery from fragment counts')
r<-fit_wt_reference(list(counts=x,meta=meta),cfg,TRUE)
saveRDS(r,file.path(out,'WT_reference.rds'))
wr(r$audit,file.path(out,'selection_audit.tsv.gz'));wr(r$pair,file.path(out,'pairwise_effects.tsv.gz'))
wr(r$windows,file.path(out,'window_effects.tsv.gz'));wr(r$sensitivity,file.path(out,'threshold_sensitivity.tsv'))
wr(mat(r$means),file.path(out,'WT_normalized_means.tsv.gz'))
wr(mat(r$vst),file.path(out,'WT_VST.tsv.gz'))

# Project mutant samples using every ingredient of the newly learned WT-only map.
genes<-rownames(r$dds);xx<-x[genes,,drop=FALSE];wt<-meta$genotype=='WT'
wt_sf<-DESeq2::sizeFactors(r$dds);wt_norm<-r$normalized
geo<-exp(rowMeans(log(xx[,wt,drop=FALSE])))
sf<-DESeq2::estimateSizeFactorsForMatrix(xx,geoMeans=geo)
sf<-sf/median(sf[wt]/wt_sf)
check(max(abs(sf[wt]/wt_sf-1))<1e-10,'WT reference size-factor projection mismatch')
norm<-sweep(xx,2,sf,'/');disp<-DESeq2::dispersionFunction(r$dds)
check(identical(attr(disp,'fitType'),'local'),'Expected local dispersion function')
xg<-sinh(seq(asinh(0),asinh(max(wt_norm)),length.out=1000))[-1]
ig<-1/sqrt(disp(xg)*xg^2+mean(1/wt_sf)*xg)
sp<-splinefun(asinh((xg[-1]+xg[-length(xg)])/2),cumsum(diff(xg)*(ig[-1]+ig[-length(ig)])/2))
h1<-unname(quantile(rowMeans(wt_norm),.95));h2<-unname(quantile(rowMeans(wt_norm),.999))
eta<-(log2(h2)-log2(h1))/(sp(asinh(h2))-sp(asinh(h1)));xi<-log2(h1)-eta*sp(asinh(h1))
vs<-eta*sp(asinh(norm))+xi;dim(vs)<-dim(norm);dimnames(vs)<-dimnames(norm)
error<-max(abs(vs[,wt,drop=FALSE]-r$vst));check(error<1e-8,'Frozen WT VST mismatch')
means<-setNames(lapply(c('WT','dof'),function(g){a<-sapply(cfg$hours,function(h)rowMeans(vs[,meta$genotype==g&meta$hour==h,drop=FALSE]));colnames(a)<-as.character(cfg$hours);a}),c('WT','dof'))
standardize<-function(a){s<-apply(a,1,sd);z<-(a-rowMeans(a))/s;z[!is.finite(s)|s<1e-8,]<-NA_real_;z}
z<-lapply(means,standardize)
outside<-apply(norm[,!wt,drop=FALSE],1,max)>max(wt_norm)
flags<-data.frame(gene=genes,outside_WT_VST_training_max=outside,WT_sd=apply(means$WT,1,sd),dof_sd=apply(means$dof,1,sd))
flags$dof_standardizable<-is.finite(flags$dof_sd)&flags$dof_sd>=1e-8&!outside
wr(flags,file.path(out,'projection_audit.tsv.gz'));wr(mat(vs),file.path(out,'projected_VST_samples.tsv.gz'))
wr(data.frame(sample=meta$sample,genotype=meta$genotype,size_factor=sf),file.path(out,'frozen_reference_size_factors.tsv'))
wr(meta,file.path(out,'samples.tsv'))
for(g in names(z))wr(mat(z[[g]]),file.path(out,paste0(g,'standardized_all.tsv.gz')))
saveRDS(list(vst=vs,means=means,z=z,meta=meta,flags=flags,hours=cfg$hours),file.path(root,'reference/projected.rds'))
jsonlite::write_json(list(WT_count_eligible=length(genes),WT_dynamic_selected=length(r$selected),
                         frozen_projection_error=error,n_outside_training_range=sum(outside),
                         normalization='WT-only geometric means; frozen local WT VST map',DESeq2=as.character(packageVersion('DESeq2'))),
                    file.path(out,'REFERENCE_COMPLETE.json'),pretty=TRUE,auto_unbox=TRUE)

# Both WT groups share a QC transform. Project and biological time remain in the
# model when removing the observed header class for a second QC-only view.
message('Common-coordinate WT/C30 QC from identically counted fragments')
ps<-rd(file.path(inp,'counts/psr1_fragments.tsv.gz'));pm<-rd(file.path(inp,'metadata/psr1_samples.tsv'));pm<-pm[pm$genotype=='C30',]
dm<-meta[wt,];cg<-intersect(raw$gene,ps$gene)
c1<-as.matrix(raw[match(cg,raw$gene),dm$sample]);c2<-as.matrix(ps[match(cg,ps$gene),pm$sample]);cx<-cbind(c1,c2);rownames(cx)<-cg;storage.mode(cx)<-'integer'
cm<-rbind(data.frame(sample=dm$sample,project='E1_WT',hour=dm$hour,replicate=dm$replicate,header_source='E1_unspecified'),
          data.frame(sample=pm$sample,project='E2_C30',hour=pm$hour,replicate=pm$replicate,header_source=pm$header_source))
rownames(cm)<-cm$sample;cm$cell<-factor(paste(cm$project,cm$hour,sep='__'))
cm$illumina<-as.numeric(cm$header_source=='Illumina_ID')
cx<-cx[rowSums(cx>=10)>=3,,drop=FALSE]
dd<-DESeq2::DESeqDataSetFromMatrix(cx,cm,~cell+illumina)
vv<-SummarizedExperiment::assay(DESeq2::varianceStabilizingTransformation(dd,blind=TRUE,fitType='local'))
dx<-model.matrix(~0+cell+illumina,cm);check(qr(dx)$rank==ncol(dx),'WT QC design rank')
cc<-qr.coef(qr(dx),t(vv));sc<-cm$illumina-ave(cm$illumina,cm$cell,FUN=mean)
vadj<-vv-t(outer(sc,cc[nrow(cc),]))
top<-order(apply(vv,1,var),decreasing=TRUE)[seq_len(min(2000,nrow(vv)))];pc<-prcomp(t(vv[top,,drop=FALSE]),scale.=FALSE)
dest<-file.path(root,'controls_QC');dir.create(dest,recursive=TRUE,showWarnings=FALSE)
wr(cm,file.path(dest,'samples.tsv'));wr(data.frame(gene=rownames(vv)[top]),file.path(dest,'pca_selected_genes.tsv'))
wr(mat(vv),file.path(dest,'common_VST.tsv.gz'));wr(mat(vadj),file.path(dest,'source_adjusted_QC_only_VST.tsv.gz'))
score<-rbind(data.frame(cm,view='raw_common_VST',pc$x[,1:4]),data.frame(cm,view='source_adjusted_same_axes',predict(pc,t(vadj[top,,drop=FALSE]))[,1:4]))
wr(score,file.path(dest,'PCA_same_axes.tsv'));wr(data.frame(component=paste0('PC',seq_along(pc$sdev)),variance_fraction=pc$sdev^2/sum(pc$sdev^2)),file.path(dest,'pca_variance.tsv'))
wr(data.frame(sample=colnames(vv),cor(vv),check.names=FALSE),file.path(dest,'sample_correlations.tsv'))
jsonlite::write_json(list(status='complete',genes=nrow(vv),samples=ncol(vv),
                         raw_common_transform=TRUE,source_adjusted_view='QC only, projected on raw PCA axes',
                         experiment_is_confounded_with_batch=TRUE,biological_models_pooled=FALSE),file.path(dest,'QC_COMPLETE.json'),pretty=TRUE,auto_unbox=TRUE)
writeLines(capture.output(sessionInfo()),file.path(out,'sessionInfo.txt'))
message('WT discovery and WT/C30 QC complete')
