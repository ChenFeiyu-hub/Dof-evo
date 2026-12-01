#!/usr/bin/env Rscript
argv<-commandArgs(trailingOnly=TRUE)
arg<-function(k){i<-match(paste0('--',k),argv);if(is.na(i)||i==length(argv))stop('Missing --',k);argv[i+1]}
script<-sub('^--file=','',grep('^--file=',commandArgs(),value=TRUE)[1])
root<-normalizePath(file.path(dirname(script),'..'),winslash='/',mustWork=TRUE)
source(file.path(root,'lib/contrasts.R'))
results<-arg('results');variant<-arg('variant')
cfg<-jsonlite::fromJSON(file.path(results,'config.resolved.json'))
stopifnot(variant%in%c('dof_fragments','psr1_source','psr1_unadjusted','psr1_E_only'))
psr<-startsWith(variant,'psr1');control<-if(psr)'C30'else'WT';mutant<-if(psr)'psr1'else'dof'
meta<-read_tsv(file.path(results,'metadata',if(psr)'psr1_samples.tsv'else'dof_samples.tsv'))
if(variant=='psr1_E_only')meta<-meta[meta$header_source=='E_ID',,drop=FALSE]
meta<-meta[order(match(meta$genotype,c(control,mutant)),meta$hour,meta$replicate),]
m<-prepare_design(meta,control,mutant,variant=='psr1_source');meta<-m$meta
raw<-read_tsv(file.path(results,'counts',paste0(if(psr)'psr1_fragments'else variant,'.tsv.gz')))
check(!anyDuplicated(raw$gene),'Duplicate genes')
ct<-as.matrix(raw[,meta$sample,drop=FALSE]);rownames(ct)<-raw$gene
check(all(is.finite(ct))&&all(ct>=0)&&all(ct==round(ct))&&max(ct)<=.Machine$integer.max,'Invalid integer counts')
storage.mode(ct)<-'integer'
nmin<-if(variant=='psr1_E_only')cfg$subset_min_samples else cfg$min_samples
keep<-rowSums(ct>=cfg$min_count)>=nmin
check(sum(keep)>=20,'Too few count-eligible genes')
dest<-file.path(results,'models',variant);dir.create(dest,recursive=TRUE,showWarnings=FALSE)
write_tsv(data.frame(gene=rownames(ct),retained=keep,n_above_min_count=rowSums(ct>=cfg$min_count),
  total_count=rowSums(ct),min_count=cfg$min_count,min_samples=nmin),file.path(dest,'gene_filter.tsv.gz'))
write_tsv(meta,file.path(dest,'samples.tsv'))
write_tsv(data.frame(sample=meta$sample,m$x,check.names=FALSE),file.path(dest,'design.tsv'))
ct<-ct[keep,,drop=FALSE]
message('FIT ',variant,': ',nrow(ct),' genes x ',ncol(ct),' samples; ',ncol(m$x),' coefficients')
dds<-DESeq2::DESeqDataSetFromMatrix(ct,meta,design=m$formula)
workers<-as.integer(Sys.getenv('DOF_WORKERS', as.character(cfg$model_workers)))
parallel<-workers>1&&.Platform$OS.type!='windows'
bp<-if(parallel)BiocParallel::MulticoreParam(workers=workers,RNGseed=cfg$seed)else BiocParallel::SerialParam()
set.seed(cfg$seed)
dds<-DESeq2::DESeq(dds,betaPrior=FALSE,fitType=cfg$fit_type,minReplicatesForReplace=Inf,
  parallel=parallel,BPPARAM=bp,quiet=TRUE)
check(ncol(stats::coef(dds))==ncol(m$x),'Coefficient dimension mismatch')
check(identical(unname(m$x),unname(attr(dds,'modelMatrix'))),'DESeq2 model matrix/order differs from contrast model')
cc<-catalog(m,cfg,control,mutant)
write_tsv(cc$table,file.path(dest,'contrast_definitions.tsv'))
write_tsv(data.frame(coefficient=rownames(cc$vectors),cc$vectors,check.names=FALSE),file.path(dest,'contrast_vectors.tsv'))
message('Export Wald contrasts and unchanged BH families')
w<-wald_table(dds,m,cc,cfg);write_tsv(w,file.path(dest,'wald.tsv.gz'))
write_tsv(omnibus_table(dds,m,cc,control,mutant),file.path(dest,'omnibus.tsv.gz'))
norm<-DESeq2::counts(dds,normalized=TRUE)
write_tsv(data.frame(gene=rownames(norm),norm,check.names=FALSE),file.path(dest,'normalized_counts.tsv.gz'))
write_tsv(data.frame(sample=meta$sample,size_factor=DESeq2::sizeFactors(dds)),file.path(dest,'size_factors.tsv'))
mc<-as.data.frame(S4Vectors::mcols(dds))
cooks<-SummarizedExperiment::assays(dds)[['cooks']]
write_tsv(data.frame(gene=rownames(dds),baseMean=mc$baseMean,dispGeneEst=mc$dispGeneEst,
  dispFit=mc$dispFit,dispersion=mc$dispersion,betaConv=mc$betaConv,
  max_cooks=apply(cooks,1,function(z)if(any(is.finite(z)))max(z[is.finite(z)])else NA_real_)),file.path(dest,'gene_diagnostics.tsv.gz'))
write_tsv(data.frame(gene=rownames(cooks),cooks,check.names=FALSE),file.path(dest,'cooks.tsv.gz'))
message('Independent QC transform; source-adjusted visualization never feeds DESeq2')
qc_tables(dds,m,dest,cfg$fit_type)
save_rds(list(dds=dds,meta=meta,design=m$x,contrasts=cc),file.path(dest,'model.rds'))
writeLines(capture.output(sessionInfo()),file.path(dest,'sessionInfo.txt'))
jsonlite::write_json(list(status='complete',variant=variant,n_samples=ncol(ct),n_genes=nrow(ct),
  model=paste(deparse(m$formula),collapse=' '),rank=qr(m$x)$rank,residual_df=nrow(m$x)-ncol(m$x),
  min_count=cfg$min_count,min_samples=nmin,fit_type=cfg$fit_type,alpha=cfg$alpha,
  abs_lfc_cutoff=NULL,BH_family='experiment/entity/kind across all genes and times within kind',
  no_automatic_sample_exclusion=TRUE,min_replicates_replace='Inf',independent_filtering=FALSE,
  zero_hour='immediately after low-P transfer',replicate_is_pairing_variable=FALSE,
  source_definition=if(m$source)'observed FASTQ-header class; not proven cultivation batch'else NULL,
  DESeq2=as.character(utils::packageVersion('DESeq2'))),file.path(dest,'COMPLETE.json'),pretty=TRUE,auto_unbox=TRUE,null='null')
cat('MODEL COMPLETE:',variant,'\n')
