#!/usr/bin/env Rscript
script<-sub('^--file=','',grep('^--file=',commandArgs(),value=TRUE)[1])
root<-normalizePath(file.path(dirname(script),'..'),winslash='/')
source(file.path(root,'lib/mash_math.R')); root<-normalizePath(commandArgs(trailingOnly=TRUE)[1]); f1<-root
cfg<-jsonlite::fromJSON(file.path(f1,'parameters/mash.json'))
z<-read_tab(file.path(f1,'mash_inputs/dof_effects.tsv.gz'))
rr<-read_tab(file.path(f1,'mash_inputs/count_regularity.tsv.gz'))
z<-z[z$eligible&z$gene%in%rr$gene[rr$gaussian_sensitivity_eligible],];z<-z[order(z$gene),]
b<-as.matrix(z[,paste0('b_',c(0,3,6,12,24))]);s<-as.matrix(z[,paste0('se_',c(0,3,6,12,24))])
dimnames(b)<-dimnames(s)<-list(z$gene,paste0('dof_',c(0,3,6,12,24)))
dest<-file.path(root,'mash_single');dir.create(dest,recursive=TRUE,showWarnings=FALSE)
write_tab(z,file.path(dest,'regular_model_input.tsv.gz'))
all<-list()
for(adaptive in c(FALSE,TRUE)) {
  name<-if(adaptive)'regular_dof_only'else'regular_dof_only_fixed'
  message('Fit ',name,'; genes=',nrow(z));fit<-fit_prior(b,s,cfg,adaptive)
  saveRDS(fit,file.path(dest,paste0(name,'.rds')))
  g<-fit$g;k<-1L;rows<-list()
  add<-function(U,k)data.frame(model=name,component=names(g$pi)[k],weight=g$pi[k],
     as.list(setNames(as.vector(t(U)),paste0('u',seq_len(25)))),check.names=FALSE)
  if(g$usepointmass){rows[[k]]<-add(matrix(0,5,5),k);k<-k+1L}
  for(scale in g$grid)for(U in g$Ulist){rows[[k]]<-add(U*scale^2,k);k<-k+1L}
  stopifnot(length(rows)==length(g$pi));all[[name]]<-do.call(rbind,rows)
}
write_tab(do.call(rbind,all),file.path(dest,'fitted_prior_libraries.tsv.gz'))
writeLines(capture.output(sessionInfo()),file.path(dest,'sessionInfo.txt'))
message('Fitted new fragment-count priors; computing validation separately.')
