# Updated window-level mashr on the frozen current count-model estimates.
# B and GL have a 2x2 gene-specific sampling covariance; IL is derived, not
# treated as an independent third observation. DOF and PSR1 are fit separately.
args<-commandArgs(trailingOnly=TRUE)
f<-sub('^--file=','',commandArgs()[grepl('^--file=',commandArgs())][1])
root<-normalizePath(args[1],mustWork=TRUE)
lib<-Sys.getenv('CRDOF_R_LIB','')
if(nzchar(lib)).libPaths(c(strsplit(lib,.Platform$path.sep,fixed=TRUE)[[1]],.libPaths()))
for(p in c('mashr','ashr','jsonlite'))if(!requireNamespace(p,quietly=TRUE))stop('Missing ',p)
read<-function(n)read.delim(gzfile(file.path(root,'mash_inputs',n)),check.names=FALSE)
yes<-function(x)tolower(as.character(x))=='true'
write<-function(x,p){con<-gzfile(p,'wt');write.table(x,con,sep='\t',row.names=FALSE,quote=FALSE,na='NA');close(con)}
set.seed(20261109)
tab<-list(dof=read('dof_window_effects.tsv.gz'),psr1=read('psr1_window_effects.tsv.gz'))
common<-sort(Reduce(intersect,lapply(tab,function(z)z$gene[yes(z$eligible)])))
stopifnot(length(common)>1000)
dir.create(file.path(root,'mash_window'),recursive=TRUE,showWarnings=FALSE)
A<-rbind(B=c(1,0),GL=c(0,1),IL=c(-1,1))
grid<-c(.05,.1,.2,.4,.8,1.6,3.2,6.4,12.8,25.6,51.2)
meta<-list();libraries<-list();tables<-list()
for(entity in names(tab))for(adaptive in c(TRUE,FALSE)) {
  z<-tab[[entity]][match(common,tab[[entity]]$gene),]
  b<-as.matrix(z[,c('log2FoldChange_B','log2FoldChange_GL')])
  s<-as.matrix(z[,c('lfcSE_B','lfcSE_GL')])
  dimnames(b)<-dimnames(s)<-list(z$gene,c('B','GL'))
  V<-array(0,c(2,2,nrow(z)));V[1,1,]<-V[2,2,]<-1
  V[1,2,]<-V[2,1,]<-z$sampling_cor_B_GL
  # Collapse numerical roundoff in the disjoint-cell DOF design only.
  if(max(abs(z$sampling_cor_B_GL))<1e-10)V<-diag(2)
  algo<-if(length(dim(V))==2)'Rcpp'else'R'
  d<-mashr::mash_set_data(b,s,V=V)
  U<-mashr::cov_canonical(d);U$opposite<-tcrossprod(c(1,-1))
  strong<-which(apply(abs(b/s),1,max)>=3)
  if(adaptive&&length(strong)>=20){
    pc<-mashr::cov_pca(d,npc=2,subset=strong);names(pc)<-paste0('learned_',names(pc));U<-c(U,pc)
  }
  clean<-list()
  for(nm in names(U)){
    u<-(U[[nm]]+t(U[[nm]]))/2;u<-u/max(diag(u))
    if(!length(clean)||!any(vapply(clean,function(a)max(abs(a-u))<1e-8,logical(1))))clean[[nm]]<-u
  }
  name<-paste(entity,if(adaptive)'adaptive'else'canonical',sep='_')
  message('FIT ',name,': ',nrow(z),' genes, ',length(clean),' covariance templates')
  fit<-mashr::mash(d,clean,grid=grid,prior='nullbiased',nullweight=10,
    algorithm.version=algo,outputlevel=1,verbose=FALSE)
  g<-ashr::get_fitted_g(fit)
  post<-mashr::mash(d,g=g,fixg=TRUE,A=A,algorithm.version=algo,outputlevel=2,output_lfdr=TRUE,verbose=FALSE)
  pm<-ashr::get_pm(post);sd<-ashr::get_psd(post);lf<-ashr::get_lfsr(post)
  tables[[name]]<-do.call(rbind,lapply(1:3,function(j)data.frame(gene=z$gene,entity=entity,variant=if(adaptive)'adaptive'else'canonical',
    contrast=rownames(A)[j],posterior_mean=pm[,j],posterior_SD=sd[,j],lfsr=lf[,j],
    p_negative=post$result$NegativeProb[,j],p_zero=post$result$lfdr[,j],
    p_positive=pmax(0,1-post$result$NegativeProb[,j]-post$result$lfdr[,j]))))
  k<-1L;rr<-list()
  add<-function(u,k)data.frame(model=name,component=k,weight=g$pi[k],u11=u[1,1],u12=u[1,2],u21=u[2,1],u22=u[2,2])
  if(g$usepointmass){rr[[k]]<-add(matrix(0,2,2),k);k<-k+1L}
  for(scale in g$grid)for(u in g$Ulist){rr[[k]]<-add(u*scale^2,k);k<-k+1L}
  stopifnot(k-1L==length(g$pi))
  libraries[[name]]<-do.call(rbind,rr)
  saveRDS(list(g=g,genes=z$gene,U_names=names(clean),A=A),file.path(root,'mash_window',paste0(name,'.rds')))
  meta[[name]]<-list(genes=nrow(z),templates=names(clean),loglik=as.numeric(ashr::get_loglik(fit)),
    max_error_correlation=max(abs(z$sampling_cor_B_GL)),algorithm=algo)
}
write(do.call(rbind,tables),file.path(root,'mash_window/native_posteriors.tsv.gz'))
write(do.call(rbind,libraries),file.path(root,'mash_window/fitted_prior_library.tsv.gz'))
write.table(data.frame(gene=common),file.path(root,'mash_window/common_model_genes.tsv'),sep='\t',row.names=FALSE,quote=FALSE)
jsonlite::write_json(list(PASS=TRUE,models=meta,packages=lapply(c('mashr','ashr'),function(p)as.character(packageVersion(p))),
  input='Current dof_fragments and 30-library psr1_source',basis=c('B','GL'),derived='IL=GL-B',
  sampling_covariance='(SE_B^2+SE_GL^2-SE_IL^2)/2 for each gene',joint_model=FALSE,
  common_regular_gene_count=length(common),margin=log2(1.5),canonical_sensitivity=TRUE),
  file.path(root,'mash_window/fit.json'),pretty=TRUE,auto_unbox=TRUE)
writeLines(capture.output(sessionInfo()),file.path(root,'mash_window/sessionInfo.txt'))
message('Window-level mashr fits complete')
