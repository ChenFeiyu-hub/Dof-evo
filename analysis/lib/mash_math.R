# Model primitives. Official mashr inference, with explicit contrast transforms.
options(stringsAsFactors=FALSE)
read_tab<-function(p) {
  x<-read.delim(if(grepl('\\.gz$',p))gzfile(p) else p,check.names=FALSE,stringsAsFactors=FALSE)
  for(nm in names(x))if(is.character(x[[nm]])&&any(!is.na(x[[nm]]))&&
    all(x[[nm]][!is.na(x[[nm]])]%in%c('True','False','TRUE','FALSE')))x[[nm]]<-toupper(x[[nm]])=='TRUE'
  x
}
write_tab<-function(x,p) {
  dir.create(dirname(p),recursive=TRUE,showWarnings=FALSE)
  tmp<-paste0(p,'.tmp');con<-if(grepl('\\.gz$',p))gzfile(tmp,'wt')else file(tmp,'wt')
  write.table(x,con,sep='\t',row.names=FALSE,quote=FALSE,na='NA');close(con)
  if(file.exists(p))unlink(p);stopifnot(file.rename(tmp,p))
}
save_atomic<-function(x,p) {
  dir.create(dirname(p),recursive=TRUE,showWarnings=FALSE);tmp<-paste0(p,'.tmp')
  saveRDS(x,tmp);if(file.exists(p))unlink(p);stopifnot(file.rename(tmp,p))
}
load_cfg<-function(root) jsonlite::fromJSON(file.path(root,'config/analysis.json'))
load_matrix<-function(root,entity,common=FALSE) {
  z<-read_tab(file.path(root,'inputs',paste0(entity,'_effects.tsv.gz')))
  a<-read_tab(file.path(root,'inputs/gene_annotations.tsv.gz'))
  z<-z[z$eligible,,drop=FALSE]
  if(common)z<-z[z$gene%in%a$gene[a$eligible_joint],,drop=FALSE]
  z<-z[order(z$gene),,drop=FALSE]
  b<-as.matrix(z[,paste0('b_',c(0,3,6,12,24))]);s<-as.matrix(z[,paste0('se_',c(0,3,6,12,24))])
  dimnames(b)<-dimnames(s)<-list(z$gene,paste0(entity,'_',c(0,3,6,12,24)))
  stopifnot(all(is.finite(b)),all(is.finite(s)),all(s>0),!anyDuplicated(z$gene))
  list(b=b,s=s,genes=z$gene,fold=z$fold,meta=z)
}
single_contrasts<-function() {
  A<-diag(5);rownames(A)<-c('B_0','G_3','G_6','G_12','G_24')
  for(t in 2:5) {v<-rep(0,5);v[t]<-1;v[1]<- -1;A<-rbind(A,v);rownames(A)[nrow(A)]<-paste0('I_',c(0,3,6,12,24)[t])}
  for(w in c('early','late')) {
    v<-rep(0,5);v[if(w=='early')c(2,3)else c(4,5)]<-.5
    A<-rbind(A,v);rownames(A)[nrow(A)]<-paste0('G_WINDOW_',w)
    v[1]<- -1;A<-rbind(A,v);rownames(A)[nrow(A)]<-paste0('I_WINDOW_',w)
  };A
}
joint_contrasts<-function() {
  a<-single_contrasts();z<-matrix(0,nrow(a),5)
  A<-rbind(cbind(a,z),cbind(z,a));rownames(A)<-c(paste0('dof|',rownames(a)),paste0('psr1|',rownames(a)));A
}
dedup_cov<-function(U) {
  out<-list()
  for(nm in names(U)) {
    u<-(U[[nm]]+t(U[[nm]]))/2;scale<-max(diag(u))
    if(!is.finite(scale)||scale<1e-12)next
    u<-u/scale
    if(!length(out)||!any(vapply(out,function(v)max(abs(u-v))<1e-8,logical(1))))out[[nm]]<-u
  };out
}
candidate_cov<-function(b,s,cfg,adaptive=TRUE) {
  d<-mashr::mash_set_data(b,s);r<-ncol(b)
  U<-mashr::cov_canonical(d)
  # Fixed temporal templates, independent of modules, prior genes and effect significance.
  templates<-list(post0=c(0,1,1,1,1),early=c(0,1,1,0,0),late=c(0,0,0,1,1),early_vs_late=c(0,1,1,-1,-1))
  if(r==5)for(nm in names(templates))U[[paste0('temporal_',nm)]]<-tcrossprod(templates[[nm]])
  if(r==10) {
    for(k in 1:2) {
      ix<-if(k==1)1:5 else 6:10
      uu<-mashr::cov_canonical(mashr::mash_set_data(b[,ix],s[,ix]))
      for(nm in names(templates))uu[[paste0('temporal_',nm)]]<-tcrossprod(templates[[nm]])
      for(nm in names(uu)){v<-matrix(0,10,10);v[ix,ix]<-uu[[nm]];U[[paste0('project',k,'_',nm)]]<-v}
    }
    # Opposite project effects are permitted rather than excluded by a sharing-only prior.
    for(nm in c('persistent',names(templates))) {
      v<-if(nm=='persistent')rep(1,5)else templates[[nm]]
      U[[paste0('opposite_',nm)]]<-tcrossprod(c(v,-v))
    }
  }
  if(adaptive) {
    strong<-which(apply(abs(b/s),1,max)>=cfg$strong_z_for_covariance_candidates)
    if(length(strong)>=max(20,r+1)) {
      pc<-mashr::cov_pca(d,npc=min(cfg$data_driven_components,r),subset=strong)
      names(pc)<-paste0('learned_',names(pc));U<-c(U,pc)
    }
  };dedup_cov(U)
}
fit_prior<-function(b,s,cfg,adaptive=TRUE) {
  U<-candidate_cov(b,s,cfg,adaptive)
  m<-mashr::mash(mashr::mash_set_data(b,s),U,grid=cfg$grid,
    prior='nullbiased',nullweight=10,algorithm.version='Rcpp',outputlevel=1,verbose=FALSE)
  list(g=ashr::get_fitted_g(m),loglik=ashr::get_loglik(m),n=nrow(b),r=ncol(b),adaptive=adaptive,
       covariance_names=names(U))
}
posterior_table<-function(b,s,fit,A,model,cfg) {
  m<-mashr::mash(mashr::mash_set_data(b,s),g=fit$g,fixg=TRUE,A=A,
     algorithm.version='Rcpp',outputlevel=2,output_lfdr=TRUE,verbose=FALSE)
  pm<-ashr::get_pm(m);ps<-ashr::get_psd(m);lf<-ashr::get_lfsr(m)
  raw<-b%*%t(A);rawse<-sqrt((s*s)%*%t(A*A))
  tab<-do.call(rbind,lapply(seq_len(nrow(A)),function(j)data.frame(gene=rownames(b),model=model,
    contrast=rownames(A)[j],raw_effect=raw[,j],raw_SE=rawse[,j],posterior_mean=pm[,j],
    posterior_SD=ps[,j],lfsr=lf[,j],p_negative=m$result$NegativeProb[,j],
    p_zero=m$result$lfdr[,j],p_positive=pmax(0,1-m$result$NegativeProb[,j]-m$result$lfdr[,j]),
    direction_supported=lf[,j]<=cfg$lfsr_threshold,
    posterior_direction=ifelse(abs(m$result$NegativeProb[,j]-(1-m$result$NegativeProb[,j]-m$result$lfdr[,j]))<1e-12,
      'none',ifelse(m$result$NegativeProb[,j]>
      1-m$result$NegativeProb[,j]-m$result$lfdr[,j],'negative','positive')))))
  # Posterior SD is not a frequentist SE and mean +/- 1.96 SD is not a mixture quantile.
  tab
}
predictive_loglik<-function(b,s,fit) {
  d<-mashr::mash_set_data(b,s)
  m<-mashr::mash(d,g=fit$g,fixg=TRUE,outputlevel=1,verbose=FALSE)
  as.numeric(ashr::get_loglik(m))
}
wilson<-function(k,n,z=qnorm(.975)) {
  p<-k/n;den<-1+z*z/n
  half<-z*sqrt(p*(1-p)/n+z*z/(4*n*n))/den
  center<-(p+z*z/(2*n))/den
  cbind(lower=pmax(0,center-half),upper=pmin(1,center+half))
}
sample_pair<-function(b,s,fit,A,genes,cfg,seed,root) {
  stopifnot(nrow(A)==2,ncol(A)==ncol(b))
  if(!exists('stable_pair_draws',mode='function'))source(file.path(root,'R/stable_posterior.R'))
  draws<-stable_pair_draws(b,s,fit,A,genes,cfg,seed)
  v<-draws$samples;x<-matrix(v[,1,],nrow=nrow(b));y<-matrix(v[,2,],nrow=nrow(b))
  eps<-cfg$numerical_zero_tolerance
  counts<-cbind(both_positive=rowSums(x>eps&y>eps),both_negative=rowSums(x< -eps&y< -eps),
    dof_positive_psr1_negative=rowSums(x>eps&y< -eps),dof_negative_psr1_positive=rowSums(x< -eps&y>eps))
  p<-counts/cfg$posterior_samples
  out<-data.frame(gene=genes,p)
  for(j in seq_len(ncol(counts))) {
    ci<-wilson(counts[,j],cfg$posterior_samples)
    out[[paste0(colnames(p)[j],'_MC_low')]]<-ci[,1]
    out[[paste0(colnames(p)[j],'_MC_high')]]<-ci[,2]
  }
  out$p_both_negative_beyond_margin<-rowMeans(x< -cfg$practical_effect_margin&y< -cfg$practical_effect_margin)
  out$p_both_positive_beyond_margin<-rowMeans(x>cfg$practical_effect_margin&y>cfg$practical_effect_margin)
  out$dof_q025<-apply(x,1,quantile,.025);out$dof_q975<-apply(x,1,quantile,.975)
  out$psr1_q025<-apply(y,1,quantile,.025);out$psr1_q975<-apply(y,1,quantile,.975)
  out$posterior_draws<-cfg$posterior_samples
  out<-cbind(out,as.data.frame(draws$analytic))
  out$dof_MC_p_negative<-rowMeans(x< -eps)
  out$psr1_MC_p_negative<-rowMeans(y< -eps)
  out$sampler<-'latent Gaussian conditioning; mashr fitted prior unchanged'
  out
}
