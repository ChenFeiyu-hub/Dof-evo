#!/usr/bin/env Rscript
# Conditional held-out-gene evaluation. Not held-out-culture validation.
argv <- commandArgs(trailingOnly=TRUE)
getarg <- function(k,d=NULL) { i<-which(argv==paste0('--',k)); if(!length(i)) return(d); argv[i+1] }
script <- sub('^--file=','',commandArgs()[grepl('^--file=',commandArgs())][1])
root <- normalizePath(file.path(dirname(script),'..'),winslash='/')
lib <- Sys.getenv('CRDOF_R_LIB',''); if(nzchar(lib)) .libPaths(c(lib,.libPaths()))
for(p in c('mashr','ashr','jsonlite')) if(!requireNamespace(p,quietly=TRUE)) stop('Missing ',p)
source(file.path(root,'lib/mash_math.R')); root<-normalizePath(argv[1])
cfg <- jsonlite::fromJSON(file.path(root,'parameters/mash.json'))
set.seed(cfg$seed); Sys.setenv(OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1')
z <- read_tab(file.path(root,'mash_inputs/dof_effects.tsv.gz'))
r <- read_tab(file.path(root,'mash_inputs/count_regularity.tsv.gz'))
z <- z[z$eligible & z$gene %in% r$gene[r$gaussian_sensitivity_eligible],]
z <- z[order(z$gene),]; stopifnot(nrow(z)>1000,!anyNA(z$fold),!anyDuplicated(z$gene))
stopifnot(all(vapply(split(z$fold,z$cv_block),function(x)length(unique(x))==1,logical(1))))
dest <- getarg('out',file.path(root,'mash_validation')); dir.create(dest,recursive=TRUE,showWarnings=FALSE)
b <- as.matrix(z[,paste0('b_',c(0,3,6,12,24))]); s <- as.matrix(z[,paste0('se_',c(0,3,6,12,24))])
dimnames(b)<-dimnames(s)<-list(z$gene,paste0('dof_',c(0,3,6,12,24)))
write_tab(z[,c('gene','cv_block','block_mapped','fold')],file.path(dest,'heldout_gene_manifest.tsv.gz'))
rows <- list()
for(f in sort(unique(z$fold))) {
  tr<-z$fold!=f;te<-!tr
  out<-file.path(dest,paste0('fold_',f,'.tsv'))
  # Refit on explicit invocation; no stale checkpoint reuse after code/config edits.
  message('Filtered DOF fold ',f,': ',sum(tr),' train; ',sum(te),' held out')
  ff<-fit_prior(b[tr,,drop=FALSE],s[tr,,drop=FALSE],cfg,FALSE)
  fa<-fit_prior(b[tr,,drop=FALSE],s[tr,,drop=FALSE],cfg,TRUE)
  scores<-c(fixed_covariance=predictive_loglik(b[te,,drop=FALSE],s[te,,drop=FALSE],ff),
            adaptive_covariance=predictive_loglik(b[te,,drop=FALSE],s[te,,drop=FALSE],fa))
  # Five independently learned univariate mixture distributions, same scale grid.
  univ<-0
  for(j in seq_len(5)) {
    bt<-b[tr,j,drop=FALSE];st<-s[tr,j,drop=FALSE]
    mm<-mashr::mash(mashr::mash_set_data(bt,st),list(independent=matrix(1,1,1)),
      grid=cfg$grid,prior='nullbiased',nullweight=10,algorithm.version='Rcpp',outputlevel=1,verbose=FALSE)
    univ<-univ+predictive_loglik(b[te,j,drop=FALSE],s[te,j,drop=FALSE],list(g=ashr::get_fitted_g(mm)))
  }
  scores<-c(independent_times=univ,scores)
  row<-data.frame(fold=f,model=names(scores),train_genes=sum(tr),test_genes=sum(te),
    log_predictive_density=unname(scores),mean_log_predictive_density=unname(scores)/sum(te),
    scope='held-out gene blocks; frozen count effects and SE; not held-out cultures')
  write_tab(row,out);rows[[as.character(f)]]<-row
  message('Fold ',f,' complete')
}
res<-do.call(rbind,rows);write_tab(res,file.path(dest,'filtered_cross_validation.tsv'))
writeLines(capture.output(sessionInfo()),file.path(dest,'R_sessionInfo.txt'))
jsonlite::write_json(list(genes=nrow(z),folds=sort(unique(z$fold)),
  block_separation=TRUE,mapped_fraction=mean(z$block_mapped),
  training_scope='All eligible training genes, no module or prior-gene selection',
  limitation='Full-data normalization, dispersion and standard errors are frozen; gene folds are not independent biological replications.'),
  file.path(dest,'validation_scope.json'),pretty=TRUE,auto_unbox=TRUE)
message('Filtered DOF validation complete')
