# Number-of-clusters sensitivity with the existing e1071/Mfuzz engine.
# Prediction strength: Tibshirani & Walther (2005), doi:10.1198/106186005X59243.
# This FCM adaptation hardens membership only for the pair agreement statistic.

read_tsv <- function(path) read.delim(if(grepl('\\.gz$',path))gzfile(path) else path,
                                    check.names=FALSE, stringsAsFactors=FALSE)
write_tsv <- function(d,path) {
  dir.create(dirname(path),recursive=TRUE,showWarnings=FALSE)
  if(grepl('\\.gz$',path)){con<-gzfile(path,'wt');on.exit(close(con))}else con<-path
  write.table(d,con,sep='\t',quote=FALSE,row.names=FALSE,na='NA')
}
hard_labels <- function(u) max.col(u,ties.method='first')

# Independent jobs set their own seeds. A single worker needs no socket.
run_fuzzy_jobs <- function(tasks, job, workers, math_file, exports, caller) {
  if (workers <= 1L || length(tasks) < 2L) return(lapply(tasks, job))
  pool <- tryCatch(parallel::makePSOCKcluster(min(workers, length(tasks))),
                   error = function(e) {
                     message("Parallel workers unavailable, continuing serially: ", conditionMessage(e))
                     NULL
                   })
  if (is.null(pool)) return(lapply(tasks, job))
  on.exit(parallel::stopCluster(pool))
  parallel::clusterExport(pool, c("math_file", exports), envir = caller)
  invisible(parallel::clusterEvalQ(pool, source(math_file)))
  parallel::parLapplyLB(pool, tasks, job)
}
canonical_order <- function(centers) order(max.col(centers,ties.method='first'),
  centers[,ncol(centers)], apply(centers,1,function(z)paste(sprintf('%.8f',z),collapse=',')))

fit_multistart <- function(x,k,m,starts,seed,max_iter=500L) {
  best<-NULL; best_obj<-Inf; audit<-vector('list',starts)
  for(s in seq_len(starts)) {
    set.seed(seed+s)
    f<-tryCatch(e1071::cmeans(x,centers=k,m=m,iter.max=max_iter,method='cmeans'),error=function(e)NULL)
    ok<-!is.null(f)&&f$iter<max_iter&&all(is.finite(f$membership))&&all(is.finite(f$centers))
    obj<-if(is.null(f))NA_real_ else sum(f$withinerror)
    audit[[s]]<-data.frame(c=k,start=s,seed=seed+s,converged=ok,objective=obj,
                          iterations=if(is.null(f))NA_integer_ else f$iter)
    if(ok&&obj<best_obj){best<-f;best_obj<-obj}
  }
  if(!is.null(best)) {
    ord<-canonical_order(best$centers)
    best$centers<-best$centers[ord,,drop=FALSE];best$membership<-best$membership[,ord,drop=FALSE]
    ids<-sprintf('C%02d_M%02d',k,seq_len(k))
    rownames(best$centers)<-colnames(best$membership)<-ids
  }
  list(fit=best,seeds=do.call(rbind,audit))
}

cvi <- function(x,f,m=2) {
  k<-nrow(f$centers);n<-nrow(x)
  ds<-as.matrix(dist(f$centers))^2;diag(ds)<-Inf;sep<-min(ds)
  jm<-sum(vapply(seq_len(k),function(j)sum(f$membership[,j]^m*
    rowSums(sweep(x,2,f$centers[j,],'-')^2)),numeric(1)))
  p1<-mean(rowSums(sweep(f$centers,2,colMeans(f$centers),'-')^2))
  p2<-mean(rowSums(sweep(f$centers,2,colMeans(x),'-')^2))
  cc<-cor(t(f$centers));diag(cc)<- -Inf
  mx<-apply(f$membership,1,max);labs<-hard_labels(f$membership)
  list(compactness=jm,xb=if(sep>1e-8)jm/(n*sep)else NA_real_,
       kwon_centers=if(sep>1e-8)(jm+p1)/sep else NA_real_,
       data_mean_variant=if(sep>1e-8)(jm+p2)/sep else NA_real_,
       min_separation2=sep,max_center_cor=max(cc),
       min_hard_size=min(tabulate(labs,nbins=k)),
       min_core_size=min(tabulate(labs[mx>=.4],nbins=k)),n_core=sum(mx>=.4),n_noncore=sum(mx<.4))
}

nearest <- function(x,centers) {
  d<-vapply(seq_len(nrow(centers)),function(j)rowSums(sweep(x,2,centers[j,],'-')^2),numeric(nrow(x)))
  max.col(-d,ties.method='first')
}

# Undefined empty/singleton clusters are NOT assigned a perfect score.
# Every own-cluster must have at least two genes. Failure yields NA for the split.
pair_strength <- function(own,pred,k) {
  stopifnot(length(own)==length(pred),all(own%in%seq_len(k)),all(pred%in%seq_len(k)))
  tab<-table(factor(own,levels=seq_len(k)),factor(pred,levels=seq_len(k)))
  sizes<-rowSums(tab); vals<-rep(NA_real_,k)
  ok<-sizes>=2
  vals[ok]<-rowSums(tab[ok,,drop=FALSE]*(tab[ok,,drop=FALSE]-1))/(sizes[ok]*(sizes[ok]-1))
  list(score=if(all(ok))min(vals)else NA_real_,cluster_scores=vals,min_size=min(sizes))
}

ps_split <- function(x,k,idx,m,starts,seed,max_iter) {
  a<-idx;b<-setdiff(seq_len(nrow(x)),a)
  fa<-fit_multistart(x[a,,drop=FALSE],k,m,starts,seed,max_iter)
  fb<-fit_multistart(x[b,,drop=FALSE],k,m,starts,seed+10000L,max_iter)
  if(is.null(fa$fit)||is.null(fb$fit))return(data.frame(a_to_b=NA_real_,b_to_a=NA_real_,
    symmetric_mean=NA_real_,symmetric_min=NA_real_,valid=FALSE,min_hard_size=NA_integer_,
    converged_a=sum(fa$seeds$converged),converged_b=sum(fb$seeds$converged)))
  ab<-pair_strength(hard_labels(fb$fit$membership),nearest(x[b,,drop=FALSE],fa$fit$centers),k)
  ba<-pair_strength(hard_labels(fa$fit$membership),nearest(x[a,,drop=FALSE],fb$fit$centers),k)
  valid<-is.finite(ab$score)&&is.finite(ba$score)
  data.frame(a_to_b=ab$score,b_to_a=ba$score,symmetric_mean=if(valid)mean(c(ab$score,ba$score))else NA_real_,
    symmetric_min=if(valid)min(ab$score,ba$score)else NA_real_,valid=valid,
    min_hard_size=min(ab$min_size,ba$min_size),converged_a=sum(fa$seeds$converged),converged_b=sum(fb$seeds$converged))
}

select_ps <- function(k,score,valid,threshold) {
  # No silent argmax fallback and no imputation of invalid splits as perfect.
  pass<-k[which(valid&is.finite(score)&score>=threshold)]
  if(length(pass))max(pass)else NA_integer_
}
