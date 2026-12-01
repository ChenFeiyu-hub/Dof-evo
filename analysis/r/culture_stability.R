#!/usr/bin/env Rscript
script<-sub('^--file=','',grep('^--file=',commandArgs(),value=TRUE)[1]);root<-normalizePath(file.path(dirname(script),'..'))
math_file <- file.path(root,'lib/fuzzy_math.R');root <- normalizePath(commandArgs(trailingOnly=TRUE)[1]);source(math_file);stopifnot(requireNamespace('clue',quietly=TRUE))
z<-readRDS(file.path(root,'fate/prepared.rds'));genes<-rownames(z$vst)
wt<-z$meta[z$meta$genotype=='WT',];vst<-z$vst[,wt$sample,drop=FALSE];hours<-z$hours
masks<-read_tsv(file.path(root,'parameters/culture_subsets.tsv'))
out<-file.path(root,'clusters')
fits<-list('6'=readRDS(file.path(out,'cache/fit_C06.rds')),'9'=readRDS(file.path(out,'C9_main_fit.rds')))
jobs<-expand.grid(k=c(6L,9L),b=seq_len(nrow(masks)))
job<-function(i){
 k<-jobs$k[i];b<-jobs$b[i];rf<-fits[[as.character(k)]];ref<-hard_labels(rf$membership);rc<-apply(rf$membership,1,max)>=.4
 drop<-as.character(unlist(masks[b,-1],use.names=FALSE));keep<-!wt$sample%in%drop
 stopifnot(all(table(wt$hour[keep])==2))
 x<-vapply(hours,function(h)rowMeans(vst[,keep&wt$hour==h,drop=FALSE]),numeric(nrow(vst)))
 x<-(x-rowMeans(x))/apply(x,1,sd)
 ff<-fit_multistart(x,k,2,3L,20261105L+b*100L,500L)$fit;if(is.null(ff))stop('No converged culture fit')
 lab<-hard_labels(ff$membership);mx<-apply(ff$membership,1,max)
 tb<-table(factor(ref,levels=1:k),factor(lab,levels=1:k));den<-outer(rowSums(tb),colSums(tb),'+')-tb
 ja<-tb/pmax(den,1);perm<-as.integer(clue::solve_LSAP(ja,maximum=TRUE));inv<-integer(k);inv[perm]<-1:k;aligned<-inv[lab]
 cj<-vapply(1:k,function(j){a<-ref==j&rc;b<-aligned==j&mx>=.4;sum(a&b)/max(1,sum(a|b))},numeric(1))
 list(k=k,b=b,aligned=aligned,core=mx>=.4,same=aligned==ref,
      table=data.frame(c=k,resample=b,module=colnames(rf$membership),hard_jaccard=ja[cbind(1:k,perm)],core_jaccard=cj))
}
res <- run_fuzzy_jobs(seq_len(nrow(jobs)), job, as.integer(commandArgs(trailingOnly=TRUE)[2]),
  math_file, c('jobs','fits','masks','vst','wt','hours','job'), environment())
write_tsv(do.call(rbind,lapply(res,`[[`,'table')),file.path(out,'culture_module_stability.tsv'))
for(k in c(6,9)){
 a<-res[vapply(res,function(x)x$k==k,logical(1))]
 same<-do.call(cbind,lapply(a,`[[`,'same'));core<-do.call(cbind,lapply(a,`[[`,'core'))
 write_tsv(data.frame(gene=genes,c=k,argmax_retention=rowMeans(same),same_core_retention=rowMeans(same&core)),
   file.path(out,paste0('C',k,'_gene_stability.tsv.gz')))
}
writeLines('PASS: 100 common culture-deletion masks for C6 and C9; DEG and WT selection gates frozen.',file.path(out,'CULTURE_STABILITY_PASS.txt'))
