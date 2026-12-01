#!/usr/bin/env Rscript
argv<-commandArgs(trailingOnly=TRUE)
script<-sub('^--file=','',grep('^--file=',commandArgs(),value=TRUE)[1])
root<-normalizePath(file.path(dirname(script),'..'),mustWork=TRUE)
repo <- root
root <- normalizePath(argv[1], mustWork=TRUE)
math_file <- file.path(repo,'lib/fuzzy_math.R')
source(math_file)
getarg<-function(k,d){i<-match(k,argv);if(is.na(i))d else argv[i+1]}
workers<-as.integer(getarg('--workers','4'));max_c<-as.integer(getarg('--max-c','24'))
starts<-25L;splits<-20L;split_starts<-5L;m<-2;max_iter<-500L
stopifnot(requireNamespace('e1071',quietly=TRUE),requireNamespace('clue',quietly=TRUE))
d<-read_tsv(file.path(root,'reference/WT_standardized_input.tsv.gz'));genes<-d$gene;x<-as.matrix(d[,-1]);rownames(x)<-genes
stopifnot(ncol(x)==5,!anyDuplicated(genes),all(is.finite(x)),max(abs(rowMeans(x)))<1e-8)
out<-file.path(root,'clusters');cache<-file.path(out,'cache');dir.create(cache,recursive=TRUE,showWarnings=FALSE)
set.seed(20261105);masks<-lapply(seq_len(splits),function(i)sort(sample.int(nrow(x),floor(nrow(x)/2))))
write_tsv(data.frame(gene=genes,do.call(cbind,lapply(masks,function(a)seq_len(nrow(x))%in%a))),file.path(out,'gene_split_masks.tsv.gz'))
job<-function(k){
  z<-fit_multistart(x,k,m,starts,123L+k*1000L,max_iter);if(is.null(z$fit))stop('No converged fit C=',k)
  saveRDS(z$fit,file.path(cache,sprintf('fit_C%02d.rds',k)))
  write_tsv(z$seeds,file.path(cache,sprintf('starts_C%02d.tsv',k)))
  ps<-do.call(rbind,lapply(seq_len(splits),function(s)data.frame(c=k,split=s,
    ps_split(x,k,masks[[s]],m,split_starts,20261105L+k*100000L+s*100L,max_iter))))
  write_tsv(ps,file.path(cache,sprintf('PS_C%02d.tsv',k)))
  good<-all(ps$valid)
  diag<-data.frame(c=k,as.data.frame(cvi(x,z$fit,m)),PS_mean=if(good)mean(ps$symmetric_mean)else NA_real_,
    PS_sd=if(good)sd(ps$symmetric_mean)else NA_real_,valid_splits=sum(ps$valid),converged_starts=sum(z$seeds$converged))
  write_tsv(diag,file.path(cache,sprintf('diagnostics_C%02d.tsv',k)));diag
}
# Fit the declared main resolution first, so downstream work never depends on
# the automatic curve choosing nine. Display IDs are matched after fitting.
message('DEG-conditioned WT input: ',nrow(x),'; fitting C=9 and C=6; full grid C=2:',max_c)
res9<-job(9L);res6<-job(6L)
old<-read_tsv(file.path(root,'parameters/module_label_centers.tsv'))
oldc<-matrix(old$center[order(old$module,old$hour)],nrow=9,byrow=TRUE)
f<-readRDS(file.path(cache,'fit_C09.rds'))
distmat<-vapply(seq_len(9),function(j)rowSums(sweep(f$centers,2,oldc[j,],'-')^2),numeric(9))
# distmat: new rows, old columns. Choose new center for each old module.
ord<-as.integer(clue::solve_LSAP(t(distmat),maximum=FALSE))
f$centers<-f$centers[ord,,drop=FALSE];f$membership<-f$membership[,ord,drop=FALSE]
ids<-sprintf('WT_M%02d',1:9);rownames(f$centers)<-colnames(f$membership)<-ids
write_tsv(data.frame(display_module=ids,new_native_module=sprintf('C09_M%02d',ord),
  center_distance=sqrt(diag(distmat[ord,])),center_correlation=vapply(1:9,function(j)cor(f$centers[j,],oldc[j,]),numeric(1))),
  file.path(out,'C9_display_alignment.tsv'))
saveRDS(f,file.path(out,'C9_main_fit.rds'))
u<-f$membership;h<-hard_labels(u);mu<-apply(u,1,max)
write_tsv(data.frame(gene=genes,u,check.names=FALSE),file.path(out,'C9_memberships.tsv.gz'))
mem<-do.call(rbind,lapply(1:9,function(j)data.frame(gene=genes,module=ids[j],membership=u[,j],hard_assignment=ids[h],core=h==j&mu>=.4)))
write_tsv(mem,file.path(out,'memberships_long.tsv.gz'))
cc<-data.frame(module=rep(ids,each=5),hour=rep(as.numeric(colnames(x)),9),center=as.vector(t(f$centers)))
write_tsv(cc,file.path(out,'centers.tsv'))
write_tsv(data.frame(gene=genes,hard_module=ids[h],max_membership=mu,core=mu>=.4,
  display_module=ifelse(mu>=.4,sub('WT_','',ids[h]),paste0(sub('WT_','',ids[h]),'N'))),file.path(out,'C9_assignments.tsv.gz'))
f6<-readRDS(file.path(cache,'fit_C06.rds'));u6<-f6$membership;h6<-hard_labels(u6);mu6<-apply(u6,1,max)
write_tsv(data.frame(gene=genes,u6,check.names=FALSE),file.path(out,'C6_memberships.tsv.gz'))
write_tsv(data.frame(gene=genes,C6_module=colnames(u6)[h6],C6_max_membership=mu6,C6_core=mu6>=.4,
  C9_module=ids[h],C9_max_membership=mu,C9_core=mu>=.4),file.path(out,'C6_C9_gene_comparison.tsv.gz'))
# Update the DDTW input while preserving normalization and the exact old
# local-subclustering/DDTW/classification machinery.
z<-readRDS(file.path(root,'reference/projected.rds'))
z$vst<-z$vst[genes,,drop=FALSE]
z$means<-lapply(z$means,function(a)a[genes,,drop=FALSE]);z$z<-lapply(z$z,function(a)a[genes,,drop=FALSE])
z$flags<-z$flags[match(genes,z$flags$gene),];z$memberships<-mem;z$centers<-cc
stopifnot(max(abs(z$z$WT-x))<.002)
fout<-file.path(root,'fate');dir.create(fout,recursive=TRUE,showWarnings=FALSE)
saveRDS(z,file.path(fout,'prepared.rds'))
write_tsv(z$meta,file.path(fout,'samples.tsv'))
write_tsv(data.frame(gene=genes,z$z$WT,check.names=FALSE),file.path(fout,'WT_standardized.tsv.gz'))
write_tsv(data.frame(gene=genes,z$z$dof,check.names=FALSE),file.path(fout,'dof_standardized.tsv.gz'))
writeLines('Main C9, comparison C6 and new DDTW inputs ready.',file.path(out,'MAIN_FIT_READY.txt'))
message('Main fits ready; continuing the C curve.')
others<-setdiff(2:max_c,c(6L,9L))
rr <- run_fuzzy_jobs(others, job, workers, math_file,
  c('root','x','m','starts','max_iter','splits','split_starts','masks','cache','job'), environment())
diag<-do.call(rbind,c(list(res6,res9),rr));diag<-diag[order(diag$c),]
write_tsv(diag,file.path(out,'C_selection_diagnostics.tsv'))
ps<-do.call(rbind,lapply(2:max_c,function(k)read_tsv(file.path(cache,sprintf('PS_C%02d.tsv',k)))))
write_tsv(ps,file.path(out,'prediction_strength_splits.tsv'))
write_tsv(data.frame(method=c('declared_main_resolution','largest_C_PS_ge_080','minimum_Xie_Beni','minimum_Kwon'),
  c=c(9,select_ps(diag$c,diag$PS_mean,diag$valid_splits==splits,.8),diag$c[which.min(diag$xb)],diag$c[which.min(diag$kwon_centers)])),
  file.path(out,'C_choices.tsv'))
writeLines(capture.output(sessionInfo()),file.path(out,'sessionInfo.txt'))
writeLines('PASS: fresh fragment-count WT reference and DEG-conditioned fits; server BGI q values retained; full C grid.',file.path(out,'COMPUTE_COMPLETE.txt'))
print(diag[diag$c%in%c(6,9),],row.names=FALSE)
