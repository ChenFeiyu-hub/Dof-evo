#!/usr/bin/env Rscript
# WT-anchored fate divergence: the author's original 5b hierarchy and DDTW.
args<-commandArgs(trailingOnly=TRUE);root<-if(length(args))normalizePath(args[1],mustWork=TRUE)else normalizePath('.')
for(p in c('e1071','clue'))stopifnot(requireNamespace(p,quietly=TRUE))
source(file.path(dirname(sub('^--file=','',grep('^--file=',commandArgs(),value=TRUE)[1])),'../lib/trajectory_math.R'),encoding='UTF-8')
COST_PARAMS<-list(w_shape=.5,w_amp=.3,w_phase=.2,interp_points=100L,dtw_window=NULL,derivative_method='central')
CLASSIFY_THRESHOLDS<-list(shape=.15,amp=.15,phase=.25)
ALGORITHM_SEED<-123L;WT_CORE_CUTOFF<-.4;MEMBERSHIP_CUTOFF<-.5
out<-file.path(root,'fate');z<-readRDS(file.path(out,'prepared.rds'))
hours<-z$hours;modules<-sort(unique(z$memberships$module));m<-2
write_tsv<-function(d,name){p<-file.path(out,name);if(grepl('\\.gz$',name)){con<-gzfile(p,'wt');on.exit(close(con))}else con<-p;write.table(d,con,sep='\t',quote=FALSE,row.names=FALSE,na='NA')}
fit_one<-function(x,c,seed){set.seed(seed);f<-e1071::cmeans(x,centers=c,method='cmeans',m=m,iter.max=1000);if(f$iter>=1000)stop('Unconverged Mfuzz fit');f}
fate<-function(a,b)classify_fate_hierarchical(a,b[1],b[2])
metrics<-function(w,d)calc_ddtw_metrics(w,d,hours)
label<-function(v,thresholds=CLASSIFY_THRESHOLDS)classify_fate_hierarchical(v$shape_dist,v$amp_dist,v$phase_dist,thresholds$shape,thresholds$amp,thresholds$phase)
get_labels<-function(f,parent){sapply(seq_len(nrow(f$centers)),function(k)label(metrics(parent,f$centers[k,])))}
gene_labels<-function(f,labels){k<-max.col(f$membership,ties.method='first');v<-f$membership[cbind(seq_along(k),k)];labels[k]}
all_summary<-all_genes<-all_curves<-all_scan<-all_membership<-all_seed<-all_resample<-all_threshold<-list()
fits<-list();idx<-0L
for(id in modules){
  message('Module ',id)
  u<-z$memberships[z$memberships$module==id,];core<-sort(u$gene[u$core & u$hard_assignment==id & u$membership>=WT_CORE_CUTOFF])
  valid<-z$flags$dof_standardizable[match(core,z$flags$gene)];genes<-core[valid]
  x<-z$z$dof[genes,,drop=FALSE];parent<-z$centers$center[match(paste(id,hours),paste(z$centers$module,z$centers$hour))]
  stopifnot(length(genes)>=20,all(is.finite(x)))
  # Exact legacy PP-XB/Kwon decision rule. The numerical iteration limit is
  # increased from cmeans' default 100 to 1000 to avoid incomplete solutions.
  selected<-find_optimal_c_unified(x,2:8,m,pipeline_type='subcluster',prominence_threshold=.1,smoothing_span=.5)
  f<-fit_one(x,selected$optimal_c,ALGORITHM_SEED)
  # Deterministic display IDs; sorting does not change any membership or center.
  ord<-order(max.col(f$centers,ties.method='first'),f$centers[,5],f$centers[,1]);f$centers<-f$centers[ord,,drop=FALSE];f$membership<-f$membership[,ord,drop=FALSE]
  ids<-paste0(id,'_S',sprintf('%02d',seq_len(nrow(f$centers))));colnames(f$membership)<-rownames(f$centers)<-ids
  labs<-get_labels(f,parent);assigned<-max.col(f$membership,ties.method='first');mu<-f$membership[cbind(seq_along(genes),assigned)]
  gl<-gene_labels(f,labs)
  gd<-data.frame(module=id,gene=core,WT_membership=u$membership[match(core,u$gene)],dof_subcluster=NA_character_,dof_membership=NA_real_,fate='Not_evaluable',primary_denominator=TRUE)
  ii<-match(genes,core);gd$dof_subcluster[ii]<-ids[assigned];gd$dof_membership[ii]<-mu;gd$fate[ii]<-gl
  all_genes[[id]]<-gd
  all_scan[[id]]<-data.frame(module=id,c=selected$c_range,kwon=selected$kwon_values,xb=selected$xb_values,selected=selected$c_range==selected$optimal_c,selection_method=selected$selection_method,at_boundary=selected$at_boundary,scan_stopped_empty_core=selected$empty_cluster_detected)
  all_membership[[id]]<-do.call(rbind,lapply(seq_along(ids),function(k)data.frame(module=id,gene=genes,subcluster=ids[k],membership=f$membership[,k])))
  sm<-list();cr<-list()
  for(k in seq_along(ids)){
    v<-metrics(parent,f$centers[k,]);w<-f$membership[,k]^m
    matched<-as.numeric(crossprod(w,z$z$WT[genes,,drop=FALSE])/sum(w));vm<-metrics(matched,f$centers[k,])
    hard<-genes[assigned==k&mu>=.5]
    sm[[k]]<-data.frame(module=id,subcluster=ids[k],fate=labs[k],n_WT_core=length(core),n_assigned=length(hard),n_highest_membership=sum(assigned==k),
      proportion_of_WT_core=length(hard)/length(core),m=m,c=selected$optimal_c,iterations=f$iter,
      shape=v$shape_dist,span=v$amp_dist,phase=v$phase_dist,composite=v$cost,pearson=v$pearson_r,WT_span=v$range_A,dof_span=v$range_B,
      matched_WT_fate=label(vm),matched_WT_shape=vm$shape_dist,matched_WT_span=vm$amp_dist,matched_WT_phase=vm$phase_dist,
      matched_WT_composite=vm$cost)
    cr[[k]]<-data.frame(module=id,subcluster=ids[k],hour=hours,WT_parent=parent,dof_center=as.numeric(f$centers[k,]),matched_WT_center=matched,
      n_assigned=length(hard),fate=labs[k])
  }
  all_summary[[id]]<-do.call(rbind,sm);all_curves[[id]]<-do.call(rbind,cr)
  fits[[id]]<-list(fit=f,genes=genes,parent=parent,selection=selected)
  # Conditional diagnostics. No new test, p value or optimised threshold.
  seed_list<-123L+seq_len(20)
  all_seed[[id]]<-do.call(rbind,lapply(seed_list,function(seed){ff<-fit_one(x,nrow(f$centers),seed);ll<-get_labels(ff,parent);gg<-gene_labels(ff,ll)
    jac<-sapply(seq_len(nrow(f$centers)),function(a)sapply(seq_len(nrow(ff$centers)),function(b){aa<-which(f$membership[,a]>=.5);bb<-which(ff$membership[,b]>=.5);length(intersect(aa,bb))/max(1,length(union(aa,bb)))}))
    # rows: alternate fit; columns: primary fit.
    match<-as.integer(clue::solve_LSAP(t(jac),maximum=TRUE))
    data.frame(module=id,seed=seed,subcluster=ids,core_jaccard=jac[cbind(match,seq_along(ids))],fate_agrees=ll[match]==labs,gene_fate_agreement=mean(gg==gl),iterations=ff$iter)
  }))
  mut_meta<-z$meta[z$meta$genotype=='dof',];grid<-expand.grid(rep(list(1:3),length(hours)));set.seed(526)
  masks<-sample.int(nrow(grid),30,replace=FALSE)
  all_resample[[id]]<-do.call(rbind,lapply(seq_along(masks),function(b){
    keep<-unlist(lapply(seq_along(hours),function(h)which(mut_meta$hour==hours[h])[-as.integer(grid[masks[b],h])]))
    vm<-sapply(hours,function(h)rowMeans(z$vst[genes,mut_meta$sample[intersect(keep,which(mut_meta$hour==h))],drop=FALSE]))
    ss<-apply(vm,1,sd);ok<-is.finite(ss)&ss>=1e-8
    xx<-(vm[ok,,drop=FALSE]-rowMeans(vm[ok,,drop=FALSE]))/ss[ok]
    ff<-fit_one(xx,nrow(f$centers),123L);ll<-get_labels(ff,parent)
    gg<-rep('Not_evaluable',length(genes));gg[ok]<-gene_labels(ff,ll)
    data.frame(module=id,resample=b,gene=genes,primary_fate=gl,resampled_fate=gg,agrees=gg==gl,WT_reference_fixed=TRUE)
  }))
  rules<-data.frame(rule=c('primary','legacy_script_amp_012','shape_012','shape_018','span_018','phase_020','phase_030'),shape=c(.15,.15,.12,.18,.15,.15,.15),amp=c(.15,.12,.15,.15,.18,.15,.15),phase=c(.25,.25,.25,.25,.25,.2,.3))
  all_threshold[[id]]<-do.call(rbind,lapply(seq_len(nrow(rules)),function(j){r<-rules[j,];ss<-all_summary[[id]]
    ll<-mapply(function(a,b,c)classify_fate_hierarchical(a,b,c,r$shape,r$amp,r$phase),ss$shape,ss$span,ss$phase)
    data.frame(module=id,rule=r$rule,subcluster=ids,n_assigned=ss$n_assigned,fate=ll,shape_threshold=r$shape,span_threshold=r$amp,phase_threshold=r$phase)
  }))
  message('Finished ',id,': ',nrow(f$centers),' subclusters; assigned ',sum(mu>=.5),' / ',length(core))
}
bind<-function(a)do.call(rbind,a)
genes<-bind(all_genes);summary<-bind(all_summary);resample<-bind(all_resample)
stab<-aggregate(agrees~module+gene,resample,mean);names(stab)[3]<-'conditional_resample_fate_agreement'
genes$conditional_resample_fate_agreement<-stab$conditional_resample_fate_agreement[match(paste(genes$module,genes$gene),paste(stab$module,stab$gene))]
prior<-read.delim(file.path(root,'parameters','phosphate.tsv'),check.names=FALSE,stringsAsFactors=FALSE)
genes$local_membership_below_0p5 <- !is.na(genes$dof_membership) & genes$dof_membership < MEMBERSHIP_CUTOFF
genes$prior_symbol<-prior$prior_symbol[match(genes$gene,prior$gene)]
for(x in list(c('subcluster_summary.tsv','summary'),c('gene_fates.tsv.gz','genes')))write_tsv(get(x[2]),x[1])
write_tsv(bind(all_curves),'centroid_trajectories.tsv');write_tsv(bind(all_scan),'c_selection.tsv');write_tsv(bind(all_membership),'local_memberships.tsv.gz')
write_tsv(bind(all_seed),'seed_stability.tsv');write_tsv(resample,'sample_resampling_gene_fates.tsv.gz');write_tsv(bind(all_threshold),'threshold_sensitivity.tsv')
levels<-c('Conserved','Shape_Diverged','Amp_Altered','Phase_Shifted','Unassigned','Not_evaluable')
counts<-as.data.frame(table(module=factor(genes$module,levels=modules),fate=factor(genes$fate,levels=levels)));names(counts)[3]<-'n'
denom<-table(genes$module);counts$n_WT_core<-as.integer(denom[as.character(counts$module)]);counts$fraction<-counts$n/counts$n_WT_core
write_tsv(counts,'fate_counts.tsv');write_tsv(genes[!is.na(genes$prior_symbol),],'phosphate_prior_fate_context.tsv')
lists<-file.path(out,'gene_lists');dir.create(lists,showWarnings=FALSE)
for(id in modules){dir.create(file.path(lists,id),showWarnings=FALSE);g<-genes[genes$module==id,]
  writeLines(sort(g$gene),file.path(lists,id,'WT_core_all.txt'))
  for(l in levels)writeLines(sort(g$gene[g$fate==l]),file.path(lists,id,paste0(l,'.txt')))
  writeLines(sort(g$gene[g$fate%in%c('Shape_Diverged','Amp_Altered','Phase_Shifted')]),file.path(lists,id,'Nonconserved_combined.txt'))
  for(s in unique(na.omit(g$dof_subcluster)))writeLines(sort(g$gene[g$dof_subcluster%in%s&!g$fate%in%c('Unassigned','Not_evaluable')]),file.path(lists,id,paste0(s,'.txt')))
}
saveRDS(fits,file.path(out,'local_fits.rds'))
writeLines(capture.output(sessionInfo()),file.path(out,'sessionInfo_compute.txt'))
completion<-list(status='PASS',WT_modules=length(modules),WT_core_genes=nrow(genes),local_subclusters=nrow(summary),
  m=m,primary_seed=123,WT_core_cutoff=WT_CORE_CUTOFF,local_membership_cutoff=MEMBERSHIP_CUTOFF,DDTW_interpolation=100,shape_threshold=.15,span_threshold=.15,phase_threshold=.25,
  sample_resamples=30,alternative_seeds=20,WT_refitted=FALSE,conservation_is_descriptive=TRUE,
  scope='Subcluster-centroid labels inherited by core members; not individual-gene tests')
write_tsv(data.frame(parameter=names(completion),value=unlist(completion)),'COMPUTE_COMPLETE.tsv')
message('PASS all ',length(modules),' frozen DEG-conditioned WT modules (expanded cores) processed.')
