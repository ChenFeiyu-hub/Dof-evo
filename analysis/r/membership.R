#!/usr/bin/env Rscript
# Non-GO threshold sensitivity. Primary inputs are frozen; all outputs are isolated.
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)>=2L)
mode <- args[1]; root <- normalizePath(args[2],mustWork=TRUE)
workers <- if(length(args)>=3L)as.integer(args[3])else 4L
stopifnot(mode %in% c('stability','fate','curves'),workers>=1)
script <- sub('^--file=', '', grep('^--file=', commandArgs(), value=TRUE)[1])
math_dir <- normalizePath(file.path(dirname(script), '..', 'lib'), mustWork=TRUE)
for(p in c('e1071','clue')) if(!requireNamespace(p,quietly=TRUE)) stop('Missing package: ',p)
source(file.path(math_dir, 'fuzzy_math.R'))
source(file.path(math_dir, 'trajectory_math.R'))
# Byte compilation preserves the original DDTW formulas and path tie rules.
for(nm in c('dtw_core','calc_derivative','calc_path_deviation','calc_ddtw_metrics'))
  assign(nm,compiler::cmpfun(get(nm)))
COST_PARAMS <- list(w_shape=.5,w_amp=.3,w_phase=.2,interp_points=100L,
                    dtw_window=NULL,derivative_method='central')
CLASSIFY_THRESHOLDS <- list(shape=.15,amp=.15,phase=.25)
ALGORITHM_SEED <- 123L; MEMBERSHIP_CUTOFF <- .5
thresholds <- c(.3,.4,.5)
z <- readRDS(file.path(root,'fate/prepared.rds'))
ref <- readRDS(file.path(root,'clusters/C9_main_fit.rds'))
genes <- rownames(ref$membership); modules <- colnames(ref$membership)
stopifnot(identical(genes,rownames(z$vst)),length(modules)==9L)
hard <- max.col(ref$membership,ties.method='first'); mx <- apply(ref$membership,1,max)
stopifnot(!any(apply(ref$membership,1,function(u)sum(u==max(u))>1L)))
for(j in 1:9)stopifnot(max(abs(ref$membership[,j]-z$memberships$membership[z$memberships$module==modules[j]]))<1e-12)
out <- file.path(root,'membership'); hours <- z$hours
dir.create(file.path(out,'logs'),recursive=TRUE,showWarnings=FALSE)
write_out <- function(d,name)write_tsv(d,file.path(out,name))
metric <- function(w,d)calc_ddtw_metrics(w,d,hours)
label <- function(v)classify_fate_hierarchical(v$shape_dist,v$amp_dist,v$phase_dist,.15,.15,.25)
center_labels <- function(f,parent)vapply(seq_len(nrow(f$centers)),function(k)label(metric(parent,f$centers[k,])),character(1))
fit_one <- function(x,k,seed){set.seed(seed);f<-e1071::cmeans(x,centers=k,m=2,method='cmeans',iter.max=1000)
  if(f$iter>=1000||any(!is.finite(f$membership)))stop('Unconverged or invalid local fit');f}
pool <- function(items,fun,exports){
  if(workers <= 1L) return(lapply(items, fun))
  cl <- tryCatch(parallel::makePSOCKcluster(min(workers,length(items))),
                 error=function(e) {message('Continuing serially: ',conditionMessage(e)); NULL})
  if(is.null(cl)) return(lapply(items,fun))
  on.exit(parallel::stopCluster(cl))
  parallel::clusterExport(cl,c('math_dir'),envir=.GlobalEnv)
  invisible(parallel::clusterEvalQ(cl,{
    source(file.path(math_dir,'fuzzy_math.R')); source(file.path(math_dir,'trajectory_math.R'))
    for(nm in c('dtw_core','calc_derivative','calc_path_deviation','calc_ddtw_metrics'))
      assign(nm,compiler::cmpfun(get(nm)))
  }))
  parallel::clusterExport(cl,exports,envir=.GlobalEnv)
  parallel::parLapplyLB(cl,items,fun)
}

if(mode=='stability'){
  masks<-read_tsv(file.path(root,'parameters/culture_subsets.tsv'))
  wt<-z$meta[z$meta$genotype=='WT',];vst<-z$vst[,wt$sample,drop=FALSE]
  job<-function(b){
    drop<-as.character(unlist(masks[b,-1],use.names=FALSE));keep<-!wt$sample%in%drop
    stopifnot(all(table(wt$hour[keep])==2))
    x<-vapply(hours,function(h)rowMeans(vst[,keep&wt$hour==h,drop=FALSE]),numeric(nrow(vst)))
    x<-(x-rowMeans(x))/apply(x,1,sd)
    q<-fit_multistart(x,9L,2,3L,20261105L+b*100L,500L)
    if(is.null(q$fit))stop('No converged WT resample: ',b)
    f<-q$fit; lab<-max.col(f$membership,ties.method='first'); mu<-apply(f$membership,1,max)
    tab<-table(factor(hard,levels=1:9),factor(lab,levels=1:9))
    jac<-tab/pmax(outer(rowSums(tab),colSums(tab),'+')-tab,1)
    perm<-as.integer(clue::solve_LSAP(jac,maximum=TRUE));inv<-integer(9);inv[perm]<-1:9
    al<-inv[lab]
    g<-data.frame(resample=b,gene=genes,reference_module=modules[hard],
                  resampled_module=modules[al],resampled_max_membership=mu,same_module=al==hard)
    rows<-list();k<-0L
    for(t in thresholds)for(j in 1:9){
      a<-hard==j&mx>=t; bb<-al==j&mu>=t;k<-k+1L
      rows[[k]]<-data.frame(threshold=t,module=modules[j],resample=b,
        n_reference=sum(a),n_resampled=sum(bb),intersection=sum(a&bb),union=sum(a|bb),
        core_jaccard=sum(a&bb)/max(1,sum(a|bb)),
        same_module_retention=mean(al[a]==j),same_core_retention=mean(bb[a]))
    }
    message('WT resample ',b,' complete')
    list(genes=g,modules=do.call(rbind,rows),audit=data.frame(resample=b,q$seeds))
  }
  r<-pool(seq_len(nrow(masks)),job,c('masks','wt','vst','hours','ref','hard','mx','modules','genes','thresholds','job'))
  write_out(do.call(rbind,lapply(r,`[[`,'genes')),'WT_resample_assignments.tsv.gz')
  write_out(do.call(rbind,lapply(r,`[[`,'modules')),'WT_core_stability_replicates.tsv')
  write_out(do.call(rbind,lapply(r,`[[`,'audit')),'WT_fit_convergence.tsv')
  message('PASS 100 matched WT culture-deletion replicates across all three thresholds')
}

if(mode=='fate'){
  history<-readRDS(file.path(root,'fate/local_fits.rds'))
  jobs<-expand.grid(module=modules,threshold=thresholds,stringsAsFactors=FALSE)
  job<-function(i){
    id<-jobs$module[i];t<-jobs$threshold[i];ix<-match(id,modules)
    core<-sort(genes[hard==ix&mx>=t]);ok<-z$flags$dof_standardizable[match(core,z$flags$gene)]
    gg<-core[ok];x<-z$z$dof[gg,,drop=FALSE]
    parent<-z$centers$center[match(paste(id,hours),paste(z$centers$module,z$centers$hour))]
    stopifnot(length(gg)>=20,all(is.finite(x)))
    selection_log<-capture.output(sel<-find_optimal_c_unified(x,2:8,2,pipeline_type='subcluster',prominence_threshold=.1,smoothing_span=.5))
    writeLines(selection_log,file.path(out,'logs',sprintf('fate_mu%02d_%s_selection.txt',round(t*100),id)))
    f<-fit_one(x,sel$optimal_c,123L)
    ord<-order(max.col(f$centers,ties.method='first'),f$centers[,5],f$centers[,1])
    f$centers<-f$centers[ord,,drop=FALSE];f$membership<-f$membership[,ord,drop=FALSE]
    ids<-paste0(id,'_S',sprintf('%02d',seq_len(nrow(f$centers))))
    rownames(f$centers)<-colnames(f$membership)<-ids
    labs<-center_labels(f,parent);al<-max.col(f$membership,ties.method='first')
    local_mu<-f$membership[cbind(seq_along(gg),al)];inherited<-labs[al]
    historical_error<-NA_real_
    if(t==.4){
      h<-history[[id]]
      stopifnot(identical(gg,h$genes),identical(dim(f$centers),dim(h$fit$centers)))
      historical_error<-max(abs(f$centers-h$fit$centers),abs(f$membership-h$fit$membership))
      if(historical_error>1e-9)stop('Historical fit mismatch: ',id,' threshold ',t,' error ',historical_error)
    }
    primary<-data.frame(threshold=t,module=id,gene=gg,WT_membership=mx[match(gg,genes)],
      subcluster=ids[al],local_membership=local_mu,local_high=local_mu>=.5,
      inherited_fate=inherited,nonconserved=inherited!='Conserved')
    sg<-list();cv<-list()
    for(k in seq_along(ids)){
      v<-metric(parent,f$centers[k,]);q<-al==k
      sg[[k]]<-data.frame(threshold=t,module=id,subcluster=ids[k],fate=labs[k],n=sum(q),
        n_local_high=sum(q&local_mu>=.5),shape=v$shape_dist,span=v$amp_dist,phase=v$phase_dist,
        c=sel$optimal_c,selection_method=sel$selection_method,at_boundary=sel$at_boundary)
      cv[[k]]<-data.frame(threshold=t,module=id,subcluster=ids[k],hour=hours,
        WT_parent=parent,dof_center=as.numeric(f$centers[k,]),fate=labs[k])
    }
    seedrows<-lapply(124:143,function(seed){
      ff<-fit_one(x,nrow(f$centers),seed);ll<-center_labels(ff,parent)
      aa<-max.col(ff$membership,ties.method='first');rr<-ll[aa]
      data.frame(threshold=t,module=id,seed=seed,
        inherited_exact_agreement=mean(rr==inherited),
        inherited_binary_agreement=mean((rr=='Conserved')==(inherited=='Conserved')),
        nonconserved_fraction=mean(rr!='Conserved'))
    })
    mm<-z$meta[z$meta$genotype=='dof',];grid<-expand.grid(rep(list(1:3),length(hours)))
    set.seed(526);masks<-sample.int(nrow(grid),30,replace=FALSE)
    rr<-lapply(seq_along(masks),function(b){
      drops<-vapply(seq_along(hours),function(h)mm$sample[which(mm$hour==hours[h])[as.integer(grid[masks[b],h])]],character(1))
      keep<-!mm$sample%in%drops
      vm<-sapply(hours,function(h)rowMeans(z$vst[gg,mm$sample[keep&mm$hour==h],drop=FALSE]))
      sd<-apply(vm,1,stats::sd);valid<-is.finite(sd)&sd>=1e-8
      xx<-(vm[valid,,drop=FALSE]-rowMeans(vm[valid,,drop=FALSE]))/sd[valid]
      ff<-fit_one(xx,nrow(f$centers),123L);ll<-center_labels(ff,parent)
      aa<-max.col(ff$membership,ties.method='first');new<-rep('Not_evaluable',length(gg));new[valid]<-ll[aa]
      data.frame(threshold=t,module=id,resample=b,gene=gg,primary_fate=inherited,
        resampled_fate=new,evaluable=valid,exact_agreement=valid&new==inherited,
        binary_agreement=valid&((new=='Conserved')==(inherited=='Conserved')))
    })
    sm<-data.frame(threshold=t,module=id,n_core=length(core),n_evaluable=length(gg),
      n_not_evaluable=sum(!ok),n_local_high=sum(local_mu>=.5),c=sel$optimal_c,
      n_nonconserved=sum(inherited!='Conserved'),nonconserved_fraction=mean(inherited!='Conserved'),
      selected_c_at_boundary=sel$at_boundary,historical_fit_max_error=historical_error)
    saveRDS(list(fit=f,genes=gg,parent=parent,selection=sel),
            file.path(out,sprintf('fate_mu%02d_%s.rds',round(t*100),id)))
    message('Fate mu=',t,' ',id,': n=',length(gg),' k=',sel$optimal_c,' complete')
    list(primary=primary,summary=sm,subclusters=do.call(rbind,sg),curves=do.call(rbind,cv),
         seeds=do.call(rbind,seedrows),resamples=do.call(rbind,rr))
  }
  r<-pool(seq_len(nrow(jobs)),job,c('jobs','z','history','ref','genes','modules','hard','mx','hours',
    'out','COST_PARAMS','CLASSIFY_THRESHOLDS','ALGORITHM_SEED','MEMBERSHIP_CUTOFF',
    'metric','label','center_labels','fit_one','job'))
  for(nm in c('primary','summary','subclusters','curves','seeds','resamples'))
    write_out(do.call(rbind,lapply(r,`[[`,nm)),paste0('fate_',nm,if(nm%in%c('primary','resamples'))'.tsv.gz'else'.tsv'))
  message('PASS 27 local fits; mu 0.4 reproduces the primary fit')
}

if(mode=='curves'){
  selected<-which(mx>=.3)
  job<-function(ii){
    a<-lapply(ii,function(i){
      if(!z$flags$dof_standardizable[match(genes[i],z$flags$gene)])return(data.frame(gene=genes[i],module=modules[hard[i]],paired_fate='Not_evaluable',parent_fate='Not_evaluable',paired_shape=NA_real_,paired_span=NA_real_,paired_phase=NA_real_))
      v<-metric(z$z$WT[genes[i],],z$z$dof[genes[i],])
      w<-metric(ref$centers[hard[i],],z$z$dof[genes[i],])
      data.frame(gene=genes[i],module=modules[hard[i]],paired_fate=label(v),parent_fate=label(w),
                  paired_shape=v$shape_dist,paired_span=v$amp_dist,paired_phase=v$phase_dist)
    });message('Individual curves ',min(ii),'..',max(ii),' complete');do.call(rbind,a)
  }
  chunks<-split(selected,ceiling(seq_along(selected)/100))
  r<-pool(chunks,job,c('z','ref','genes','modules','hard','mx','hours','COST_PARAMS','CLASSIFY_THRESHOLDS',
                      'ALGORITHM_SEED','MEMBERSHIP_CUTOFF','metric','label','job'))
  write_out(do.call(rbind,r),'individual_curve_metrics.tsv.gz')
  message('PASS independent gene-curve labels computed once, unchanged across core thresholds')
}
writeLines(capture.output(sessionInfo()),file.path(out,'logs',paste0(mode,'_sessionInfo.txt')))
writeLines(paste('PASS',mode,format(Sys.time(),tz='UTC',usetz=TRUE)),file.path(out,paste0(toupper(mode),'_COMPLETE.txt')))
