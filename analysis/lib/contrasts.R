# Derived from the project's reference 2.1 contrast definitions; source term
# is appended explicitly, with zero weights in every biological contrast.
check <- function(ok,msg) if(!isTRUE(ok)) stop(msg,call.=FALSE)
read_tsv <- function(p) {
  con<-if(grepl('\\.gz$',p))gzfile(p,'rt')else file(p,'rt')
  on.exit(close(con));read.delim(con,check.names=FALSE,stringsAsFactors=FALSE,comment.char='')
}
write_tsv <- function(x,p) {
  dir.create(dirname(p),recursive=TRUE,showWarnings=FALSE);tmp<-paste0(p,'.partial')
  con<-if(grepl('\\.gz$',p))gzfile(tmp,'wt')else file(tmp,'wt')
  tryCatch(write.table(x,con,sep='\t',quote=FALSE,row.names=FALSE,na='NA'),finally=close(con))
  if(file.exists(p))unlink(p);check(file.rename(tmp,p),paste('Cannot finalize',p))
}
save_rds <- function(x,p) {
  tmp<-paste0(p,'.partial');saveRDS(x,tmp)
  if(file.exists(p))unlink(p);check(file.rename(tmp,p),paste('Cannot finalize',p))
}
bh <- function(p) {z<-rep(NA_real_,length(p));ok<-is.finite(p);z[ok]<-p.adjust(p[ok],'BH');z}
adjust_groups <- function(d,p,output) {
  d[[output]]<-NA_real_
  groups<-interaction(d[c('experiment','entity','kind')],drop=TRUE)
  for(i in split(seq_len(nrow(d)),groups))d[[output]][i]<-bh(d[[p]][i])
  d
}

prepare_design <- function(meta,control,mutant,source=FALSE) {
  meta$cell<-factor(paste(meta$genotype,meta$hour,sep='__'),
    levels=unlist(lapply(c(control,mutant),function(g)paste(g,c(0,3,6,12,24),sep='__'))))
  rownames(meta)<-meta$sample
  if(source)meta$header_source<-factor(meta$header_source,levels=c('E_ID','Illumina_ID'))
  formula<-if(source)~0+cell+header_source else ~0+cell
  x<-model.matrix(formula,meta)
  check(qr(x)$rank==ncol(x),'Design is not full rank')
  check(nrow(x)>ncol(x),'No residual degrees of freedom')
  list(meta=meta,x=x,formula=formula,source=source,
       cell_columns=seq_len(nlevels(meta$cell)))
}

catalog <- function(model,cfg,control,mutant) {
  cells<-levels(model$meta$cell);n<-ncol(model$x)
  unit<-function(g,h){v<-numeric(n);v[match(paste(g,h,sep='__'),cells)]<-1;v}
  vectors<-list();rows<-list();exp<-unique(model$meta$experiment)
  add<-function(entity,kind,time,v,description){
    id<-paste(entity,kind,time,sep='|')
    check(!id%in%names(vectors)&&any(v!=0)&&abs(sum(v))<1e-8,'Invalid contrast')
    vectors[[id]]<<-v;rows[[id]]<<-data.frame(id,experiment=exp,entity,kind,time=as.character(time),comparison=description)
  }
  g<-function(h)unit(mutant,h)-unit(control,h)
  add(mutant,'B',0,g(0),'Mutant - own control at 0 h')
  for(h in cfg$hours[-1]){
    add(mutant,'G',h,g(h),'Mutant - own control at the same time')
    add(mutant,'I',h,g(h)-g(0),'G(time) - B')
  }
  for(j in seq_len(length(cfg$hours)-1)){
    a<-cfg$hours[j];b<-cfg$hours[j+1]
    add(mutant,'ADJ',paste(a,b,sep='_'),g(b)-g(a),'Change in genotype contrast between adjacent observations')
  }
  add(mutant,'MEAN','all',Reduce('+',lapply(cfg$hours,g))/length(cfg$hours),'Equal weight over observed times')
  for(w in names(cfg$windows)){
    v<-Reduce('+',lapply(cfg$windows[[w]],g))/length(cfg$windows[[w]])
    add(mutant,'G_WINDOW',w,v,'Equal weight within window')
    add(mutant,'I_WINDOW',w,v-g(0),'Window genotype contrast minus baseline')
  }
  for(geno in c(control,mutant)){
    for(h in cfg$hours[-1])add(geno,'T',h,unit(geno,h)-unit(geno,0),'Within-genotype time minus own 0 h')
    for(w in names(cfg$windows))add(geno,'T_WINDOW',w,
      Reduce('+',lapply(cfg$windows[[w]],function(h)unit(geno,h)))/length(cfg$windows[[w]])-unit(geno,0),
      'Within-genotype equal-weight window minus own 0 h')
  }
  vv<-do.call(cbind,vectors);rownames(vv)<-colnames(model$x)
  list(table=do.call(rbind,rows),vectors=vv)
}

null_design <- function(x,constraints) {
  check(nrow(constraints)==ncol(x),'Constraint dimension mismatch')
  q<-qr(constraints,tol=1e-9);r<-q$rank
  check(r>0&&r<ncol(x),'Invalid constraint rank')
  basis<-qr.Q(q,complete=TRUE)[,seq.int(r+1,ncol(x)),drop=FALSE]
  reduced<-x%*%basis;colnames(reduced)<-paste0('null_',seq_len(ncol(reduced)))
  check(max(abs(crossprod(constraints,basis)))<1e-7,'Nullspace check failed')
  check(qr(reduced)$rank==ncol(reduced),'Reduced model rank failed')
  list(x=reduced,df=r,basis=basis)
}

wald_table <- function(dds,m,cat,cfg) {
  ct<-DESeq2::counts(dds)
  cell_sums<-vapply(levels(m$meta$cell),function(cc)rowSums(ct[,m$meta$cell==cc,drop=FALSE]),numeric(nrow(ct)))
  co<-stats::coef(dds)
  ans<-lapply(seq_len(nrow(cat$table)),function(j){
    v<-cat$vectors[,j];active<-v[m$cell_columns]!=0
    z<-as.data.frame(DESeq2::results(dds,contrast=unname(v),independentFiltering=FALSE,alpha=cfg$alpha))
    zero<-rowSums(cell_sums[,active,drop=FALSE])==0
    anyzero<-rowSums(cell_sums[,active,drop=FALSE]==0)>0
    b<-z$log2FoldChange;s<-z$lfcSE;ok<-!zero&is.finite(b)&is.finite(s)&s>0
    pe<-pb<-rep(NA_real_,length(b));margin<-cfg$equivalence_margin
    pe[ok]<-pmax(pnorm((b[ok]-margin)/s[ok]),pnorm((-b[ok]-margin)/s[ok]))
    pb[ok]<-pmin(1,2*pnorm(-pmax(abs(b[ok])-margin,0)/s[ok]))
    data.frame(gene=rownames(z),cat$table[rep(j,nrow(z)),,drop=FALSE],z,
      coefficient_lfc=as.numeric(co%*%v),ci95_low=b-qnorm(.975)*s,ci95_high=b+qnorm(.975)*s,
      ci90_low=b-qnorm(.95)*s,ci90_high=b+qnorm(.95)*s,
      all_active_cells_zero=zero,any_active_cell_zero=anyzero,p_equivalent=pe,p_beyond_margin=pb,
      row.names=NULL)
  })
  z<-do.call(rbind,ans)
  z<-adjust_groups(z,'pvalue','q_family');z<-adjust_groups(z,'p_equivalent','q_equivalent')
  z<-adjust_groups(z,'p_beyond_margin','q_beyond_margin')
  z$testable<-is.finite(z$log2FoldChange)&is.finite(z$q_family)&!z$all_active_cells_zero
  z$detected<-z$testable&z$q_family<cfg$alpha
  z$direction<-ifelse(!z$testable,'unavailable',ifelse(!z$detected,'not_detected',
     ifelse(z$log2FoldChange>0,'positive',ifelse(z$log2FoldChange<0,'negative','zero'))))
  z
}

omnibus_table <- function(dds,m,cat,control,mutant) {
  defs<-cat$table;specs<-list(
    list(entity=mutant,kind='DYN',cols=which(defs$entity==mutant&defs$kind=='I')),
    list(entity=mutant,kind='ANY',cols=which(defs$entity==mutant&defs$kind%in%c('B','G'))),
    list(entity=control,kind='TIME',cols=which(defs$entity==control&defs$kind=='T')),
    list(entity=mutant,kind='TIME',cols=which(defs$entity==mutant&defs$kind=='T')))
  do.call(rbind,lapply(specs,function(s){
    message('LRT ',s$entity,' ',s$kind)
    nul<-null_design(m$x,cat$vectors[,s$cols,drop=FALSE])
    z<-DESeq2::nbinomLRT(dds,full=m$x,reduced=nul$x,quiet=TRUE)
    r<-as.data.frame(DESeq2::results(z,independentFiltering=FALSE))
    data.frame(gene=rownames(r),experiment=unique(m$meta$experiment),entity=s$entity,kind=s$kind,
      df=nul$df,statistic=r$stat,pvalue=r$pvalue,q_family=bh(r$pvalue),row.names=NULL)
  }))
}

qc_tables <- function(dds,m,dest,fit_type) {
  v<-SummarizedExperiment::assay(DESeq2::varianceStabilizingTransformation(dds,blind=TRUE,fitType=fit_type))
  write_tsv(data.frame(gene=rownames(v),v,check.names=FALSE),file.path(dest,'blind_vst.tsv.gz'))
  top<-order(apply(v,1,var),decreasing=TRUE)[seq_len(min(2000L,nrow(v)))]
  write_tsv(data.frame(gene=rownames(v)[top]),file.path(dest,'pca_selected_genes.tsv'))
  versions<-list(raw_blind_VST=v)
  if(m$source){
    cc<-qr.coef(qr(m$x),t(v));s<-m$x[,ncol(m$x)]
    # Center source within each condition so the arithmetic cell means are unchanged.
    s<-s-ave(s,m$meta$cell,FUN=mean)
    adjusted<-v-t(outer(s,cc[nrow(cc),]))
    versions$source_adjusted_QC_only<-adjusted
    coefr<-as.data.frame(DESeq2::results(dds,contrast=c(rep(0,ncol(m$x)-1),1),independentFiltering=FALSE))
    write_tsv(data.frame(gene=rownames(coefr),coefr,q_source=bh(coefr$pvalue),row.names=NULL),file.path(dest,'header_source_coefficient.tsv.gz'))
  }
  allpc<-allvar<-allpairs<-list()
  for(n in names(versions)){
    z<-versions[[n]]
    p<-prcomp(t(z[top,,drop=FALSE]),scale.=FALSE)
    allpc[[n]]<-data.frame(m$meta,view=n,p$x[,seq_len(min(6,ncol(p$x))),drop=FALSE],row.names=NULL)
    allvar[[n]]<-data.frame(view=n,component=paste0('PC',seq_along(p$sdev)),fraction=p$sdev^2/sum(p$sdev^2))
    pairs<-combn(seq_len(ncol(z)),2)
    pairs<-pairs[,m$meta$cell[pairs[1,]]==m$meta$cell[pairs[2,]],drop=FALSE]
    allpairs[[n]]<-data.frame(view=n,cell=m$meta$cell[pairs[1,]],
      sample1=m$meta$sample[pairs[1,]],sample2=m$meta$sample[pairs[2,]],
      r_all=vapply(seq_len(ncol(pairs)),function(i)cor(z[,pairs[1,i]],z[,pairs[2,i]]),numeric(1)),
      r_top2000=vapply(seq_len(ncol(pairs)),function(i)cor(z[top,pairs[1,i]],z[top,pairs[2,i]]),numeric(1)))
  }
  write_tsv(do.call(rbind,allpc),file.path(dest,'pca.tsv.gz'))
  write_tsv(do.call(rbind,allvar),file.path(dest,'pca_variance.tsv'))
  write_tsv(do.call(rbind,allpairs),file.path(dest,'replicate_correlations.tsv'))
}
