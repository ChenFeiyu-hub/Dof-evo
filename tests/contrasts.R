argv <- commandArgs(FALSE)
entry <- sub('^--file=', '', grep('^--file=', argv, value=TRUE)[1])
repo <- normalizePath(file.path(dirname(entry),'..'))
source(file.path(repo,'analysis/lib/contrasts.R'))
meta <- read_tsv(file.path(repo,'config/samples.tsv'))
meta <- meta[meta$project=='psr1',]
meta$experiment <- 'E2'
m <- prepare_design(meta,'C30','psr1',TRUE)
cfg <- list(hours=c(0,3,6,12,24),windows=list(early=c(3,6),late=c(12,24)))
contrasts <- catalog(m,cfg,'C30','psr1')
v <- contrasts$vectors
stopifnot(ncol(m$x)==11,qr(m$x)$rank==11,nrow(m$x)-ncol(m$x)==19,all(v[11,]==0))
for (h in cfg$hours[-1]) {
  stopifnot(max(abs(v[,paste0('psr1|G|',h)]-v[,'psr1|B|0']-v[,paste0('psr1|I|',h)]))<1e-12)
}
stopifnot(max(abs(v[,'psr1|I_WINDOW|late']-(v[,'psr1|I|12']+v[,'psr1|I|24'])/2))<1e-12)
n <- null_design(m$x,v[,contrasts$table$kind=='I'])
stopifnot(n$df==4,ncol(n$x)==7,qr(cbind(n$x,m$x[,11]))$rank==ncol(n$x))
b <- seq_len(11); b2 <- b; b2[11] <- 10000
stopifnot(max(abs(crossprod(v,b)-crossprod(v,b2)))==0,!any(grepl('replicate',colnames(m$x))))
me <- prepare_design(meta[meta$header_source=='E_ID',],'C30','psr1',FALSE)
stopifnot(all(table(me$meta$cell)==2),qr(me$x)$rank==10)
source(file.path(repo,'analysis/lib/trajectory_math.R'))
COST_PARAMS <- list(w_shape=.5,w_amp=.3,w_phase=.2,interp_points=100,dtw_window=NULL,derivative_method='central')
x <- c(-1,-.3,.2,.7,1)
d <- calc_ddtw_metrics(x,x,cfg$hours)
stopifnot(d$shape_dist==0,d$amp_dist==0,d$phase_dist==0,d$cost==0)
cat("PASS design, window identities, nested source adjustment and DDTW identity\n")

