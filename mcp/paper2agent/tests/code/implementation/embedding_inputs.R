# Small simulated data with an embedding block, and broken variants of them.
args <- commandArgs(trailingOnly=TRUE)
Sys.setenv(P2A_R_PROJECT=args[1])
source(file.path(args[1],'activate.R'))
library(occJSDM)
out <- args[2]
simulate <- function(model,n=60L,S=8L,p_emb=6L,seed=1L) {
  set.seed(seed)
  replicated <- model=='two_stage'
  M <- rep(if(replicated) 2L else 1L,n)
  settings <- list(n=n,S=S,g=2L,M=M,P=1L,K=rep(if(replicated) 2L else 1L,sum(M)),ncov_psi=2L,ncov_theta=1L)
  jsdm <- list(gt=2L,d=1L,ds=0,sigma_b=0.5,sigma_bs=0.5,sigma_ts=0.5,sigma_h=1,sigma_s=0.5,l_s=0.3,
    tau=rep(1,S),useSpatField=FALSE,embedding=list(n_emb=p_emb))
  detection <- if(replicated) list(p=matrix(runif(S,0.3,0.6),1L,S),q=matrix(runif(S,0.01,0.05),1L,S),
    theta0=runif(S,0.02,0.1),theta_baseline=runif(S,0.2,0.5)) else list()
  simulateOccJSDMData(settings,detection,jsdm,model=model)
}
meta <- list()
for(model in c('binary','two_stage')) {
  d <- simulate(model)$data_list
  meta[[model]] <- list(embedding=d$embeddingVars,
    measured=setdiff(grep('^X_psi',names(d$info),value=TRUE),d$embeddingVars),
    collection=if(model=='two_stage') grep('^X_theta',names(d$info),value=TRUE) else character())
  d <- d[intersect(c('info','OTU','traits'),names(d))]
  saveRDS(d,file.path(out,paste0(model,'.rds')))
  if(model=='binary') {
    e <- meta$binary$embedding[1]
    x <- d; x$info[[e]] <- 1; saveRDS(x,file.path(out,'constant.rds'))
    x <- d; x$info[[e]] <- as.character(x$info[[e]]); saveRDS(x,file.path(out,'text.rds'))
    x <- d; x$OTU <- x$OTU[,1,drop=FALSE]; saveRDS(x,file.path(out,'one_species.rds'))
  }
}
jsonlite::write_json(meta,file.path(out,'meta.json'))
