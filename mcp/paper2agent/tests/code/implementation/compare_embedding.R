# The tools' embedding fit, checks and tables against direct package calls.
args <- commandArgs(trailingOnly=TRUE)
Sys.setenv(P2A_R_PROJECT=args[1])
source(file.path(args[1],'activate.R'))
library(occJSDM)
req <- jsonlite::read_json(args[2],simplifyVector=TRUE)
o <- req$options
same <- function(a,b,what,tol=0) {
  cmp <- all.equal(a,b,tolerance=tol,check.attributes=tol==0)
  if(!isTRUE(cmp)) stop(what,': ',paste(cmp,collapse='; '))
}
set.seed(req$seed)
native <- suppressWarnings(suppressMessages(runOccJSDM(data=readRDS(req$data),
  listParams=list(n_factors=o$listParams$n_factors,embeddingVars=o$listParams$embeddingVars),
  threshold=o$threshold,occCovariates=as.character(o$occCovariates),collCovariates=as.character(o$collCovariates),
  spatCovariates=character(),MCMCparams=o$MCMCparams,summarisedLatentPresences=TRUE)))
fit <- readRDS(req$fit)
stopifnot(identical(fit$infos$coef_prior$type,'grouped'),sum(fit$infos$coef_prior$is_emb)==length(o$listParams$embeddingVars))
fit$infos$execution <- NULL; native$infos$execution <- NULL
for(k in c('results_output','X_psi','X_theta','Tr','infos')) same(fit[[k]],native[[k]],k)
g <- returnGroupedConvergence(native)
# A count that was not assessed is null in the tool's JSON and NA in R.
n_gradients <- if(is.null(req$grouped$n_gradients)) NA_integer_ else as.integer(req$grouped$n_gradients)
stopifnot(identical(req$grouped$verdict,g$verdict),identical(n_gradients,as.integer(g$effect$n_gradients)))
checks <- read.csv(req$checks_csv)
same(checks$value,g$checks$value,'grouped checks',1e-12)
stopifnot(identical(checks$check,g$checks$check),identical(checks$flagged,g$checks$flagged))
share <- read.csv(req$share_csv); direct <- returnEmbeddingShare(native)
stopifnot(identical(share$species,direct$species))
same(as.matrix(share[-1]),as.matrix(direct[-1]),'embedding share',1e-12)
tab <- returnConvergenceDiagnostics(native)
kept <- tab[!(tab$param=='beta_psi' & tab$label1 %in% o$listParams$embeddingVars),]
s <- req$screening
stopifnot(nrow(tab)-nrow(kept)==length(o$listParams$embeddingVars)*length(native$infos$speciesNames),
  s$embedding_rows_left_out==nrow(tab)-nrow(kept),s$total_rows==nrow(kept),
  s$rhat_flagged==sum(is.finite(kept$rhat) & kept$rhat>1.01),s$ess_flagged==sum(is.finite(kept$ess) & kept$ess<400))
cat('Embedding fit, checks and tables match the package\n')
