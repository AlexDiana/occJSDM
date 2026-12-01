# Checks that fits without embedding columns draw exactly the random numbers
# they drew before the measured covariates and the embedding were given latent
# traits of their own. Fits five small simulated data sets with the package
# loaded from --lib and saves the whole of results_output$jsdm_output of each
# (B, A, C, the spatial Bs, As, Cs, the scales, the factors, everything the
# fit keeps of the coefficient block) and infos$covariate_group:
#   1. fixed_binary: a binary fit under the fixed prior (spatial, with traits,
#      as the tier-1 fixture),
#   2. grouped_occupancy: a grouped fit of model type "occupancy" with
#      embedding columns,
#   3. grouped_binary: a grouped binary fit with embedding columns (with the
#      scale moves),
#   4. grouped_no_embedding: a grouped binary fit with no embedding columns:
#      b_prior = "grouped", no embeddingVars, all six columns of a fixture
#      with 4 measured and 2 embedding columns as ordinary covariates,
#   5. fixed_lattrait: fit 1 with n_lattrait = 2 set by hand,
#   6. grouped_no_embedding_spatial: fit 4 with a spatial term (the
#      coordinates Xs.1 and Xs.2, 8 support points), added after the
#      whole-branch review so that the spatial latent traits of a grouped fit
#      without embedding columns are compared too.
# Run against a library built from 140cf85 (before the split) and one built
# from this branch, 1, 4, 5 and 6 must be identical and 2 and 3 must differ: they
# are the fits with embedding columns, which now have the split.
#
# Usage: Rscript --vanilla identity.R --lib PATH --out FILE
# The simulator calls are copied from tests/testthat/helper-fixtures.R and
# tests/testthat/helper-grouped-prior.R.

Sys.setenv(RCPP_PARALLEL_NUM_THREADS = "1", OMP_NUM_THREADS = "1",
           VECLIB_MAXIMUM_THREADS = "1")
args <- commandArgs(trailingOnly = TRUE)
arg <- function(name) {
  i <- match(paste0("--", name), args)
  if (is.na(i)) stop("missing --", name)
  args[i + 1L]
}
lib <- normalizePath(arg("lib"), mustWork = TRUE)
out <- arg("out")
library(occJSDM, lib.loc = lib)
if (normalizePath(dirname(system.file(package = "occJSDM"))) != lib)
  stop("occJSDM was not loaded from ", lib)
RcppParallel::setThreadOptions(numThreads = 1)

MCMC <- list(nchain = 2, nburn = 20, niter = 20, nthin = 1)

# From helper-fixtures.R: simulate_fixture() and fit_fixture().
simulate_fixture <- function(model = "two_stage", n = 40L, S = 4L, M = 2L, P = 1L, K = 2L,
                             g = 2L, gt = 2L, d = 2L, useSpatField = TRUE, seed = 1L) {
  set.seed(seed)
  M_vec <- if (model %in% c("occupancy", "two_stage")) rep(M, n) else rep(1L, n)
  N     <- sum(M_vec)
  K_vec <- if (model == "two_stage") rep(K, N * P) else rep(1L, N * P)
  datasettings <- list(n = n, S = S, g = g, M = M_vec, P = P, K = K_vec,
                       ncov_psi = 2L, ncov_theta = 1L)
  jsdmParams <- list(gt = gt, d = d, ds = 0,
                     sigma_b = 0.5, sigma_bs = 0.5, sigma_ts = 0.5,
                     sigma_h = 1, sigma_s = 0.5, l_s = 0.3,
                     tau = rep(1, S), useSpatField = useSpatField)
  params <- list(p              = matrix(stats::runif(P * S, 0.3, 0.6), P, S),
                 q              = matrix(stats::runif(P * S, 0.01, 0.05), P, S),
                 theta0         = stats::runif(S, 0.02, 0.1),
                 theta_baseline = stats::runif(S, 0.2, 0.5))
  simulateOccJSDMData(datasettings, params, jsdmParams, model = model)
}
fit_fixture <- function(sim, params = list()) {
  dat <- sim$data_list
  suppressMessages(suppressWarnings(runOccJSDM(dat,
    listParams = c(list(n_factors = 2L, n_supportpoints = 8L), params),
    occCovariates = c("X_psi.EnvCov.1", "X_psi.EnvCov.2"),
    spatCovariates = c("Xs.1", "Xs.2"), MCMCparams = MCMC)))
}

# From helper-grouped-prior.R: simulate_grouped_fixture() and
# grouped_occ_covariates().
simulate_grouped_fixture <- function(model = "binary", n = 60L, S = 12L, p_meas = 2L,
                                     p_emb = 8L, gt = 2L, seed = 1L, embedding = list(),
                                     M = 2L, K = 2L) {
  set.seed(seed)
  replicated <- model %in% c("occupancy", "two_stage")
  M_vec <- if (replicated) rep(M, n) else rep(1L, n)
  K_vec <- if (model == "two_stage") rep(K, sum(M_vec)) else rep(1L, sum(M_vec))
  datasettings <- list(n = n, S = S, g = 2L, M = M_vec, P = 1L,
                       K = K_vec, ncov_psi = p_meas, ncov_theta = 1L)
  jsdmParams <- list(gt = gt, d = 1L, ds = 0,
                     sigma_b = 0.5, sigma_bs = 0.5, sigma_ts = 0.5,
                     sigma_h = 1, sigma_s = 0.5, l_s = 0.3,
                     tau = rep(1, S), useSpatField = FALSE,
                     embedding = modifyList(list(n_emb = p_emb), embedding))
  params <- list()
  if (replicated)
    params <- list(p              = matrix(stats::runif(S, 0.3, 0.6), 1L, S),
                   q              = matrix(stats::runif(S, 0.01, 0.05), 1L, S),
                   theta0         = stats::runif(S, 0.02, 0.1),
                   theta_baseline = stats::runif(S, 0.2, 0.5))
  simulateOccJSDMData(datasettings, params, jsdmParams, model = model)
}
grouped_occ_covariates <- function(dat) {
  c(setdiff(grep("^X_psi", names(dat$info), value = TRUE), dat$embeddingVars),
    dat$embeddingVars)
}
fit_grouped <- function(sim) {
  dat <- sim$data_list
  suppressMessages(suppressWarnings(runOccJSDM(dat,
    listParams = list(n_factors = 1L, embeddingVars = dat$embeddingVars),
    occCovariates = grouped_occ_covariates(dat), MCMCparams = MCMC)))
}

# The grouped prior with no embedding columns: every occupancy column of the
# fixture, the embedding's included, is an ordinary measured covariate.
fit_grouped_no_embedding <- function(sim, spatial = FALSE) {
  dat <- sim$data_list
  suppressMessages(suppressWarnings(runOccJSDM(dat,
    listParams = c(list(n_factors = 1L), if (spatial) list(n_supportpoints = 8L)),
    listPriors = list(b_prior = "grouped"),
    occCovariates = grouped_occ_covariates(dat),
    spatCovariates = if (spatial) c("Xs.1", "Xs.2") else NULL, MCMCparams = MCMC)))
}

seeded <- function(sim, fit) {
  set.seed(11L); occJSDM:::setOccJSDMSeed(11L)
  f <- fit(sim)
  c(f$results_output$jsdm_output, list(covariate_group = f$infos$covariate_group))
}

res <- list(
  fixed_binary = seeded(simulate_fixture(model = "binary"), fit_fixture),
  grouped_occupancy = seeded(simulate_grouped_fixture(model = "occupancy", p_emb = 6L, S = 8L), fit_grouped),
  grouped_binary = seeded(simulate_grouped_fixture(p_meas = 2L, p_emb = 8L, S = 12L), fit_grouped),
  grouped_no_embedding = seeded(simulate_grouped_fixture(p_meas = 4L, p_emb = 2L),
                                fit_grouped_no_embedding),
  fixed_lattrait = seeded(simulate_fixture(model = "binary"),
                          function(sim) fit_fixture(sim, list(n_lattrait = 2L))),
  grouped_no_embedding_spatial = seeded(simulate_grouped_fixture(p_meas = 4L, p_emb = 2L),
                                        function(sim) fit_grouped_no_embedding(sim, spatial = TRUE)))
saveRDS(res, out)
cat("saved", out, "\n")
