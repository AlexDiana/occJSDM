# Checks that, with b_mean off, fits and simulator outputs are identical to
# those of the baseline commit (6573422, main). Run it once against a library
# built from the baseline and once against one built from the branch, then
# compare the two saved files name by name with identical().
#
# Saves a named list of sixteen entries:
#   - eight fixed-prior fits (binary, continuous, occupancy, two_stage, each
#     without and with a spatial term), whole results_output objects,
#   - three grouped fits (binary and occupancy with an embedding, binary with
#     b_prior = "grouped" and no embedding), whole results_output objects,
#   - five simulator outputs (the whole returned list).
# A configuration that stops with an error is saved as its error message.
#
# Usage: Rscript --vanilla identity.R --lib PATH --out FILE
# The helpers are copied verbatim from tests/testthat/helper-fixtures.R,
# helper-grouped-prior.R and test-grouped-prior-fits.R, so that both
# libraries run the same helper code.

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

FIXTURE_N <- 40L
FIXTURE_S <- 4L
FIXTURE_KNOTS <- 8L
FIXTURE_MCMC <- list(nchain = 2, nburn = 20, niter = 20, nthin = 1)
fixture_occ_covariates  <- function() c("X_psi.EnvCov.1", "X_psi.EnvCov.2")
fixture_spat_covariates <- function() c("Xs.1", "Xs.2")

simulate_fixture <- function(model = "two_stage",
                             n = FIXTURE_N,
                             S = FIXTURE_S,
                             M = 2L, P = 1L, K = 2L,
                             g = 2L, gt = 2L, d = 2L,
                             useSpatField = TRUE,
                             seed = 1L) {
  set.seed(seed)

  # M and K are only meaningful for the replicated designs; the simpler model
  # types collapse to one row per site.
  M_vec <- if (model %in% c("occupancy", "two_stage")) rep(M, n) else rep(1L, n)
  N     <- sum(M_vec)
  K_vec <- if (model == "two_stage") rep(K, N * P) else rep(1L, N * P)

  datasettings <- list(n = n, S = S, g = g, M = M_vec, P = P, K = K_vec,
                       ncov_psi = 2L, ncov_theta = 1L)

  jsdmParams <- list(gt = gt, d = d, ds = 0,
                     sigma_b = 0.5, sigma_bs = 0.5, sigma_ts = 0.5,
                     sigma_h = 1, sigma_s = 0.5, l_s = 0.3,
                     tau = rep(1, S),
                     useSpatField = useSpatField)

  params <- list(p              = matrix(stats::runif(P * S, 0.3, 0.6), P, S),
                 q              = matrix(stats::runif(P * S, 0.01, 0.05), P, S),
                 theta0         = stats::runif(S, 0.02, 0.1),
                 theta_baseline = stats::runif(S, 0.2, 0.5))

  simulateOccJSDMData(datasettings, params, jsdmParams, model = model)
}

fit_fixture <- function(sim,
                        spatial = TRUE,
                        d = 2L,
                        traits = TRUE,
                        MCMCparams = FIXTURE_MCMC) {
  dat <- sim$data_list
  if (!traits) dat$traits <- NULL

  listParams <- list(n_factors = d)
  spatCovariates <- NULL
  if (spatial) {
    spatCovariates <- fixture_spat_covariates()
    listParams$n_supportpoints <- FIXTURE_KNOTS
  }

  suppressMessages(suppressWarnings(
    runOccJSDM(dat,
               listParams      = listParams,
               occCovariates   = fixture_occ_covariates(),
               spatCovariates  = spatCovariates,
               MCMCparams      = MCMCparams)
  ))
}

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

# From test-grouped-prior-fits.R.
fit_grouped <- function(sim, priors = if (embedding) list() else list(b_prior = "grouped"), embedding = TRUE,
                        params = list(), MCMCparams = FIXTURE_MCMC, spatCovariates = NULL) {
  dat <- sim$data_list
  occ <- grouped_occ_covariates(dat)
  if (embedding) params$embeddingVars <- dat$embeddingVars
  suppressMessages(suppressWarnings(runOccJSDM(dat, listParams = c(list(n_factors = 1L), params),
    listPriors = priors, occCovariates = occ, spatCovariates = spatCovariates, MCMCparams = MCMCparams)))
}

# Run expr; a result that is an error is saved as its message.
seeded <- function(expr) {
  set.seed(11L); occJSDM:::setOccJSDMSeed(11L)
  tryCatch(expr, error = function(e) conditionMessage(e))
}

res <- list()
for (model in c("binary", "continuous", "occupancy", "two_stage"))
  for (spatial in c(FALSE, TRUE)) {
    nm <- paste0("fixed_", model, if (spatial) "_spatial" else "_plain")
    res[[nm]] <- seeded(fit_fixture(
      simulate_fixture(model = model, useSpatField = spatial), spatial = spatial)$results_output)
  }
res$grouped_binary_embedding <- seeded(
  fit_grouped(simulate_grouped_fixture(model = "binary"))$results_output)
res$grouped_occupancy_embedding <- seeded(
  fit_grouped(simulate_grouped_fixture(model = "occupancy"))$results_output)
res$grouped_binary_noembedding <- seeded(
  fit_grouped(simulate_grouped_fixture(model = "binary"), embedding = FALSE)$results_output)
for (model in c("binary", "continuous", "occupancy", "two_stage"))
  res[[paste0("sim_", model)]] <- seeded(simulate_fixture(model = model))
res$sim_grouped <- seeded(simulate_grouped_fixture(model = "binary"))
saveRDS(res, out)
cat("saved", out, length(res), "entries\n")
