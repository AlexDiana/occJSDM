bm_cols <- function() data.frame(column = c("m1", "m2"), variable = c("m1", "m2"),
                                 kind = "numeric")
bm_rcp <- function(priors = list(), params = list(), S = 10L, gt = 2L)
  occJSDM:::read_coef_prior(priors, params, S, gt, bm_cols())
bm_fit <- function(sim, priors = list(), spatial = FALSE, traits = TRUE,
                   mcmc = FIXTURE_MCMC) {
  dat <- sim$data_list
  if (!traits) dat$traits <- NULL
  listParams <- list(n_factors = 2L)
  spat <- NULL
  if (spatial) {
    spat <- fixture_spat_covariates(); listParams$n_supportpoints <- FIXTURE_KNOTS
  }
  suppressMessages(suppressWarnings(runOccJSDM(
    dat, listParams = listParams, listPriors = priors,
    occCovariates = fixture_occ_covariates(), spatCovariates = spat,
    MCMCparams = mcmc)))
}
bm_on <- list(b_mean = "community")

test_that("b_mean is read, checked, and recorded only when it is on", {
  expect_identical(bm_rcp(), list(type = "fixed"))
  expect_identical(bm_rcp(list(b_mean = "zero")), list(type = "fixed"))
  expect_identical(bm_rcp(bm_on), list(type = "fixed", b_mean = "community"))
  for (bad in list("Community", NA_character_, c("zero", "community"), 1, TRUE))
    expect_error(bm_rcp(list(b_mean = bad)), "b_mean must be 'zero' or 'community'")
  expect_error(bm_rcp(bm_on, S = 1L), "b_mean = 'community' needs more than one species")
  expect_identical(bm_rcp(list(b_mean = "zero"), S = 1L), list(type = "fixed"))
  g <- list(b_prior = "grouped")
  expect_identical(bm_rcp(c(g, bm_on)), bm_rcp(g))
  expect_error(bm_rcp(c(g, b_mean = "zero")),
               "b_mean = 'zero' cannot be used with the grouped prior")
  expect_false(occJSDM:::coef_prior_has_constant(bm_rcp()))
  expect_false(occJSDM:::coef_prior_has_constant(NULL))
  expect_true(occJSDM:::coef_prior_has_constant(bm_rcp(bm_on)))
  expect_true(occJSDM:::coef_prior_has_constant(bm_rcp(g)))
})

test_that("the option adds one leading row to the trait effects and nothing to the spatial side", {
  for (model in c("binary", "continuous", "occupancy", "two_stage")) {
    spatial <- model %in% c("binary", "two_stage")
    sim <- simulate_fixture(model = model, useSpatField = spatial, seed = 300L)
    g <- ncol(sim$data_list$traits)
    off <- bm_fit(sim, spatial = spatial)
    on <- bm_fit(sim, bm_on, spatial = spatial)
    jo <- on$results_output$jsdm_output
    expect_identical(dim(off$results_output$jsdm_output$G_output)[1], g, info = model)
    expect_identical(dim(jo$G_output)[1], g + 1L, info = model)
    expect_identical(dim(jo$Gs_output)[1], g, info = model)
    expect_false(anyNA(jo$B_output), info = model)
    expect_false(anyNA(jo$G_output), info = model)
    expect_gt(stats::var(as.vector(jo$G_output[1, 1, , ])), 0)
    expect_identical(off$infos$coef_prior, list(type = "fixed"), info = model)
    expect_identical(on$infos$coef_prior, list(type = "fixed", b_mean = "community"),
                     info = model)
  }
})

test_that("chains run in worker processes carry the constant too", {
  skip_on_cran()
  sim <- simulate_fixture(model = "binary", useSpatField = FALSE, seed = 301L)
  on <- bm_fit(sim, bm_on, mcmc = c(FIXTURE_MCMC, list(ncores = 2)))
  expect_identical(dim(on$results_output$jsdm_output$G_output)[1],
                   ncol(sim$data_list$traits) + 1L)
})
