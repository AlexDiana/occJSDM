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

test_that("output functions read a fit with the constant correctly", {
  sim <- simulate_fixture(model = "occupancy", useSpatField = FALSE, seed = 302L)
  fit <- bm_fit(sim, bm_on)
  G <- fit$results_output$jsdm_output$G_output
  tc <- returnTraitsCoeff(fit)
  expect_identical(dim(tc), c(as.integer(prod(dim(G)[3:4])), dim(G)[2], dim(G)[1] - 1L))
  for (j in seq_len(dim(tc)[3]))
    expect_identical(unname(tc[, , j]), t(matrix(G[j + 1L, , , ], nrow = dim(G)[2])),
                     info = paste("trait", j))
  cr <- returnCommunityResponse(fit)
  expect_identical(nrow(cr), 2L)
  expect_identical(cr$group, rep("measured", 2L))
  expect_equal(cr$mean, c(mean(G[1, 1, , ]), mean(G[1, 2, , ])))
  expect_error(returnCovariateScales(fit), "needs a fit made with the grouped prior")
  expect_no_error(suppressWarnings(suppressMessages(computeDiagnostics(fit$results_output))))
  expect_no_error(thinOutput(fit, thin = 2))
  expect_no_error(returnOccupancyCovariates(fit))
  newX <- unique(sim$data_list$info[, fixture_occ_covariates()])[1:5, ]
  pred <- predictNewSites(fit, X_psi = newX, useSpatial = FALSE, useBiotic = FALSE,
                          verbose = FALSE)
  expect_false(anyNA(unlist(pred)))
})

test_that("a fit without the constant is still refused, and a fit with no traits still has no trait effects", {
  sim <- simulate_fixture(model = "binary", useSpatField = FALSE, seed = 303L)
  expect_error(returnCommunityResponse(bm_fit(sim)),
               "needs a fit made with the grouped prior")
  none <- bm_fit(sim, bm_on, traits = FALSE)
  expect_identical(dim(none$results_output$jsdm_output$G_output)[1], 1L)
  expect_error(returnTraitsCoeff(none), "No Traits Present")
  expect_identical(nrow(returnCommunityResponse(none)), 2L)
})

bm_sim <- function(b_mean = NULL, embedding = NULL, seed = 1L, b_sd = NULL) {
  n <- FIXTURE_N; S <- FIXTURE_S; M <- 2L; P <- 1L; K <- 2L
  set.seed(seed)
  model <- "binary"
  M_vec <- rep(1L, n)
  N <- sum(M_vec)
  K_vec <- rep(1L, N * P)
  datasettings <- list(n = n, S = S, g = 2L, M = M_vec, P = P, K = K_vec,
                       ncov_psi = 2L, ncov_theta = 1L)
  jsdmParams <- list(gt = 2L, d = 2L, ds = 0,
                     sigma_b = 0.5, sigma_bs = 0.5, sigma_ts = 0.5,
                     sigma_h = 1, sigma_s = 0.5, l_s = 0.3,
                     tau = rep(1, S), useSpatField = FALSE)
  if (!is.null(b_mean)) jsdmParams$b_mean <- b_mean
  if (!is.null(b_sd)) jsdmParams$b_sd <- b_sd
  if (!is.null(embedding)) jsdmParams$embedding <- embedding
  params <- list(p = matrix(stats::runif(P * S, 0.3, 0.6), P, S),
                 q = matrix(stats::runif(P * S, 0.01, 0.05), P, S),
                 theta0 = stats::runif(S, 0.02, 0.1),
                 theta_baseline = stats::runif(S, 0.2, 0.5))
  simulateOccJSDMData(datasettings, params, jsdmParams, model = model)
}

test_that("b_mean sets each covariate's true average exactly and leaves the rest as drawn", {
  a <- bm_sim(seed = 7L); b <- bm_sim(b_mean = c(0.5, 0), seed = 7L)
  ja <- a$true_params$jsdmParams_true; jb <- b$true_params$jsdmParams_true
  expect_equal(rowMeans(jb$B), c(0.5, 0), tolerance = 1e-12)
  expect_equal(jb$B - rowMeans(jb$B), ja$B - rowMeans(ja$B), tolerance = 1e-12)
  for (nm in c("B0", "G", "A", "C", "Bt", "U", "L"))
    expect_identical(jb[[nm]], ja[[nm]], info = nm)
  expect_identical(b$data_list$traits, a$data_list$traits)
  expect_identical(b$data_list$info[, fixture_occ_covariates()],
                   a$data_list$info[, fixture_occ_covariates()])
  expect_false(isTRUE(all.equal(jb$eta, ja$eta)))
  expect_identical(jb$b_mean, c(0.5, 0))
  expect_null(ja$b_mean)
})

test_that("b_mean must be one finite number per occupancy design column", {
  for (bad in list(0.5, c(0.5, 0, 1), c(0.5, NA), c("a", "b"), c(0.5, Inf)))
    expect_error(bm_sim(b_mean = bad, seed = 7L),
                 "b_mean must be 2 finite numbers, one per occupancy design column")
})

test_that("b_mean shifts the measured rows only when there is an embedding", {
  emb <- list(n_emb = 4L)
  a <- bm_sim(embedding = emb, seed = 8L)
  b <- bm_sim(b_mean = c(0.5, 0), embedding = emb, seed = 8L)
  Ba <- a$true_params$jsdmParams_true$B; Bb <- b$true_params$jsdmParams_true$B
  expect_equal(rowMeans(Bb)[1:2], c(0.5, 0), tolerance = 1e-12)
  expect_identical(Bb[3:6, ], Ba[3:6, ])
})

test_that("b_sd sets each covariate's true spread exactly and keeps the shape and the average", {
  a <- bm_sim(seed = 7L); b <- bm_sim(b_sd = c(0.5, 0.25), seed = 7L)
  ja <- a$true_params$jsdmParams_true; jb <- b$true_params$jsdmParams_true
  expect_equal(apply(jb$B, 1, stats::sd), c(0.5, 0.25), tolerance = 1e-12)
  expect_equal(rowMeans(jb$B), rowMeans(ja$B), tolerance = 1e-12)
  z <- function(B) (B - rowMeans(B)) / apply(B, 1, stats::sd)
  expect_equal(z(jb$B), z(ja$B), tolerance = 1e-12)
  for (nm in c("B0", "G", "A", "C", "Bt", "U", "L"))
    expect_identical(jb[[nm]], ja[[nm]], info = nm)
  expect_identical(b$data_list$traits, a$data_list$traits)
  expect_identical(jb$b_sd, c(0.5, 0.25))
  expect_null(ja$b_sd)
})

test_that("the recorded effects are the ones in the linear predictor", {
  # eta is rebuilt from the recorded truth and the standardised design; with
  # no spatial field it is B0 + X B + U L, so a B that differs from the one
  # used in eta in any way fails here.
  rebuild <- function(sim) {
    j <- sim$true_params$jsdmParams_true
    X0 <- as.matrix(sim$data_list$info[, fixture_occ_covariates()])
    X <- occJSDM:::create_covariates_matrix(X0, spline_vars = FALSE)$X
    matrix(j$B0, nrow(X), length(j$B0), byrow = TRUE) + X %*% j$B + j$U %*% j$L
  }
  for (s in list(bm_sim(seed = 9L), bm_sim(b_mean = c(0.5, 0), seed = 9L),
                 bm_sim(b_sd = c(0.5, 0.25), seed = 9L),
                 bm_sim(b_sd = c(0.5, 0.5), b_mean = c(0.5, 0), seed = 9L)))
    expect_equal(unname(rebuild(s)), unname(s$true_params$jsdmParams_true$eta), tolerance = 1e-12)
})

test_that("b_sd and b_mean together give both numbers exactly", {
  b <- bm_sim(b_sd = c(0.5, 0.5), b_mean = c(0.5, 0), seed = 7L)
  jb <- b$true_params$jsdmParams_true
  expect_equal(apply(jb$B, 1, stats::sd), c(0.5, 0.5), tolerance = 1e-12)
  expect_equal(rowMeans(jb$B), c(0.5, 0), tolerance = 1e-12)
  expect_identical(jb$b_mean, c(0.5, 0))
})

test_that("b_sd must be one positive finite number per occupancy design column", {
  for (bad in list(0.5, c(0.5, 0.5, 1), c(0.5, NA), c("a", "b"), c(0.5, Inf), c(0.5, 0), c(0.5, -1),
                   matrix(c(0.5, 0.5), 1, 2)))
    expect_error(bm_sim(b_sd = bad, seed = 7L),
                 "b_sd must be 2 positive finite numbers, one per occupancy design column")
})

test_that("b_sd refuses one species and effects that are all equal", {
  sim1 <- function() {
    # simulateData() itself, with one species and no spatial field
    occJSDM:::simulateData(n = 20, S = 1, p = 2, g = 1, gt = 1, d = 1, tau = 1, rnb = 1,
                           ds = 0, ns = 20, sigma_b = 0.5, sigma_bs = 0.5, sigma_ts = 0.5,
                           sigma_h = 1, sigma_s = 0.5, l_s = 0.3, useSpatField = FALSE,
                           usingSplines = FALSE, model = "binary", b_sd = c(0.5, 0.5))
  }
  set.seed(1L)
  expect_error(sim1(), "b_sd needs more than one species")
  # Equal effects across species cannot be scaled; the check sits before
  # anything else uses the spread, so it is reached through local_mocked_bindings.
  testthat::local_mocked_bindings(computeBtcoef = function(G, Tr, A, C, Btilde) matrix(1, nrow(Btilde), ncol(Btilde)),
                                  .package = "occJSDM")
  expect_error(bm_sim(b_sd = c(0.5, 0.5), seed = 7L),
               "b_sd cannot scale a covariate whose effects are equal across species")
})

test_that("b_sd scales the measured rows only when there is an embedding", {
  emb <- list(n_emb = 4L)
  a <- bm_sim(embedding = emb, seed = 8L)
  b <- bm_sim(b_sd = c(0.5, 0.5), embedding = emb, seed = 8L)
  Ba <- a$true_params$jsdmParams_true$B; Bb <- b$true_params$jsdmParams_true$B
  expect_equal(apply(Bb[1:2, ], 1, stats::sd), c(0.5, 0.5), tolerance = 1e-12)
  expect_identical(Bb[3:6, ], Ba[3:6, ])
})
