# Post-fit functions and predictions for the shared-predictor count model.

shared_sim <- simulate_fixture(model = "counts", n = 40, S = 4, M = 2, useSpatField = FALSE, seed = 8,
                               count_occupancy = TRUE)
set.seed(21)
shared_fit_obj <- shared_fit(shared_sim)
set.seed(21)
plain_fit_obj <- fit_fixture(shared_sim, spatial = FALSE, countModel = list(occupancy = FALSE, offset = "Effort"))
binary_fit_obj <- fit_fixture(simulate_fixture(model = "binary", seed = 2))

test_that("tau_0 and tau have posterior draws and convergence diagnostics", {
  fit <- shared_fit_obj
  tau <- returnPosteriorDraws(fit, "count_tau")
  tau0 <- returnPosteriorDraws(fit, "count_tau0")
  expect_true(all(tau > 0))
  expect_true(all(is.finite(tau0)))
  expect_equal(dim(tau), c(1, 4, FIXTURE_MCMC$niter, FIXTURE_MCMC$nchain))
  for (other in list(binary_fit_obj, plain_fit_obj)) {
    expect_error(returnPosteriorDraws(other, "count_tau"), "count_tau")
    expect_error(returnPosteriorDraws(other, "count_tau0"), "count_tau0")
  }
  diag <- returnConvergenceDiagnostics(fit)
  expect_identical(sum(diag$param == "count_tau0"), 4L)
  expect_identical(sum(diag$param == "count_tau"), 4L)
  expect_identical(sum(diag$param == "log_size"), 4L)
  first <- diag[diag$param == "count_tau", ][1, ]
  expect_equal(first$mean, mean(fit$results_output$jsdm_output$count_tau_output[1, , ]))
})

test_that("the occupancy functions work for a shared-predictor fit", {
  fit <- shared_fit_obj
  predictive <- computePredictiveOccupancyProbs(fit)
  conditional <- computeConditionalOccupancyProbs(fit)
  for (probs in list(predictive, conditional)) {
    expect_equal(dim(as.matrix(probs)), c(40L, 4L))
    expect_true(all(probs >= 0 & probs <= 1))
  }
  y <- fit$infos$count$y
  positive <- rowsum(1 * (!is.na(y) & y > 0), fit$infos$count$site_index) > 0
  expect_true(all(as.matrix(conditional)[positive] == 1))
  expect_no_error(returnOccupancyRates(fit))
  expect_no_error(returnOccupancyGradient(fit, covName = "X_psi.EnvCov.1"))
  expect_s3_class(plotOccupancyRates(fit), "ggplot")
  expect_s3_class(plotOccupancyGradient(fit, covName = "X_psi.EnvCov.1"), "ggplot")
  effect <- returnCovariateEffect(fit, covName = "X_psi.EnvCov.1", idx_species = 1:2)
  numeric_cols <- setdiff(names(effect)[vapply(effect, is.numeric, logical(1))], "x")
  expect_gt(length(numeric_cols), 0)
  for (nm in numeric_cols) expect_true(all(effect[[nm]] >= 0 & effect[[nm]] <= 1), info = nm)
})

test_that("the zero check and the size summary accept a shared-predictor fit", {
  fit <- shared_fit_obj
  zeros <- returnZeroCheck(fit)
  expect_identical(nrow(zeros), 4L)
  expect_true(all(zeros$p_more_zeros >= 0 & zeros$p_more_zeros <= 1))
  expect_identical(zeros$observed, fit$infos$count$observed_zeros)
  # The fixture has two samples per site, so size_prior = "auto" took the
  # community prior, under which the size summary does not apply.
  expect_identical(fit$infos$count[["size_prior"]], "community")
  expect_error(returnSizeSummary(fit), "community")
})

test_that("a plain count fit still refuses the occupancy functions", {
  fit <- plain_fit_obj
  expect_error(returnOccupancyRates(fit), "not defined for a count fit")
  expect_error(plotOccupancyRates(fit), "not defined for a count fit")
  expect_error(computePredictiveOccupancyProbs(fit), "not defined for a count fit")
  expect_error(computeConditionalOccupancyProbs(fit), "not defined for a count fit")
  expect_error(returnOccupancyGradient(fit, covName = "X_psi.EnvCov.1"), "not defined for a count fit")
  expect_error(plotOccupancyGradient(fit, covName = "X_psi.EnvCov.1"), "not defined for a count fit")
})

test_that("the four prediction quantities are computed per draw", {
  X <- matrix(c(-1, 0.5), 2, 1)
  draws <- 3L; S <- 2L
  B0 <- matrix(c(0.2, -0.4), S, draws)
  B <- array(rep(c(0.8, -0.3), draws), c(1, S, draws))
  tau0 <- matrix(c(0.5, 1), S, draws); tau <- matrix(c(0.7, 1.2), S, draws); size <- matrix(c(2, 0.8), S, draws)
  lp <- cbind(B0[1, 1] + X * 0.8, B0[2, 1] + X * -0.3)
  psi <- stats::plogis(lp)
  mu <- exp(sweep(sweep(lp, 2, tau[, 1], "*"), 2, tau0[, 1], "+"))
  r <- matrix(size[, 1], 2, S, byrow = TRUE)
  expected <- list(occupancy = psi, count_present = mu, count = psi * mu,
                   detection = psi * (1 - (r / (r + 5 * mu))^r))
  for (quantity in names(expected)) {
    got <- computeNewOutputs(X = X, B0_output = B0, B_output = B, Ks_all = array(0, c(0, 0, 0)),
      Bs_output = array(0, c(0, 0, 0)), L_output = array(0, c(0, S, draws)), sigmah_output = rep(1, draws),
      idx_ls_output = rep(1, draws), conflevels = c(0.025, 0.5, 0.975), useEnvCov = TRUE, useSpatial = FALSE,
      useBiotic = FALSE, model = "counts_occupancy", verbose = FALSE,
      count = list(tau0 = tau0, tau = tau, size = size, quantity = quantity, effort = 5))
    expect_equal(got[2, , ], expected[[quantity]], ignore_attr = TRUE)   # identical draws: the median is the value
  }
})

test_that("predictNewSites() gives the shared-predictor quantities", {
  X_psi <- shared_sim$data_list$info[1:5, fixture_occ_covariates(), drop = FALSE]
  predict <- function(...) { set.seed(6); suppressMessages(predictNewSites(shared_fit_obj, X_psi = X_psi, verbose = FALSE, ...)) }
  occupancy <- predict()
  expect_identical(occupancy, predict(quantity = "occupancy"))
  expect_true(all(occupancy >= 0 & occupancy <= 1))
  expect_true(all(predict(quantity = "count_present") >= 0))
  expect_true(all(predict(quantity = "count") <= predict(quantity = "count_present")))
  short <- predict(quantity = "detection")
  long <- predict(quantity = "detection", effort = 10)
  expect_true(all(short >= 0 & long <= 1 & long >= short))
  expect_true(all(long <= occupancy + 1e-12))
  expect_error(predict(quantity = "abundance"), "quantity must be one of")
  expect_error(predict(quantity = "detection", effort = 0), "effort must be a finite positive number")
  expect_error(suppressMessages(predictNewSites(binary_fit_obj, X_psi = X_psi, quantity = "occupancy")),
               "quantity applies only to a shared-predictor count fit")
})

test_that("predictNewSites() under zeros as absences", {
  set.seed(21)
  fit <- fit_fixture(shared_sim, spatial = FALSE,
                     countModel = list(occupancy = TRUE, zeros = "absence", offset = "Effort"))
  X_psi <- shared_sim$data_list$info[1:5, fixture_occ_covariates(), drop = FALSE]
  predict <- function(...) { set.seed(6); suppressMessages(predictNewSites(fit, X_psi = X_psi, verbose = FALSE, ...)) }
  occupancy <- predict()
  expect_true(all(occupancy >= 0 & occupancy <= 1))
  present <- predict(quantity = "count_present", effort = 2)
  count <- predict(quantity = "count", effort = 2)
  expect_true(all(present >= 1))   # a present site has at least one individual
  expect_true(all(count <= present))
  expect_error(predict(quantity = "detection"), "detection is not defined when zeros are absences")
})
