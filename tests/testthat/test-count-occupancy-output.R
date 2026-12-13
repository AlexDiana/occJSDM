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
  expect_identical(nrow(returnSizeSummary(fit)), 4L)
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
