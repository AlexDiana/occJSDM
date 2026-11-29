# Stage 2 of the count model: what the post-fit functions do with a count fit.
# Design: dev/superpowers/specs/2026-11-12-count-model-design.md.

count_sim <- simulate_fixture(model = "counts", n = 40, S = 4, M = 2, useSpatField = FALSE, seed = 8)
set.seed(21)
count_fit_obj <- fit_fixture(count_sim, spatial = FALSE,
                             countModel = list(occupancy = FALSE, offset = "Effort"))
binary_fit_obj <- fit_fixture(simulate_fixture(model = "binary", seed = 2))

test_that("probability-scale functions refuse a count fit and say why", {
  for (f in list(returnOccupancyRates, plotOccupancyRates, computePredictiveOccupancyProbs,
                 computeConditionalOccupancyProbs))
    expect_error(f(count_fit_obj), "not defined for a count fit")
})

test_that("the occupancy gradient functions refuse a count fit", {
  expect_error(returnOccupancyGradient(count_fit_obj, covName = "X_psi.EnvCov.1"),
               "returnOccupancyGradient is not defined for a count fit")
  expect_error(plotOccupancyGradient(count_fit_obj, covName = "X_psi.EnvCov.1"),
               "plotOccupancyGradient is not defined for a count fit")
})

test_that("the size is a named posterior parameter", {
  draws <- returnPosteriorDraws(count_fit_obj, "size")
  values <- if (is.data.frame(draws)) unlist(draws[vapply(draws, is.numeric, logical(1))]) else draws
  expect_true(all(values > 0))
  expect_error(returnPosteriorDraws(binary_fit_obj, "size"), "size")
  expect_true(any(grepl("size", unlist(returnConvergenceDiagnostics(count_fit_obj)))))
})

test_that("the size diagnostics are on the log scale", {
  diag <- returnConvergenceDiagnostics(count_fit_obj)
  size_rows <- diag[diag$param == "log_size", ]
  expect_false(any(diag$param == "size"))
  expect_identical(nrow(size_rows), as.integer(count_fit_obj$infos$S))
  size_out <- count_fit_obj$results_output$jsdm_output$size_output
  expect_equal(size_rows$mean[1], mean(log(size_out[1, , ])), tolerance = 1e-8)
})

test_that("returnSizeSummary summarises the sizes and flags prior-dominated ones", {
  summary <- returnSizeSummary(count_fit_obj)
  S <- count_fit_obj$infos$S
  expect_named(summary, c("species", "median", "lower", "upper", "prior_share", "prior_dominated"))
  expect_identical(nrow(summary), as.integer(S))
  expect_identical(summary$species, as.character(count_fit_obj$infos$speciesNames))
  size_out <- count_fit_obj$results_output$jsdm_output$size_output
  log_first <- log(as.vector(size_out[1, , ]))
  prior_width <- 2 * log(qnorm(0.9875) / qnorm(0.5125))
  expect_equal(summary$prior_share[1],
               unname(diff(quantile(log_first, c(0.025, 0.975)))) / prior_width, tolerance = 1e-10)
  expect_equal(summary$median[1], median(as.vector(size_out[1, , ])), tolerance = 1e-10)
  expect_true(all(summary$lower <= summary$median & summary$median <= summary$upper))
  expect_identical(summary$prior_dominated, summary$prior_share > 0.5)
  expect_identical(returnSizeSummary(count_fit_obj, threshold = 1e-6)$prior_dominated, rep(TRUE, S))
  expect_error(returnSizeSummary(binary_fit_obj), "count fit")
  expect_error(returnSizeSummary(count_fit_obj, threshold = 0), "threshold")
})

test_that("the prior share is near 1 for prior draws and small for tight draws", {
  set.seed(4)
  prior_draws <- 1 / (abs(rnorm(20000, 0, 0.5)))^2
  tight_draws <- exp(rnorm(20000, log(2), 0.1))
  size_output <- array(c(rbind(prior_draws, tight_draws)), c(2, 10000, 2))
  share <- size_prior_share(size_output)
  expect_equal(share[1], 1, tolerance = 0.05)
  expect_lt(share[2], 0.1)
  expect_message(n <- message_prior_dominated_sizes(size_output),
                 "The size of 1 of 2 species is set mostly by its prior")
  expect_identical(n, 1L)
  expect_silent(message_prior_dominated_sizes(size_output[2, , , drop = FALSE]))
})

test_that("the replicate zeros are not reported as a parameter", {
  messages <- testthat::capture_messages(
    suppressWarnings(computeDiagnostics(count_fit_obj$results_output)))
  expect_false(any(grepl("Parameter Set: zeros", messages, fixed = TRUE)))
  expect_true(any(grepl("Parameter Set: log(size)", messages, fixed = TRUE)))
})

test_that("covariate effects of a count fit are expected counts", {
  effect <- returnCovariateEffect(count_fit_obj, covName = "X_psi.EnvCov.1", idx_species = 1:2)
  # x holds the covariate's own values, which can be negative
  numeric_cols <- vapply(effect, is.numeric, logical(1)) & names(effect) != "x"
  expect_true(all(unlist(effect[numeric_cols]) >= 0))
  expect_true(max(unlist(effect[numeric_cols])) > 1)
})

test_that("predictNewSites() gives expected counts for a count fit", {
  X_psi <- count_sim$data_list$info[1:5, fixture_occ_covariates(), drop = FALSE]
  pred <- suppressMessages(predictNewSites(count_fit_obj, X_psi = X_psi, verbose = FALSE))
  expect_true(all(is.finite(pred)))
  expect_true(all(pred >= 0))
  expect_true(any(pred > 1))
  expect_error(
    suppressMessages(predictNewSites(count_fit_obj, X_psi = X_psi, useSpatial = TRUE)),
    "not estimated in this fit")
})

test_that("computeNewOutputs() stops on a model it does not know", {
  expect_error(computeNewOutputs(
    X = matrix(0, 2, 1), B0_output = matrix(0, 3, 4),
    B_output = array(0, c(1, 3, 4)), Ks_all = array(0, c(0, 0, 0)),
    Bs_output = array(0, c(0, 0, 0)), L_output = array(0, c(0, 3, 4)),
    sigmah_output = rep(1, 4), idx_ls_output = rep(1, 4),
    conflevels = c(0.025, 0.5, 0.975), useEnvCov = TRUE,
    useSpatial = FALSE, useBiotic = FALSE, model = "poisson", verbose = FALSE),
    "Unknown model")
})

test_that("returnZeroCheck compares observed zeros with replicates", {
  check <- returnZeroCheck(count_fit_obj)
  expect_identical(nrow(check), count_fit_obj$infos$S)
  expect_identical(check$observed, count_fit_obj$infos$count$observed_zeros)
  expect_true(all(check$predicted_lower <= check$predicted_upper))
  expect_true(all(check$p_more_zeros >= 0 & check$p_more_zeros <= 1))
  zeros <- count_fit_obj$results_output$jsdm_output$zeros_output
  by_species <- vapply(seq_len(dim(zeros)[1]), function(s) mean(zeros[s, , ]), numeric(1))
  expect_equal(check$predicted_mean, by_species)
  expect_error(returnZeroCheck(binary_fit_obj), "count fit")
})
