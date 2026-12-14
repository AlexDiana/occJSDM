# The shared-predictor count model, countModel = list(occupancy = TRUE)
# (dev/superpowers/plans/2026-12-05-count-model-stage3.md).

info <- data.frame(Site = c("a", "a", "b"), days = c(1, 2, 4))
shared <- list(occupancy = TRUE)
plain <- list(occupancy = FALSE)

test_that("countModel accepts the shared-predictor model", {
  got <- occJSDM:::read_count_model(list(occupancy = TRUE, offset = "days"), info)
  expect_true(got$occupancy)
  expect_equal(got$log_effort, log(c(1, 2, 4)))
})

test_that("the priors on tau_0 and tau belong to the shared-predictor model", {
  f <- occJSDM:::read_count_tau_prior
  expect_identical(f(list(count_tau0_prior = "fixed"), shared), list(tau0_sd = 2, tau_sd = 1))
  expect_identical(f(list(count_tau0_sd = 3, count_tau_sd = 0.5), shared), list(tau0_sd = 3, tau_sd = 0.5))
  expect_null(f(list(), plain))
  expect_null(f(list(), NULL))
  expect_error(f(list(count_tau_sd = 1), plain), "count_tau_sd requires countModel with occupancy = TRUE")
  expect_error(f(list(count_tau0_sd = 1), NULL), "count_tau0_sd requires countModel with occupancy = TRUE")
  expect_error(f(list(count_tau0_sd = 0), shared), "count_tau0_sd must be a finite positive number")
  expect_error(f(list(count_tau_sd = c(1, 2)), shared), "count_tau_sd must be a finite positive number")
})

test_that("the extra moves are read with their defaults", {
  f <- occJSDM:::read_count_moves
  community <- list(type = "community")
  expect_identical(f(list(), shared, community), list(interweave = TRUE, shift = "compensated", centre = TRUE))
  expect_identical(f(list(), shared, list()), list(interweave = TRUE, shift = "none", centre = TRUE))
  expect_identical(f(list(count_interweave = FALSE, count_shift = "both", count_centre = FALSE), shared, community),
                   list(interweave = FALSE, shift = "both", centre = FALSE))
  expect_null(f(list(), plain, community))
  expect_error(f(list(count_shift = "none"), plain, community), "count_shift requires countModel with occupancy = TRUE")
  expect_error(f(list(count_interweave = TRUE), NULL, community), "count_interweave requires countModel with occupancy = TRUE")
  expect_error(f(list(count_shift = "compensated"), shared, list()), "count_shift requires b0_prior = 'community'")
  expect_error(f(list(count_shift = "option3"), shared, community), "count_shift must be \"none\", \"compensated\" or \"both\"")
  expect_error(f(list(count_interweave = NA), shared, community), "count_interweave must be TRUE or FALSE")
})

test_that("a shared-predictor fit is set up as a count fit with its own JSDM name", {
  info <- data.frame(Site = c("b", "a", "b", "c", "a"), elev = c(20, 10, 20, 30, 10), days = c(1, 2, 3, 4, 5))
  y <- matrix(c(5, 0, 7, 2, 1, 0, 0, 3, 9, 4), 5, 2, dimnames = list(NULL, c("s1", "s2")))
  got <- count_setup(list(info = info, OTU = y), occCovariates = "elev",
                     countModel = list(occupancy = TRUE, offset = "days"))
  expect_identical(got$model, "counts")
  expect_identical(got$jsdmModel, "counts_occupancy")
  expect_true(got$count$occupancy)
  expect_identical(got$count$site_index, c(1L, 1L, 2L, 2L, 3L))
  expect_identical(got$count[c("tau0_sd", "tau_sd", "tau0_prior", "tau0_mean")],
                   list(tau0_sd = 1, tau_sd = 1, tau0_prior = "community", tau0_mean = 0))
  expect_identical(got$count$moves, list(interweave = TRUE, shift = "compensated", centre = TRUE))
  expect_identical(got$intercept_prior$type, "community")
  plain_setup <- count_setup(list(info = info, OTU = y), occCovariates = "elev", countModel = list(occupancy = FALSE))
  expect_identical(plain_setup$jsdmModel, "counts")
  expect_false(plain_setup$count$occupancy)
})

test_that("count fits refuse the grouped coefficient prior and collCovariates", {
  info <- data.frame(Site = 1:6, elev = c(1, 3, 2, 5, 4, 6), emb = c(2, 1, 4, 3, 6, 5))
  y <- cbind(s1 = c(3, 0, 12, 1, 0, 2), s2 = c(0, 4, 1, 0, 7, 2))
  for (occupancy in c(TRUE, FALSE)) {
    expect_error(count_setup(list(info = info, OTU = y), occCovariates = c("elev", "emb"),
                             listParams = list(embeddingVars = "emb"), countModel = list(occupancy = occupancy)),
                 "cannot be fitted with the grouped coefficient prior")
    expect_error(count_setup(list(info = info, OTU = y), occCovariates = "elev",
                             listPriors = list(b_prior = "grouped"), countModel = list(occupancy = occupancy)),
                 "cannot be fitted with the grouped coefficient prior")
  }
  expect_error(count_setup(list(info = info, OTU = y), collCovariates = "elev", countModel = list(occupancy = TRUE)),
               "collCovariates are not used")
})

test_that("the simulator draws the shared-predictor model", {
  sim <- simulate_fixture(model = "counts", n = 60, S = 3, M = 2, seed = 4, count_occupancy = TRUE)
  truth <- sim$true_params
  y <- sim$data_list$OTU
  site <- sim$data_list$info$Site
  expect_identical(dim(truth$z_true), c(60L, 3L))
  expect_true(all(truth$z_true %in% c(0, 1)))
  expect_true(all(y[truth$z_true[site, ] == 0] == 0))
  expect_true(any(y[truth$z_true[site, ] == 1] > 0))
  expect_equal(truth$count_tau0_true, rep(1, 3))
  expect_equal(truth$count_tau_true, rep(0.7, 3))
  expect_identical(simulate_fixture(model = "counts", n = 60, S = 3, M = 2, seed = 4, count_occupancy = TRUE), sim)
  expect_null(simulate_fixture(model = "counts", n = 60, S = 3, M = 2, seed = 4)$true_params$z_true)
})

test_that("the simulator needs tau_0 and tau together, and tau positive", {
  settings <- list(n = 5, S = 2, g = 1, M = rep(1, 5), P = 1, K = 1, ncov_psi = 1, ncov_theta = 1)
  jsdm <- list(gt = 1, d = 0, ds = 0, sigma_b = 1, sigma_bs = 1, sigma_ts = 1, sigma_h = 1,
               sigma_s = 1, l_s = 1, tau = rep(1, 2), rnb = c(1, 1), useSpatField = FALSE)
  expect_error(simulateOccJSDMData(settings, list(), c(jsdm, list(count_tau = c(1, 1))), "counts"),
               "count_tau0 and count_tau must be given together")
  expect_error(simulateOccJSDMData(settings, list(), c(jsdm, list(count_tau0 = c(0, 0), count_tau = c(1, -1))), "counts"),
               "count_tau must give one positive value per species")
})

test_that("a shared-predictor fit runs, stores its parameters and reproduces from its seed", {
  sim <- simulate_fixture(model = "counts", n = 40, S = 4, M = 2, useSpatField = FALSE, seed = 8, count_occupancy = TRUE)
  sim$data_list$OTU[, 1] <- 0                             # a species never counted
  sim$data_list$OTU[, 2] <- sim$data_list$OTU[, 2] + 1    # a species counted in every sample
  set.seed(21); fit <- shared_fit(sim)
  jsdm <- fit$results_output$jsdm_output
  expect_identical(fit$infos$model, "counts")
  expect_identical(fit$infos$jsdmModel, "counts_occupancy")
  expect_true(fit$infos$count$occupancy)
  for (name in c("count_tau0_output", "count_tau_output", "size_output")) {
    expect_equal(dim(jsdm[[name]]), c(4L, FIXTURE_MCMC$niter, FIXTURE_MCMC$nchain))
    expect_true(all(is.finite(jsdm[[name]])))
  }
  expect_true(all(jsdm$count_tau_output > 0) && all(jsdm$size_output > 0))
  expect_true(all(is.finite(jsdm$B0_output)))
  psi <- fit$results_output$psi_output
  z <- fit$results_output$z_output
  expect_equal(dim(psi), c(40L, 4L))
  expect_true(all(psi > 0 & psi < 1))
  expect_true(all(z[, 2] == 1))        # a positive count fixes the site as occupied
  expect_lt(mean(z[, 1]), 1)
  present <- fit$results_output$count_present_output
  expect_equal(dim(present), c(40L, 4L))
  expect_true(all(is.finite(present) & present > 0))
  expect_true(is.finite(fit$results_output$WAIC))
  expect_true(all(jsdm$zeros_output <= 80))
  set.seed(21); again <- shared_fit(sim)
  expect_identical(again$results_output, fit$results_output)
  set.seed(21); plain <- fit_fixture(sim, spatial = FALSE, countModel = list(occupancy = FALSE, offset = "Effort"))
  expect_null(plain$results_output$jsdm_output$count_tau_output)
  expect_null(plain$results_output$psi_output)
  expect_null(plain$results_output$count_present_output)
})

test_that("a shared-predictor fit with missing counts runs, with and without a spatial field", {
  for (spatial in c(FALSE, TRUE)) {
    sim <- simulate_fixture(model = "counts", n = 40, S = 4, M = 2, useSpatField = spatial, seed = 8, count_occupancy = TRUE)
    y <- sim$data_list$OTU
    sites <- unique(sim$data_list$info$Site)
    set.seed(4); y[sample(length(y), 60)] <- NA
    y[sim$data_list$info$Site %in% sites[1:5], 1] <- NA   # species 1 not counted at five sites
    y[sim$data_list$info$Site == sites[6], ] <- NA        # one site with no counts at all
    sim$data_list$OTU <- y
    set.seed(21); fit <- shared_fit(sim, spatial = spatial)
    jsdm <- fit$results_output$jsdm_output
    expect_true(all(is.finite(jsdm$count_tau0_output)) && all(is.finite(jsdm$count_tau_output)))
    expect_true(all(is.finite(jsdm$size_output)) && all(is.finite(jsdm$B0_output)))
    expect_true(is.finite(fit$results_output$WAIC))
    expect_true(all(jsdm$zeros_output <= colSums(!is.na(y))))
  }
})

test_that("one species uses the fixed intercept prior and no shift move", {
  set.seed(3)
  info <- data.frame(Site = rep(1:30, each = 2), elev = rep(stats::rnorm(30), each = 2))
  occupied <- rep(stats::rbinom(30, 1, 0.6), each = 2)
  y <- matrix(occupied * stats::rnbinom(60, size = 2, mu = 4), 60, 1, dimnames = list(NULL, "s1"))
  fit <- suppressMessages(suppressWarnings(runOccJSDM(list(info = info, OTU = y), occCovariates = "elev",
    countModel = list(occupancy = TRUE), MCMCparams = FIXTURE_MCMC)))
  expect_null(fit$infos$intercept_prior$type)
  expect_identical(fit$infos$count$moves$shift, "none")
  expect_true(all(is.finite(fit$results_output$jsdm_output$count_tau_output)))
})

test_that("the occupancy state is stored as draws when asked", {
  sim <- simulate_fixture(model = "counts", n = 40, S = 3, M = 2, useSpatField = FALSE, seed = 5, count_occupancy = TRUE)
  fit <- suppressMessages(suppressWarnings(runOccJSDM(sim$data_list, occCovariates = fixture_occ_covariates(),
    listParams = list(n_factors = 2L), countModel = list(occupancy = TRUE, offset = "Effort"),
    MCMCparams = FIXTURE_MCMC, summarisedLatentPresences = FALSE)))
  expect_equal(dim(fit$results_output$z_output), c(40L, 3L, FIXTURE_MCMC$niter, FIXTURE_MCMC$nchain))
  expect_true(all(fit$results_output$z_output %in% c(0, 1)))
})

test_that("countModel$zeros is read with its default", {
  f <- occJSDM:::read_count_model
  expect_identical(f(list(occupancy = TRUE), info)$zeros, "mixed")
  expect_identical(f(list(occupancy = TRUE, zeros = "absence"), info)$zeros, "absence")
  expect_error(f(list(occupancy = TRUE, zeros = "all"), info), "zeros must be")
  expect_error(f(list(occupancy = FALSE, zeros = "absence"), info), "zeros requires occupancy = TRUE")
  expect_null(f(list(occupancy = FALSE), info)$zeros)
})

test_that("the simulator can count every occupied site", {
  sim <- simulate_fixture(model = "counts", n = 60, S = 3, M = 2, seed = 4, count_occupancy = TRUE)
  args <- function(zeros) {
    set.seed(4)
    n <- 60; S <- 3; M <- rep(2, n)
    settings <- list(n = n, S = S, g = 2, M = M, P = 1, K = rep(1, 2 * n), ncov_psi = 2, ncov_theta = 1)
    jsdm <- list(gt = 2, d = 2, ds = 0, sigma_b = 0.5, sigma_bs = 0.5, sigma_ts = 0.5, sigma_h = 1,
                 sigma_s = 0.5, l_s = 0.3, tau = rep(1, S), useSpatField = TRUE, rnb = rep(0.5, S),
                 count_tau0 = rep(-1, S), count_tau = rep(0.7, S), count_zeros = zeros)
    params <- list(p = matrix(0.5, 1, S), q = matrix(0.02, 1, S), theta0 = rep(0.05, S),
                   theta_baseline = rep(0.3, S))
    settings$effort <- rep(1, 2 * n)
    simulateOccJSDMData(settings, params, jsdm, "counts")
  }
  absent <- args("absence")
  z <- absent$true_params$z_true
  site <- absent$data_list$info$Site
  counted <- rowsum(1 * (absent$data_list$OTU > 0), site) > 0
  expect_true(all(counted[z == 1]))
  expect_true(all(!counted[z == 0]))
  expect_identical(absent$true_params$count_zeros_true, "absence")
  mixed <- args("mixed")
  expect_true(any(!(rowsum(1 * (mixed$data_list$OTU > 0), site) > 0)[mixed$true_params$z_true == 1]))
})

test_that("a fit with zeros as absences runs and fixes the state by the data", {
  for (spatial in c(FALSE, TRUE)) {
    sim <- simulate_fixture(model = "counts", n = 40, S = 4, M = 2, useSpatField = spatial, seed = 8,
                            count_occupancy = TRUE)
    y <- sim$data_list$OTU
    set.seed(4); y[sample(length(y), 30)] <- NA
    sim$data_list$OTU <- y
    run <- function() fit_fixture(sim, spatial = spatial,
                                  countModel = list(occupancy = TRUE, zeros = "absence", offset = "Effort"))
    set.seed(21); fit <- run()
    jsdm <- fit$results_output$jsdm_output
    expect_identical(fit$infos$count$zeros, "absence")
    for (name in c("count_tau0_output", "count_tau_output", "size_output", "B0_output"))
      expect_true(all(is.finite(jsdm[[name]])), info = name)
    expect_true(is.finite(fit$results_output$WAIC))
    site <- fit$infos$count$site_index
    yy <- fit$infos$count$y
    positive <- rowsum(1 * (!is.na(yy) & yy > 0), site) > 0
    observed <- rowsum(1 * !is.na(yy), site) > 0
    z <- fit$results_output$z_output
    expect_true(all(z[positive] == 1))
    expect_true(all(z[observed & !positive] == 0))
    set.seed(21); again <- run()
    expect_identical(again$results_output, fit$results_output)
  }
})

test_that("the community prior on the log size is read, drawn and stored", {
  expect_identical(occJSDM:::read_size_prior_type(list(), TRUE), "fixed")
  expect_identical(occJSDM:::read_size_prior_type(list(size_prior = "community"), TRUE), "community")
  expect_null(occJSDM:::read_size_prior_type(list(), FALSE))
  expect_error(occJSDM:::read_size_prior_type(list(size_prior = "community"), FALSE), "size_prior requires countModel")
  expect_error(occJSDM:::read_size_prior_type(list(size_prior = "pooled"), TRUE), "size_prior must be")
  expect_error(occJSDM:::read_size_prior_type(list(size_prior = "community", size_prior_sd = 1), TRUE),
               "size_prior_sd applies only")
  # The shared-predictor model defaults to "auto", unless size_prior_sd is
  # given; the plain count JSDM refuses "auto".
  expect_identical(occJSDM:::read_size_prior_type(list(), TRUE, occupancy = TRUE), "auto")
  expect_identical(occJSDM:::read_size_prior_type(list(size_prior_sd = 1), TRUE, occupancy = TRUE), "fixed")
  # size_prior_sd alone is not taken for size_prior (partial matching of $).
  expect_identical(occJSDM:::read_size_prior_type(list(size_prior_sd = 1), TRUE), "fixed")
  expect_identical(occJSDM:::read_size_prior_type(list(size_prior = "fixed"), TRUE, occupancy = TRUE), "fixed")
  expect_error(occJSDM:::read_size_prior_type(list(size_prior = "auto"), TRUE), "requires countModel with occupancy")
  expect_error(occJSDM:::read_size_prior_type(list(size_prior = "auto", size_prior_sd = 1), TRUE, occupancy = TRUE),
               "size_prior_sd applies only")
  sim <- simulate_fixture(model = "counts", n = 40, S = 4, M = 2, useSpatField = FALSE, seed = 8, count_occupancy = TRUE)
  for (occupancy in c(TRUE, FALSE)) {
    set.seed(21)
    fit <- suppressMessages(suppressWarnings(runOccJSDM(sim$data_list, occCovariates = fixture_occ_covariates(),
      listParams = list(n_factors = 2L), listPriors = list(size_prior = "community"),
      countModel = list(occupancy = occupancy, offset = "Effort"), MCMCparams = FIXTURE_MCMC)))
    jsdm <- fit$results_output$jsdm_output
    expect_equal(dim(jsdm$size_mean_output), c(FIXTURE_MCMC$niter, FIXTURE_MCMC$nchain))
    expect_true(all(is.finite(jsdm$size_mean_output)) && all(jsdm$size_sd_output > 0))
    expect_identical(fit$infos$count$size_prior, "community")
    expect_error(returnSizeSummary(fit), "community")
  }
})

test_that("size_prior = \"auto\" chooses by the median number of samples per site", {
  resolve <- occJSDM:::resolve_size_prior
  expect_identical(resolve("fixed", c(1L, 1L, 2L)), list(type = "fixed", note = NULL))
  expect_identical(resolve("community", 1:3), list(type = "community", note = NULL))
  expect_identical(resolve("auto", 1:4)$type, "fixed")                        # one sample per site
  expect_identical(resolve("auto", c(1L, 2L, 3L, 3L))$type, "fixed")          # samples 1, 1, 2: median 1
  expect_identical(resolve("auto", c(1L, 1L, 2L, 2L, 3L))$type, "community")  # samples 2, 2, 1: median 2
  expect_match(resolve("auto", c(1L, 1L, 2L, 2L))$note, "median number of samples per site is 2")

  sim <- simulate_fixture(model = "counts", n = 40, S = 4, M = 2, useSpatField = FALSE, seed = 8, count_occupancy = TRUE)
  fit_with <- function(priors, data = sim$data_list) {
    set.seed(21)
    msgs <- character(0)
    fit <- withCallingHandlers(suppressWarnings(runOccJSDM(data, occCovariates = fixture_occ_covariates(),
      listParams = list(n_factors = 2L), listPriors = priors,
      countModel = list(occupancy = TRUE, offset = "Effort"), MCMCparams = FIXTURE_MCMC)),
      message = function(m) { msgs <<- c(msgs, conditionMessage(m)); invokeRestart("muffleMessage") })
    list(fit = fit, messages = msgs)
  }
  # Two samples per site: the community prior, said at the start of the fit,
  # and the same chain as asking for it.
  auto <- fit_with(list())
  expect_identical(auto$fit$infos$count$size_prior, "community")
  expect_true(any(grepl("size prior \"community\", chosen because", auto$messages)))
  asked <- fit_with(list(size_prior = "community"))
  expect_identical(asked$fit$results_output, auto$fit$results_output)
  expect_false(any(grepl("chosen because", asked$messages)))
  # One sample per site: the fixed prior, the same chain as asking for it.
  one <- sim$data_list
  keep <- !duplicated(one$info$Site)
  one$info <- one$info[keep, , drop = FALSE]
  one$OTU <- one$OTU[keep, , drop = FALSE]
  auto1 <- fit_with(list(), one)
  expect_null(auto1$fit$infos$count[["size_prior"]])
  expect_true(any(grepl("size prior \"fixed\", chosen because", auto1$messages)))
  expect_identical(fit_with(list(size_prior = "fixed"), one)$fit$results_output, auto1$fit$results_output)
})

test_that("sigma_b0 defaults to 2 in the shared model, and \"estimate\" is read", {
  f <- occJSDM:::read_intercept_prior
  got <- f(list(), "counts", 5, count_occupancy = TRUE)
  expect_identical(got$sd, 2)
  expect_null(got$estimate_sd)
  expect_identical(f(list(), "counts", 5)$sd, 1)
  expect_identical(f(list(), "binary", 5)$sd, 1)
  expect_identical(f(list(sigma_b0 = 1), "counts", 5, count_occupancy = TRUE)$sd, 1)
  expect_identical(f(list(b0_prior = "fixed"), "counts", 5, count_occupancy = TRUE)$sd, 2)
  est <- f(list(sigma_b0 = "estimate"), "counts", 5, count_occupancy = TRUE)
  expect_identical(est[c("type", "sd", "sd_a", "sd_b", "estimate_sd")],
                   list(type = "community", sd = 1, sd_a = 2, sd_b = 2, estimate_sd = TRUE))
  expect_true(f(list(sigma_b0 = "estimate"), "binary", 5)$estimate_sd)
  expect_identical(f(list(sigma_b0 = "estimate", sigma_b0_a = 3, sigma_b0_b = 1), "counts", 5,
                     count_occupancy = TRUE)[c("sd_a", "sd_b")], list(sd_a = 3, sd_b = 1))
  expect_error(f(list(sigma_b0 = "estimate", b0_prior = "fixed"), "binary", 5),
               "requires b0_prior = 'community'")
  expect_error(f(list(sigma_b0_a = 3), "binary", 5), "require sigma_b0 = \"estimate\"")
  expect_error(f(list(sigma_b0 = "estimate", sigma_b0_b = 0), "binary", 5),
               "sigma_b0_b must be a finite positive number")
  expect_error(f(list(sigma_b0 = "wide"), "binary", 5), "sigma_b0 must be a finite positive number")
})

test_that("the intercepts' prior sd is drawn from its conjugate conditional", {
  b0 <- c(-3, -1.5, -0.2, 0.4, 1.1, 2)
  set.seed(5)
  s2 <- replicate(20000, occJSDM:::sample_sigma_b0(b0, -0.5, 2, 2))^2
  shape <- 2 + length(b0) / 2
  rate <- 2 + sum((b0 + 0.5)^2) / 2
  expect_equal(mean(1 / s2), shape / rate, tolerance = 0.02)
  expect_equal(mean(s2), rate / (shape - 1), tolerance = 0.03)
})

test_that("a shared-predictor fit with sigma_b0 = \"estimate\" draws and stores it", {
  sim <- simulate_fixture(model = "counts", n = 40, S = 4, M = 2, useSpatField = FALSE, seed = 8, count_occupancy = TRUE)
  set.seed(21)
  fit <- suppressMessages(suppressWarnings(runOccJSDM(sim$data_list, occCovariates = fixture_occ_covariates(),
    listParams = list(n_factors = 2L), MCMCparams = FIXTURE_MCMC, listPriors = list(sigma_b0 = "estimate"),
    countModel = list(occupancy = TRUE, offset = "Effort"))))
  s <- fit$results_output$jsdm_output$sigma_b0_output
  expect_equal(dim(s), c(FIXTURE_MCMC$niter, FIXTURE_MCMC$nchain))
  expect_true(all(is.finite(s) & s > 0))
  expect_gt(length(unique(as.vector(s))), 1)
  expect_true(fit$infos$intercept_prior$estimate_sd)
  diag <- returnConvergenceDiagnostics(fit)
  expect_true("sigma_b0" %in% diag$param)
  set.seed(21); fixed <- shared_fit(sim)
  expect_identical(fixed$infos$intercept_prior$sd, 2)
  expect_null(fixed$results_output$jsdm_output$sigma_b0_output)
  expect_false("sigma_b0" %in% returnConvergenceDiagnostics(fixed)$param)
})

test_that("count_tau0_prior defaults to \"community\", and refuses count_tau0_sd", {
  f <- occJSDM:::read_count_tau_prior
  expect_identical(f(list(), shared)$tau0_prior, "community")
  expect_null(f(list(count_tau0_sd = 2), shared)$tau0_prior)
  got <- f(list(count_tau0_prior = "community"), shared)
  expect_identical(got[c("tau0_sd", "tau_sd", "tau0_prior", "tau0_mean")],
                   list(tau0_sd = 1, tau_sd = 1, tau0_prior = "community", tau0_mean = 0))
  expect_null(f(list(count_tau0_prior = "fixed"), shared)$tau0_prior)
  expect_error(f(list(count_tau0_prior = "community", count_tau0_sd = 1), shared), "cannot be set")
  expect_error(f(list(count_tau0_prior = "wide"), shared), "must be \"fixed\" or \"community\"")
  expect_error(f(list(count_tau0_prior = "community"), plain), "requires countModel with occupancy = TRUE")
})

test_that("the community prior on tau_0 is drawn from its conjugate conditionals", {
  tau0 <- c(-1, 0.2, 0.8, 1.1, 1.9, 2.5)
  set.seed(9)
  m <- replicate(20000, occJSDM:::count_tau0_community_draw(tau0, 0.5)$m)
  h <- occJSDM:::count_tau0_community_hyper
  precision <- length(tau0) / 0.5 + 1 / h$m_sd^2
  expect_equal(mean(m), (sum(tau0) / 0.5 + h$m_mean / h$m_sd^2) / precision, tolerance = 0.01)
  expect_equal(var(m), 1 / precision, tolerance = 0.05)
})

test_that("the tau_0 prior mean enters the tau draw and the move ratios", {
  set.seed(3)
  eta <- matrix(rnorm(20), 10, 2); S0 <- matrix(runif(20), 10, 2); S1 <- matrix(rnorm(20), 10, 2)
  f <- occJSDM:::count_tau_draw
  set.seed(1); a <- f(eta, S0, S1, 1, 1, tau0_mean = 0)
  set.seed(1); b <- f(eta, S0, S1, 1, 1)
  expect_identical(a, b)
  set.seed(1); c3 <- f(eta, S0, S1, 1, 1, tau0_mean = 3)
  expect_true(all(c3$tau0 > a$tau0))
  l1 <- matrix(-1, 10, 2); l0 <- matrix(-0.5, 10, 2)
  r <- occJSDM:::count_centre_logratio
  d <- c(0.3, -0.2); tau0 <- c(1, 2); tau <- c(0.5, 1)
  diff <- r(d, eta, l1, l0, c(0, 0), 0, 1, tau0, tau, 1, tau0_mean = 1.5) - r(d, eta, l1, l0, c(0, 0), 0, 1, tau0, tau, 1)
  expect_equal(diff, dnorm(tau0 - tau * d, 1.5, 1, log = TRUE) - dnorm(tau0, 1.5, 1, log = TRUE) -
                 (dnorm(tau0 - tau * d, 0, 1, log = TRUE) - dnorm(tau0, 0, 1, log = TRUE)))
})

test_that("a shared-predictor fit with the community tau_0 prior draws and stores it", {
  sim <- simulate_fixture(model = "counts", n = 40, S = 4, M = 2, useSpatField = FALSE, seed = 8, count_occupancy = TRUE)
  set.seed(21)
  fit <- suppressMessages(suppressWarnings(runOccJSDM(sim$data_list, occCovariates = fixture_occ_covariates(),
    listParams = list(n_factors = 2L), MCMCparams = FIXTURE_MCMC, listPriors = list(count_tau0_prior = "community"),
    countModel = list(occupancy = TRUE, offset = "Effort"))))
  jsdm <- fit$results_output$jsdm_output
  for (nm in c("count_tau0_mean_output", "count_tau0_sd_output")) {
    expect_equal(dim(jsdm[[nm]]), c(FIXTURE_MCMC$niter, FIXTURE_MCMC$nchain))
    expect_true(all(is.finite(jsdm[[nm]])))
  }
  expect_true(all(jsdm$count_tau0_sd_output > 0))
  expect_identical(fit$infos$count$tau0_prior, "community")
  set.seed(21); default <- shared_fit(sim)
  expect_identical(default$results_output, fit$results_output)
  set.seed(21)
  fixed <- suppressMessages(suppressWarnings(runOccJSDM(sim$data_list, occCovariates = fixture_occ_covariates(),
    listParams = list(n_factors = 2L), MCMCparams = FIXTURE_MCMC, listPriors = list(count_tau0_prior = "fixed"),
    countModel = list(occupancy = TRUE, offset = "Effort"))))
  expect_null(fixed$results_output$jsdm_output$count_tau0_mean_output)
  expect_null(fixed$infos$count$tau0_prior)
})
