# Stage 2 of the count model: the plain count JSDM fitted through
# runOccJSDM(). Design: dev/superpowers/specs/2026-11-12-count-model-design.md.

info <- data.frame(Site = c("a", "a", "b"), days = c(1, 2, 4), bad = c(1, 0, 2))

test_that("countModel is read with family defaulting and occupancy required", {
  expect_null(occJSDM:::read_count_model(NULL, info))
  got <- occJSDM:::read_count_model(list(occupancy = FALSE, offset = "days"), info)
  expect_identical(got$family, "negbin")
  expect_false(got$occupancy)
  expect_equal(got$log_effort, log(c(1, 2, 4)))
  expect_equal(occJSDM:::read_count_model(list(occupancy = FALSE), info)$log_effort, c(0, 0, 0))
})

test_that("countModel fails with a message that says what to change", {
  f <- function(x) occJSDM:::read_count_model(x, info)
  expect_error(f("negbin"), "must be NULL or a list")
  expect_error(f(list(family = "negbin")), "occupancy must be TRUE or FALSE")
  expect_error(f(list(occupancy = NA)), "occupancy must be TRUE or FALSE")
  expect_error(f(list(occupancy = TRUE)), "not available yet")
  expect_error(f(list(occupancy = FALSE, family = "poisson")), "family must be \"negbin\"")
  expect_error(f(list(occupancy = FALSE, effort = "days")), "unknown entries: effort")
  expect_error(f(list(occupancy = FALSE, offset = "hours")), "must name one column of data\\$info")
  expect_error(f(list(occupancy = FALSE, offset = "bad")), "data\\$info\\$bad must be finite and positive")
})

test_that("the count response must be whole numbers of at least zero", {
  expect_silent(occJSDM:::check_count_response(matrix(c(0, 3, 250, 1), 2)))
  for (bad in list(c(0, 1.5), c(0, -1)))
    expect_error(occJSDM:::check_count_response(matrix(bad, 2)), "whole numbers of at least 0")
})

test_that("a missing count is allowed and a species with no counts is not", {
  expect_silent(occJSDM:::check_count_response(matrix(c(0, NA, 4, 1), 2)))
  expect_error(occJSDM:::check_count_response(matrix(c(NA, NA, 4, 1), 2)), "at least one count")
})

test_that("the size prior is a count-only setting", {
  expect_identical(occJSDM:::read_size_prior(list(), TRUE), 0.5)
  expect_identical(occJSDM:::read_size_prior(list(size_prior_sd = 0.25), TRUE), 0.25)
  expect_error(occJSDM:::read_size_prior(list(size_prior_sd = 0), TRUE), "finite positive number")
  expect_error(occJSDM:::read_size_prior(list(size_prior_sd = 1), FALSE), "requires countModel")
  expect_null(occJSDM:::read_size_prior(list(), FALSE))
})

test_that("the simulator draws counts per sample row with an effort column", {
  sim <- simulate_fixture(model = "counts", n = 30, S = 3, M = 2, seed = 4)
  info <- sim$data_list$info
  y <- sim$data_list$OTU
  expect_identical(nrow(y), 60L)
  expect_identical(info$Site, rep(1:30, each = 2))
  expect_true(all(info$Effort > 0))
  expect_true(all(y >= 0 & y == round(y)))
  expect_equal(sim$true_params$size_true, rep(2, 3))
  expect_identical(simulate_fixture(model = "counts", n = 30, S = 3, M = 2, seed = 4), sim)
  eta <- sim$true_params$jsdmParams_true$eta
  expect_gt(stats::cor(as.vector(log1p(y)), as.vector(eta[info$Site, ] + log(info$Effort))), 0.5)
})

test_that("a count simulation needs one positive size per species", {
  settings <- list(n = 5, S = 2, g = 1, M = rep(1, 5), P = 1, K = 1, ncov_psi = 1, ncov_theta = 1)
  jsdm <- list(gt = 1, d = 0, ds = 0, sigma_b = 1, sigma_bs = 1, sigma_ts = 1, sigma_h = 1,
               sigma_s = 1, l_s = 1, tau = rep(1, 2), rnb = c(1, -1), useSpatField = FALSE)
  expect_error(simulateOccJSDMData(settings, list(), jsdm, "counts"),
               "rnb must give one positive size per species")
})

count_setup <- function(data, ...) {
  old <- options(occJSDM.return_count_setup = TRUE)
  on.exit(options(old))
  suppressMessages(runOccJSDM(data, ...))
}

test_that("count rows are tied to their own site whatever their order", {
  info <- data.frame(Site = c("b", "a", "b", "c", "a"), elev = c(20, 10, 20, 30, 10),
                     days = c(1, 2, 3, 4, 5))
  y <- matrix(c(5, 0, 7, 2, 1, 0, 0, 3, 9, 4), 5, 2, dimnames = list(NULL, c("s1", "s2")))
  got <- count_setup(list(info = info, OTU = y), occCovariates = "elev",
                     countModel = list(occupancy = FALSE, offset = "days"))
  expect_identical(got$model, "counts")
  expect_identical(as.character(got$siteNames), c("a", "b", "c"))
  expect_identical(got$count$site_index, c(1L, 1L, 2L, 2L, 3L))
  expect_equal(unname(got$count$y[, "s1"]), c(0, 1, 5, 7, 2))
  expect_equal(got$count$log_effort, log(c(2, 5, 1, 3, 4)))
  expect_identical(nrow(got$X_psi), 3L)
  expect_identical(order(got$X_psi[, 1]), 1:3)
  expect_identical(got$intercept_prior$type, "community")
})

test_that("count data without a Site column are one sample per site", {
  y <- matrix(c(3, 0, 12, 1), 4, 1, dimnames = list(NULL, "s1"))
  got <- count_setup(list(info = data.frame(elev = 1:4), OTU = y), occCovariates = "elev",
                     countModel = list(occupancy = FALSE))
  expect_identical(got$count$site_index, 1:4)
  expect_equal(got$count$log_effort, rep(0, 4))
  expect_null(got$intercept_prior$type)
})

test_that("a count model is fitted only when asked for", {
  info <- data.frame(Site = 1:6, elev = 1:6)
  counts <- matrix(c(3, 0, 12, 1, 0, 7), 6, 1, dimnames = list(NULL, "s1"))
  expect_error(suppressMessages(runOccJSDM(list(info = info, OTU = counts))),
               "fits counts only when asked")
  zero_one <- matrix(c(1, 0, 1, 1, 0, 0), 6, 1, dimnames = list(NULL, "s1"))
  expect_identical(suppressMessages(occJSDM:::inferDataModel(list(info = info, OTU = zero_one))), "binary")
  expect_identical(count_setup(list(info = info, OTU = zero_one),
                               countModel = list(occupancy = FALSE))$model, "counts")
})

test_that("count fits refuse what they cannot use", {
  info <- data.frame(Site = 1:4, elev = 1:4)
  y <- matrix(c(3, 0, 12, 1), 4, 1, dimnames = list(NULL, "s1"))
  expect_error(count_setup(list(info = info, OTU = y), collCovariates = "elev",
                           countModel = list(occupancy = FALSE)), "collCovariates are not used")
  expect_error(count_setup(list(info = info, OTU = y + 0.5), countModel = list(occupancy = FALSE)),
               "whole numbers of at least 0")
})

test_that("every count row is a sample and size_prior_sd needs countModel", {
  info <- data.frame(Site = c(2, 1, 2, 1), Sample = c(1, 1, 1, 1))
  y <- matrix(c(4, 1, 6, 0), 4, 1, dimnames = list(NULL, "s1"))
  got <- count_setup(list(info = info, OTU = y), countModel = list(occupancy = FALSE))
  expect_identical(got$count$site_index, c(1L, 1L, 2L, 2L))
  expect_equal(unname(got$count$y[, "s1"]), c(1, 0, 4, 6))
  expect_error(suppressMessages(runOccJSDM(list(info = data.frame(Site = 1:4), OTU = (y > 0) * 1),
                                           listPriors = list(size_prior_sd = 1))),
               "size_prior_sd requires countModel")
})

test_that("count_working_response sums the Polya-Gamma terms of a site's samples", {
  set.seed(3)
  site_index <- c(1L, 1L, 2L, 3L, 3L, 3L)
  y <- matrix(stats::rnbinom(12, size = 2, mu = 4), 6, 2)
  eta <- matrix(stats::rnorm(6), 3, 2)
  size <- c(0.7, 3)
  log_effort <- log(c(1, 2, 1, 0.5, 1, 4))
  setOccJSDMSeed(5L)
  got <- occJSDM:::count_working_response(y, eta, size, site_index, log_effort)
  o <- outer(log_effort, log(size), "-")
  setOccJSDMSeed(5L)
  omega <- samplePGcount_cpp(sweep(y, 2, size, "+"), eta[site_index, ] + o)
  expect_equal(got$Omega, unname(rowsum(omega, site_index)))
  expect_equal(got$k, unname(rowsum(sweep(y, 2, size, "-") / 2 - omega * o, site_index)))
  expect_identical(dim(got$k), c(3L, 2L))
  expect_true(all(got$Omega > 0))
})

count_fit <- function(sim, ...) fit_fixture(sim, spatial = FALSE,
  countModel = list(occupancy = FALSE, offset = "Effort"), ...)

test_that("a missing count adds nothing to the working response", {
  set.seed(3)
  site_index <- c(1L, 1L, 2L, 3L, 3L, 3L)
  y <- matrix(stats::rnbinom(12, size = 2, mu = 4), 6, 2)
  y[2, 1] <- NA   # one of the two rows of site 1
  y[3, 2] <- NA   # the only row of site 2
  eta <- matrix(stats::rnorm(6), 3, 2)
  size <- c(0.7, 3)
  log_effort <- log(c(1, 2, 1, 0.5, 1, 4))
  setOccJSDMSeed(5L)
  got <- occJSDM:::count_working_response(y, eta, size, site_index, log_effort)
  o <- outer(log_effort, log(size), "-")
  seen <- !is.na(y)
  y0 <- replace(y, !seen, 0)
  setOccJSDMSeed(5L)
  omega <- samplePGcount_cpp(sweep(y0, 2, size, "+"), eta[site_index, ] + o) * seen
  expect_equal(got$Omega, unname(rowsum(omega, site_index)))
  expect_equal(got$k, unname(rowsum((sweep(y0, 2, size, "-") / 2 - omega * o) * seen, site_index)))
  expect_identical(got$Omega[2, 2], 0)
  expect_identical(got$k[2, 2], 0)
})

test_that("a count fit runs, stores the size and reproduces from its seed", {
  sim <- simulate_fixture(model = "counts", n = 40, S = 4, M = 2, useSpatField = FALSE, seed = 8)
  sim$data_list$OTU[, 1] <- 0
  sim$data_list$OTU[, 2] <- sim$data_list$OTU[, 2] + 400
  set.seed(21); fit <- count_fit(sim)
  jsdm <- fit$results_output$jsdm_output
  expect_identical(fit$infos$model, "counts")
  expect_equal(dim(jsdm$size_output), c(4L, FIXTURE_MCMC$niter, FIXTURE_MCMC$nchain))
  expect_true(all(is.finite(jsdm$size_output)) && all(jsdm$size_output > 0))
  expect_true(all(is.finite(jsdm$B0_output)))
  expect_true(is.finite(fit$results_output$WAIC))
  expect_null(fit$results_output$psi_output)
  expect_identical(fit$infos$count$observed_zeros[1], 80L)
  expect_equal(dim(fit$infos$count$size_acceptance), c(4L, FIXTURE_MCMC$nchain))
  set.seed(21); again <- count_fit(sim)
  expect_identical(again$results_output, fit$results_output)
})

test_that("the effort offset changes a count fit and other models gain nothing", {
  sim <- simulate_fixture(model = "counts", n = 40, S = 3, M = 1, useSpatField = FALSE, seed = 9)
  set.seed(5); with_effort <- count_fit(sim)
  set.seed(5); without <- fit_fixture(sim, spatial = FALSE, countModel = list(occupancy = FALSE))
  expect_false(identical(with_effort$results_output$jsdm_output$B0_output,
                         without$results_output$jsdm_output$B0_output))
  binary <- fit_fixture(simulate_fixture(model = "binary", seed = 2))
  expect_null(binary$results_output$jsdm_output$size_output)
  expect_null(binary$results_output$jsdm_output$zeros_output)
  expect_null(binary$infos$count)
})

test_that("a count fit with one species uses the fixed intercept prior", {
  set.seed(3)
  info <- data.frame(Site = 1:30, elev = stats::rnorm(30))
  y <- matrix(stats::rnbinom(30, size = 2, mu = 5), 30, 1, dimnames = list(NULL, "s1"))
  fit <- suppressMessages(suppressWarnings(runOccJSDM(list(info = info, OTU = y), occCovariates = "elev",
    countModel = list(occupancy = FALSE), MCMCparams = FIXTURE_MCMC)))
  expect_null(fit$infos$intercept_prior$type)
  expect_true(all(is.finite(fit$results_output$jsdm_output$size_output)))
})

test_that("a count fit with missing counts runs, with and without a spatial field", {
  for (spatial in c(FALSE, TRUE)) {
    sim <- simulate_fixture(model = "counts", n = 40, S = 4, M = 2, useSpatField = spatial, seed = 8)
    y <- sim$data_list$OTU
    sites <- unique(sim$data_list$info$Site)
    set.seed(4); y[sample(length(y), 60)] <- NA
    y[sim$data_list$info$Site %in% sites[1:5], 1] <- NA   # species 1 not counted at five sites
    y[sim$data_list$info$Site == sites[6], ] <- NA        # one site with no counts at all
    sim$data_list$OTU <- y
    set.seed(21)
    fit <- fit_fixture(sim, spatial = spatial, countModel = list(occupancy = FALSE, offset = "Effort"))
    jsdm <- fit$results_output$jsdm_output
    expect_true(all(is.finite(jsdm$size_output)) && all(jsdm$size_output > 0))
    expect_true(all(is.finite(jsdm$B0_output)))
    expect_true(is.finite(fit$results_output$WAIC))
    expect_true(anyNA(fit$infos$count$y))
    expect_identical(fit$infos$count$observed_zeros, as.integer(colSums(y == 0, na.rm = TRUE)))
    expect_true(all(jsdm$zeros_output <= colSums(!is.na(y))))
  }
})
