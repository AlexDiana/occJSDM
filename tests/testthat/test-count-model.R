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
  for (bad in list(c(0, 1.5), c(0, -1), c(0, NA)))
    expect_error(occJSDM:::check_count_response(matrix(bad, 2)), "whole numbers of at least 0")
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
