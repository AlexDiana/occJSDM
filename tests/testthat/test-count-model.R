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
