# The pieces of the shared-predictor count model (R/count_occupancy.R),
# each pinned against a direct calculation.

site_index <- c(1L, 1L, 2L, 3L, 3L, 3L)
log_effort <- log(c(1, 2, 1, 0.5, 1, 4))
size <- c(0.7, 3)
tau0 <- c(0.4, -0.2)
tau <- c(0.8, 1.3)
set.seed(3)
eta <- matrix(stats::rnorm(6), 3, 2)
y <- cbind(c(0, 0, 4, 0, NA, 0), c(2, 0, 0, NA, NA, NA))

test_that("the site log-likelihoods sum a site's observed counts", {
  a <- occJSDM:::count_abundance_predictor(eta, tau0, tau)
  expect_equal(a, sweep(sweep(eta, 2, tau, "*"), 2, tau0, "+"))
  log_mean <- occJSDM:::count_log_mean(a, site_index, log_effort)
  got <- occJSDM:::count_occupancy_loglik(y, log_mean, size, site_index, 3L)
  direct <- stats::dnbinom(y, size = rep(size, each = 6), mu = exp(log_mean), log = TRUE)
  direct[is.na(direct)] <- 0
  expect_equal(got$l1, unname(rowsum(direct, site_index)))
  expect_equal(unname(got$l0), cbind(c(0, -Inf, 0), c(-Inf, 0, 0)))
  expect_identical(got$l1[3, 2], 0)   # no count of species 2 at site 3
  marginal <- occJSDM:::count_occupancy_marginal(eta, got$l1, got$l0)
  expect_equal(marginal, log(stats::plogis(eta) * exp(got$l1) + stats::plogis(-eta) * exp(got$l0)))
})

test_that("the occupancy state follows its conditional", {
  set.seed(1)
  draw <- function(l1, l0) mean(occJSDM:::count_occupancy_z(matrix(0.3, 20000, 1), matrix(l1, 20000, 1), matrix(l0, 20000, 1)))
  expect_identical(draw(-5, -Inf), 1)                          # a positive count
  expect_lt(abs(draw(0, 0) - stats::plogis(0.3)), 0.015)       # no count at the site
  expect_lt(abs(draw(log(0.2), 0) - stats::plogis(0.3 + log(0.2))), 0.015)
})

test_that("a zero count from more effort is stronger evidence of absence", {
  # two sites with one zero count each, the same predictor, efforts 1 and 4
  log_mean <- occJSDM:::count_log_mean(matrix(0.4, 2, 1), 1:2, log(c(1, 4)))
  ll <- occJSDM:::count_occupancy_loglik(matrix(0, 2, 1), log_mean, 2, 1:2, 2L)
  expect_lt(ll$l1[2, 1], ll$l1[1, 1])
  expect_equal(ll$l1[2, 1], stats::dnbinom(0, size = 2, mu = 4 * exp(0.4), log = TRUE))
  present <- stats::plogis(0.3 + ll$l1[, 1])     # the probability count_occupancy_z() uses
  expect_lt(present[2], present[1])
  expect_lt(present[1], stats::plogis(0.3))
})

test_that("k and Omega add the occupancy term to the count term of occupied cells", {
  z <- cbind(c(0, 1, 1), c(1, 0, 1))
  setOccJSDMSeed(5L)
  got <- occJSDM:::count_occupancy_working_response(y, z, eta, tau0, tau, size, site_index, log_effort)
  a <- occJSDM:::count_abundance_predictor(eta, tau0, tau)
  occupied <- z[site_index, ] == 1 & !is.na(y)
  y0 <- replace(y, is.na(y), 0)
  o <- outer(log_effort, log(size), "-")
  setOccJSDMSeed(5L)
  omega1 <- samplePGvariables_parallel(eta)
  omega2 <- samplePGcount_cpp(sweep(y0, 2, size, "+"), a[site_index, ] + o) * occupied
  S0 <- unname(rowsum(omega2, site_index))
  S1 <- unname(rowsum((sweep(y0, 2, size, "-") / 2 - omega2 * o) * occupied, site_index))
  expect_equal(got$S0, S0)
  expect_equal(got$S1, S1)
  expect_equal(got$Omega, omega1 + sweep(S0, 2, tau^2, "*"))
  expect_equal(got$k, (z - 0.5) + sweep(S1 - sweep(S0, 2, tau0, "*"), 2, tau, "*"))
  expect_identical(got$S0[1, 1], 0)   # unoccupied: no count term
  # the Gaussian form in eta equals the sum of the augmented terms, up to a constant
  augmented <- function(e) {
    phi <- sweep(sweep(e, 2, tau, "*"), 2, tau0, "+")[site_index, ] + o
    (z - 0.5) * e - omega1 * e^2 / 2 +
      unname(rowsum((sweep(y0, 2, size, "-") / 2 * phi - omega2 * phi^2 / 2) * occupied, site_index))
  }
  gaussian <- function(e) got$k * e - got$Omega * e^2 / 2
  other <- eta + 0.7
  expect_equal(augmented(other) - augmented(eta), gaussian(other) - gaussian(eta))
})

test_that("tau_0 and tau are drawn from their truncated bivariate normal", {
  skip_if_not_installed("MASS")
  set.seed(8)
  n <- 40
  e <- matrix(stats::rnorm(n), n, 1)
  S0 <- matrix(stats::rexp(n, 2), n, 1)
  S1 <- matrix(stats::rnorm(n, 0.02, 0.3), n, 1)   # small, so that tau's untruncated mean is within reach of zero
  draws <- replicate(20000, unlist(occJSDM:::count_tau_draw(e, S0, S1, 2, 1)))
  D <- cbind(1, e)
  V <- solve(crossprod(D * S0[, 1], D) + diag(c(1 / 4, 1)))
  m <- V %*% crossprod(D, S1)
  ref <- MASS::mvrnorm(400000, m, V)
  ref <- ref[ref[, 2] > 0, ]
  expect_true(all(draws["tau", ] > 0))
  expect_lt(max(abs(rowMeans(draws) - colMeans(ref))), 0.02)
  expect_lt(max(abs(apply(draws, 1, stats::sd) - apply(ref, 2, stats::sd))), 0.02)
  expect_lt(abs(stats::cor(draws[1, ], draws[2, ]) - stats::cor(ref[, 1], ref[, 2])), 0.03)
})

test_that("tau is drawn from its prior with no occupied cell, and stays positive far below zero", {
  set.seed(9)
  nothing <- matrix(0, 10, 4000)
  prior <- occJSDM:::count_tau_draw(matrix(stats::rnorm(40000), 10, 4000), nothing, nothing, 2, 1)
  expect_lt(abs(stats::sd(prior$tau0) - 2), 0.1)
  expect_lt(abs(mean(prior$tau) - sqrt(2 / pi)), 0.04)
  e <- matrix(seq(1, 3, length.out = 50), 50, 1)
  far <- occJSDM:::count_tau_draw(e, matrix(20, 50, 1), -400 * e, 2, 1)   # tau's mean is about 370 sd below zero
  expect_true(is.finite(far$tau) && far$tau > 0 && is.finite(far$tau0))
})

test_that("the shared-predictor partition is on the expected count with absences included", {
  set.seed(2)
  e <- matrix(stats::rnorm(60), 20, 3)
  tau <- c(0.5, 1, 1.5)
  direct <- apply(stats::plogis(e) * exp(sweep(e, 2, tau, "*")), 2, stats::sd)
  expect_equal(occJSDM:::SD(e, "counts_occupancy", tau), direct)
  expect_identical(occJSDM:::SD(e, "binary"), occJSDM:::SD(e, "binary", tau))
  expect_identical(occJSDM:::SD(e, "counts"), occJSDM:::SD(e, "counts", tau))
  shares <- occJSDM:::computeVariancePartitioning_stdevs(e, 0.5 * e[, 3:1], 0 * e, "counts_occupancy", tau)
  expect_equal(rowSums(shares[, c("Environmental", "Spatial", "Biotic")]), rep(1, 3), ignore_attr = TRUE)
  expect_error(occJSDM:::SD(e, "counts_occupancy"), "tau")
})
