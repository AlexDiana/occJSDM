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
  omega2 <- matrix(0, 6, 2)
  omega2[occupied] <- samplePGcount_cpp(matrix(sweep(y0, 2, size, "+")[occupied], ncol = 1),
                                        matrix((a[site_index, ] + o)[occupied], ncol = 1))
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

test_that("zeros as absences: the site log-likelihoods are the hurdle's", {
  a <- occJSDM:::count_abundance_predictor(eta, tau0, tau)
  log_mean <- occJSDM:::count_log_mean(a, site_index, log_effort)
  mixed <- occJSDM:::count_occupancy_loglik(y, log_mean, size, site_index, 3L)
  got <- occJSDM:::count_occupancy_loglik(y, log_mean, size, site_index, 3L, zeros = "absence")
  p0 <- matrix(stats::dnbinom(0, size = rep(size, each = 6), mu = as.vector(exp(log_mean)), log = TRUE), 6, 2)
  p0[is.na(y)] <- 0
  log_p0 <- unname(rowsum(p0, site_index))
  positive <- mixed$l0 == -Inf
  observed <- unname(rowsum(1 * !is.na(y), site_index)) > 0
  expect_equal(got$l1[positive], mixed$l1[positive] - log(-expm1(log_p0[positive])))
  expect_true(all(got$l1[!positive & observed] == -Inf))
  expect_identical(got$l1[!observed], 0)
  expect_identical(got$l0, mixed$l0)
  marginal <- occJSDM:::count_occupancy_marginal(eta, got$l1, got$l0)
  psi <- stats::plogis(eta)
  expect_equal(marginal[positive], log(psi[positive]) + got$l1[positive])
  expect_equal(marginal[!positive & observed], log(1 - psi[!positive & observed]))
  expect_error(occJSDM:::count_occupancy_loglik(y, log_mean, size, site_index, 3L, zeros = "all"), "zeros must be")
})

test_that("the number of all-zero copies is geometric", {
  set.seed(6)
  log_p0 <- matrix(log(c(0.2, 0.9, 0.995)), 20000, 3, byrow = TRUE)
  m <- occJSDM:::count_truncation_draw(log_p0)
  p0 <- exp(log_p0[1, ])
  expect_lt(max(abs(colMeans(m) / (p0 / (1 - p0)) - 1)), 0.04)
  expect_true(all(m >= 0 & m == round(m)))
})

test_that("the augmented Gibbs draws of tau_0 match the truncated posterior", {
  # one species, tau and size fixed, 25 present sites with one sample each: the posterior of tau_0
  # under the zero-truncated likelihood, on a grid, against 20,000 augmented Gibbs iterations
  set.seed(31)
  n <- 25
  e <- stats::rnorm(n)
  yy <- matrix(pmax(1, stats::rnbinom(n, size = 1.2, mu = 1)), n, 1)
  grid <- seq(-4, 3, by = 0.002)
  logpost <- vapply(grid, function(t0) {
    mu <- exp(t0 + 0.8 * e)
    sum(stats::dnbinom(yy, size = 1.2, mu = mu, log = TRUE) - log(1 - stats::dnbinom(0, size = 1.2, mu = mu))) +
      stats::dnorm(t0, 0, 2, log = TRUE)
  }, 0)
  w <- exp(logpost - max(logpost)); w <- w / sum(w)
  draws <- occJSDM:::count_truncation_gibbs_check(yy, e, tau = 0.8, size = 1.2, tau0_sd = 2, iter = 20000L)
  expect_lt(abs(mean(draws) - sum(w * grid)), 0.02)
  expect_lt(abs(stats::sd(draws) - sqrt(sum(w * grid^2) - sum(w * grid)^2)), 0.02)
})

test_that("zeros as absences: the Gaussian form of the working response sums the augmented terms", {
  z <- cbind(c(0, 1, 1), c(1, 0, 1))
  m <- cbind(c(0, 2, 1), c(3, 0, 0))
  setOccJSDMSeed(5L)
  got <- occJSDM:::count_occupancy_working_response(y, z, eta, tau0, tau, size, site_index, log_effort, m = m)
  occupied <- z[site_index, ] == 1 & !is.na(y)
  y0 <- replace(y, is.na(y), 0)
  o <- outer(log_effort, log(size), "-")
  setOccJSDMSeed(5L)
  omega1 <- samplePGvariables_parallel(eta)
  a <- occJSDM:::count_abundance_predictor(eta, tau0, tau)
  omega2 <- matrix(0, 6, 2)
  omega2[occupied] <- samplePGcount_cpp(matrix(sweep(y0, 2, size, "+")[occupied], ncol = 1),
                                        matrix((a[site_index, ] + o)[occupied], ncol = 1))
  copies <- m[site_index, ] * occupied
  some <- copies > 0
  omega_c <- matrix(0, 6, 2)
  omega_c[some] <- samplePGcount_cpp(matrix(sweep(copies, 2, size, "*")[some], ncol = 1),
                                     matrix((a[site_index, ] + o)[some], ncol = 1))
  augmented <- function(e) {
    phi <- sweep(sweep(e, 2, tau, "*"), 2, tau0, "+")[site_index, ] + o
    (z - 0.5) * e - omega1 * e^2 / 2 +
      unname(rowsum((sweep(y0, 2, size, "-") / 2 * phi - omega2 * phi^2 / 2) * occupied, site_index)) +
      unname(rowsum(-sweep(copies, 2, size, "*") / 2 * phi - omega_c * phi^2 / 2, site_index))
  }
  gaussian <- function(e) got$k * e - got$Omega * e^2 / 2
  other <- eta + 0.7
  expect_equal(augmented(other) - augmented(eta), gaussian(other) - gaussian(eta))
})

test_that("the size step with the truncation term matches a direct Metropolis ratio", {
  set.seed(17)
  site_index2 <- rep(1:4, each = 2)
  yy <- cbind(c(0, 3, 0, 0, 1, 0, 2, 5), c(4, 0, 0, 1, 0, 0, 0, 2))
  log_mean <- matrix(stats::rnorm(16, 0.3, 0.5), 8, 2)
  include <- matrix(TRUE, 8, 2)
  r <- c(1.5, 0.7); step <- c(0.4, 0.6)
  set.seed(5)
  got <- occJSDM:::count_size_step(r, yy, log_mean, include, 0.5, step, adapt = FALSE, t = 0L,
                                   site_index = site_index2)
  set.seed(5)
  zz <- stats::rnorm(2); u <- stats::runif(2)
  proposed <- r * exp(step * zz)
  loglik <- function(size) vapply(1:2, function(s) {
    mu <- exp(log_mean[, s])
    ll <- sum(stats::dnbinom(yy[, s], size = size[s], mu = mu, log = TRUE))
    for (i in 1:4) {
      rows <- site_index2 == i
      if (any(yy[rows, s] > 0)) ll <- ll - log(1 - prod(stats::dnbinom(0, size = size[s], mu = mu[rows])))
    }
    ll
  }, 0)
  prior <- function(size) -1 / (2 * 0.5^2 * size) - log(size) / 2
  ratio <- loglik(proposed) - loglik(r) + prior(proposed) - prior(r)
  expect_equal(got$accepted, log(u) < ratio)
  expect_equal(got$r, ifelse(log(u) < ratio, proposed, r))
  set.seed(5)
  plain <- occJSDM:::count_size_step(r, yy, log_mean, include, 0.5, step, adapt = FALSE, t = 0L)
  set.seed(5)
  expect_identical(occJSDM:::count_size_step(r, yy, log_mean, include, 0.5, step, adapt = FALSE, t = 0L,
                                             site_index = NULL), plain)
})

test_that("the zero replicate of a present site keeps at least one positive count", {
  set.seed(3)
  site_index2 <- rep(1:3, each = 3)
  p0 <- matrix(c(0.9, 0.95, 0.99, 0.5, 0.5, 0.5, 0.99, 0.99, 0), 9, 1)
  observed <- matrix(c(rep(TRUE, 8), FALSE), 9, 1)
  present <- matrix(c(1, 1, 1), 3, 1) == 1
  draws <- replicate(4000, occJSDM:::count_zero_replicate_absence(p0, observed, site_index2, present)[, 1])
  per_site <- rowsum(1 * !draws[observed[, 1], ], site_index2[observed[, 1]])
  expect_true(all(per_site >= 1))
  expect_false(any(draws[9, ]))
  # conditioned on not all zero, row 1 of site 2 is zero with probability 0.5 * 0.75 / 0.875
  expect_lt(abs(mean(draws[4, ]) - 0.5 * 0.75 / 0.875), 0.03)
})

test_that("the size step under a community prior matches a direct Metropolis ratio", {
  set.seed(17)
  yy <- matrix(stats::rnbinom(16, size = 2, mu = 3), 8, 2)
  log_mean <- matrix(stats::rnorm(16, 1, 0.3), 8, 2)
  include <- matrix(TRUE, 8, 2)
  r <- c(1.5, 0.7); step <- c(0.4, 0.6)
  prior <- list(mean = 1.2, sd = 0.8)
  set.seed(5)
  got <- occJSDM:::count_size_step(r, yy, log_mean, include, 0.5, step, adapt = FALSE, t = 0L, prior = prior)
  set.seed(5)
  zz <- stats::rnorm(2); u <- stats::runif(2)
  proposed <- r * exp(step * zz)
  loglik <- function(size) colSums(stats::dnbinom(yy, size = rep(size, each = 8), mu = exp(log_mean), log = TRUE))
  ratio <- loglik(proposed) - loglik(r) + stats::dnorm(log(proposed), 1.2, 0.8, log = TRUE) -
    stats::dnorm(log(r), 1.2, 0.8, log = TRUE)
  expect_equal(got$r, ifelse(log(u) < ratio, proposed, r))
})

test_that("the community prior's mean and variance are drawn from their conjugate conditionals", {
  set.seed(23)
  size <- exp(c(0.5, 1.5, 2, -0.3, 1))
  s2 <- 0.6
  draws <- replicate(20000, unlist(occJSDM:::count_size_community_draw(size, s2)))
  x <- log(size)
  precision <- 5 / s2 + 1 / 4
  expect_lt(abs(mean(draws["m", ]) - (sum(x) / s2 + 2 / 4) / precision), 0.01)
  expect_lt(abs(stats::var(draws["m", ]) / (1 / precision) - 1), 0.04)
  # s2 given m is inverse gamma; check E(1 / s2 | m) = shape / rate averaged over the m draws
  shape <- 2 + 5 / 2
  rate <- 1 + colSums((matrix(x, 5, 20000) - rep(draws["m", ], each = 5))^2) / 2
  expect_lt(abs(mean(1 / draws["s2", ]) / mean(shape / rate) - 1), 0.02)
})
