# The Metropolis moves of the shared-predictor count model (R/count_moves.R),
# each log ratio pinned against the joint density coded separately in
# shared_log_joint().

moves_case <- function() {
  set.seed(12)
  n <- 8; S <- 2
  site_index <- rep(seq_len(n), each = 2)
  effort <- stats::runif(2 * n, 0.5, 3)
  design <- cbind(1, stats::rnorm(n), stats::rnorm(n))       # intercept, one covariate, one factor score
  own <- matrix(stats::rnorm(3 * S, 0, 0.8), 3, S)
  y <- matrix(stats::rnbinom(2 * n * S, size = 2, mu = 2), 2 * n, S)
  y[site_index %in% c(1, 2, 5), 1] <- 0
  y[site_index %in% c(3, 4), 2] <- 0
  list(n = n, S = S, site_index = site_index, effort = effort, design = design, own = own, y = y,
       tau0 = c(0.3, -0.4), tau = c(0.7, 1.2), size = c(1.5, 4),
       own_mean = rbind(rep(-0.5, S), c(0.2, -0.1), 0), own_sd = c(1, 0.5, 1), tau0_sd = 2, tau_sd = 1)
}
case_loglik <- function(case, eta, tau0 = case$tau0, tau = case$tau) {
  log_mean <- occJSDM:::count_log_mean(occJSDM:::count_abundance_predictor(eta, tau0, tau),
                                       case$site_index, log(case$effort))
  occJSDM:::count_occupancy_loglik(case$y, log_mean, case$size, case$site_index, case$n)
}

test_that("the interweaving log ratio is the joint density ratio times the Jacobian", {
  case <- moves_case()
  eta <- case$design %*% case$own
  ll <- case_loglik(case, eta)
  scale <- c(1.4, 0.6)
  got <- occJSDM:::count_interweave_logratio(scale, eta, ll$l1, ll$l0, case$own, case$own_mean, case$own_sd,
                                             case$tau, case$tau_sd)
  joint <- function(own, tau) shared_log_joint(case$y, case$site_index, case$effort, case$design, own, case$tau0, tau,
                                               case$size, case$own_mean, case$own_sd, case$tau0_sd, case$tau_sd)
  for (s in 1:2) {
    own_new <- case$own; own_new[, s] <- case$own[, s] / scale[s]
    tau_new <- case$tau; tau_new[s] <- case$tau[s] * scale[s]
    expect_equal(got[s], joint(own_new, tau_new) - joint(case$own, case$tau) + (1 - 3) * log(scale[s]))
  }
})

test_that("the interweaving step leaves the prior unchanged when there are no data", {
  set.seed(14)
  S <- 4000; n <- 5
  own_mean <- rbind(rep(-0.5, S), rep(0.3, S), 0)
  own_sd <- c(1, 0.5, 1)
  own <- own_mean + own_sd * matrix(stats::rnorm(3 * S), 3, S)
  tau <- abs(stats::rnorm(S))
  design <- cbind(1, stats::rnorm(n), stats::rnorm(n))
  nothing <- matrix(0, n, S)                                  # no counts: l1 and l0 are both 0
  state <- list(own = own, tau = tau, eta = design %*% own)
  for (i in 1:200) {
    state <- occJSDM:::count_interweave_step(state$own, state$tau, state$eta, nothing, nothing,
                                             own_mean, own_sd, 1, step = rep(0.4, S), adapt = FALSE, t = 0L)
  }
  expect_equal(state$eta, design %*% state$own)
  expect_lt(abs(mean(state$tau) - sqrt(2 / pi)), 0.04)
  expect_lt(abs(stats::sd(state$tau) - sqrt(1 - 2 / pi)), 0.04)
  expect_lt(max(abs(apply(state$own - own_mean, 1, stats::sd) - own_sd)), 0.05)
  expect_lt(max(abs(rowMeans(state$own - own_mean))), 0.06)
})

test_that("the interweaving step can be switched off and its acceptance is recorded", {
  sim <- simulate_fixture(model = "counts", n = 40, S = 4, M = 1, useSpatField = FALSE, seed = 8, count_occupancy = TRUE)
  set.seed(21); on <- shared_fit(sim)
  set.seed(21); off <- shared_fit(sim, MCMCparams = c(FIXTURE_MCMC, list(count_interweave = FALSE)))
  expect_true(on$infos$count$interweave$enabled)
  expect_equal(dim(on$infos$count$interweave$acceptance), c(4L, FIXTURE_MCMC$nchain))
  expect_false(off$infos$count$interweave$enabled)
  expect_false(identical(on$results_output$jsdm_output$count_tau_output, off$results_output$jsdm_output$count_tau_output))
  expect_true(all(is.finite(off$results_output$jsdm_output$count_tau_output)))
  set.seed(21); spatial <- shared_fit(simulate_fixture(model = "counts", n = 40, S = 4, M = 1, seed = 8, count_occupancy = TRUE), spatial = TRUE)
  expect_true(all(is.finite(spatial$results_output$jsdm_output$count_tau_output)))
})

test_that("the compensated shift leaves the expected counts alone and matches the joint density", {
  case <- moves_case()
  hyper <- list(mu_b0_mean = 0, mu_b0_sd = 2)
  mu_b0 <- -0.5
  eta <- case$design %*% case$own
  ll <- case_loglik(case, eta)
  joint <- function(own, tau0, mu) shared_log_joint(case$y, case$site_index, case$effort, case$design, own, tau0, case$tau,
                                                    case$size, case$own_mean, case$own_sd, case$tau0_sd, case$tau_sd,
                                                    mu_b0 = mu, hyper = hyper)
  delta <- 0.37
  shifted <- case$own; shifted[1, ] <- shifted[1, ] + delta
  expected <- joint(shifted, case$tau0 - case$tau * delta, mu_b0 + delta) - joint(case$own, case$tau0, mu_b0)
  got <- occJSDM:::count_shift_compensated_logratio(delta, eta, ll$l1, ll$l0, mu_b0, hyper, case$tau0, case$tau, case$tau0_sd)
  expect_equal(got, expected)
  before <- occJSDM:::count_abundance_predictor(eta, case$tau0, case$tau)
  after <- occJSDM:::count_abundance_predictor(eta + delta, case$tau0 - case$tau * delta, case$tau)
  expect_equal(after, before)
})

test_that("the centring move leaves the expected counts alone and matches the joint density", {
  case <- moves_case()
  eta <- case$design %*% case$own
  ll <- case_loglik(case, eta)
  S <- ncol(case$own)
  joint <- function(own, tau0) shared_log_joint(case$y, case$site_index, case$effort, case$design, own, tau0, case$tau,
                                                case$size, case$own_mean, case$own_sd, case$tau0_sd, case$tau_sd)
  d <- c(0.41, -0.23, rep(0, S - 2))
  got <- occJSDM:::count_centre_logratio(d, eta, ll$l1, ll$l0, case$own[1, ], case$own_mean[1, ], case$own_sd[1],
                                         case$tau0, case$tau, case$tau0_sd)
  expect_equal(got[-(1:2)], rep(0, S - 2))
  for (j in 1:2) {
    dj <- replace(numeric(S), j, d[j])
    moved <- case$own; moved[1, ] <- moved[1, ] + dj
    expect_equal(got[j], joint(moved, case$tau0 - case$tau * dj) - joint(case$own, case$tau0), info = j)
  }
  before <- occJSDM:::count_abundance_predictor(eta, case$tau0, case$tau)
  after <- occJSDM:::count_abundance_predictor(sweep(eta, 2, d, "+"), case$tau0 - case$tau * d, case$tau)
  expect_equal(after, before)
})

test_that("the centring move is on by default, can be switched off and is recorded", {
  expect_true(occJSDM:::read_count_moves(list(), list(occupancy = TRUE), list(type = "community"))$centre)
  expect_false(occJSDM:::read_count_moves(list(count_centre = FALSE), list(occupancy = TRUE), list(type = "community"))$centre)
  expect_error(occJSDM:::read_count_moves(list(count_centre = NA), list(occupancy = TRUE), list(type = "community")),
               "count_centre must be TRUE or FALSE")
  expect_error(occJSDM:::read_count_moves(list(count_centre = TRUE), list(occupancy = FALSE), list(type = "community")),
               "requires countModel with occupancy")
  sim <- simulate_fixture(model = "counts", n = 40, S = 4, M = 1, useSpatField = FALSE, seed = 8, count_occupancy = TRUE)
  set.seed(21); fit <- shared_fit(sim)
  acc <- fit$infos$count$centre$acceptance
  expect_equal(dim(acc), c(4L, FIXTURE_MCMC$nchain))
  expect_true(all(acc >= 0 & acc <= 1))
  expect_true(all(is.finite(fit$results_output$jsdm_output$count_tau0_output)))
  expect_null(shared_fit(sim, MCMCparams = c(FIXTURE_MCMC, list(count_centre = FALSE)))$infos$count$centre)
})

test_that("the recomputing shift matches the joint density", {
  case <- moves_case()
  hyper <- list(mu_b0_mean = 0, mu_b0_sd = 2)
  mu_b0 <- -0.5
  eta <- case$design %*% case$own
  joint <- function(own, mu) shared_log_joint(case$y, case$site_index, case$effort, case$design, own, case$tau0, case$tau,
                                              case$size, case$own_mean, case$own_sd, case$tau0_sd, case$tau_sd,
                                              mu_b0 = mu, hyper = hyper)
  delta <- -0.21
  shifted <- case$own; shifted[1, ] <- shifted[1, ] + delta
  got <- occJSDM:::count_shift_recompute_logratio(delta, eta, function(e) case_loglik(case, e), mu_b0, hyper)
  expect_equal(got, joint(shifted, mu_b0 + delta) - joint(case$own, mu_b0))
})

test_that("the three shift settings run and are recorded", {
  sim <- simulate_fixture(model = "counts", n = 40, S = 4, M = 1, useSpatField = FALSE, seed = 8, count_occupancy = TRUE)
  fits <- lapply(c("none", "compensated", "both"), function(mode) {
    set.seed(21); shared_fit(sim, MCMCparams = c(FIXTURE_MCMC, list(count_shift = mode)))
  })
  for (fit in fits) expect_true(all(is.finite(fit$results_output$jsdm_output$mu_b0_output)))
  expect_identical(vapply(fits, function(f) f$infos$count$shift$mode, ""), c("none", "compensated", "both"))
  expect_null(fits[[1]]$infos$count$shift$compensated)
  expect_false(is.null(fits[[2]]$infos$count$shift$compensated$acceptance))
  expect_false(is.null(fits[[3]]$infos$count$shift$recompute$acceptance))
  expect_false(identical(fits[[1]]$results_output$jsdm_output$B0_output, fits[[2]]$results_output$jsdm_output$B0_output))
  expect_false(identical(fits[[2]]$results_output$jsdm_output$B0_output, fits[[3]]$results_output$jsdm_output$B0_output))
})
