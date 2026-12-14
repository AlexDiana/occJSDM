# The Metropolis moves of the shared-predictor count model, made with the
# occupancy state summed out (dev/superpowers/specs/2026-11-12-count-model-design.md,
# "The interweaving step" and "The collapsed intercept shift in count fits";
# dev/superpowers/plans/2026-12-05-count-model-stage3.md, Tasks 7 and 8).
#
# Both run at the top of an iteration, before the occupancy draw, which then
# comes from its full conditional at the moved predictor. The Polya-Gamma
# weights need nothing, because update_jSDMcoef() draws them afresh. Each
# move's log acceptance ratio is the log joint density of the model with the
# occupancy state summed out (count_occupancy_marginal()) at the proposed
# state minus that at the current state, plus the prior terms that change.

# The acceptance rate a one-dimensional random walk is tuned to.
count_move_target_acceptance <- 0.44

# The starting step of the interweaving proposal, on the log of the factor.
count_interweave_initial_step <- 0.3

# The interweaving step: for each species, a proposal that multiplies tau by a
# factor c and divides the species' own coefficients (`own`: its intercept,
# covariate coefficients, factor loadings and spatial coefficients, one column
# per species) and its predictor by c. tau * eta does not change, so neither
# does the likelihood given presence (l1); only the occupancy probability, the
# priors and the Jacobian do. With tau * own held fixed and a symmetric walk
# on log(tau), the density of the new variables is the density of the old
# ones times tau^(1 - q), q = nrow(own), hence the last term. own_mean (q by
# S) and own_sd (length q) are the prior means and standard deviations
# sample_BBsL_cpp() uses for the same rows. Returns one log ratio per species.
count_interweave_logratio <- function(scale, eta, l1, l0, own, own_mean, own_sd, tau, tau_sd) {
  q <- nrow(own)
  eta_new <- sweep(eta, 2, scale, "/")
  own_new <- sweep(own, 2, scale, "/")
  tau_new <- tau * scale
  colSums(count_occupancy_marginal(eta_new, l1, l0) - count_occupancy_marginal(eta, l1, l0)) +
    colSums(stats::dnorm(own_new, own_mean, own_sd, log = TRUE) -
              stats::dnorm(own, own_mean, own_sd, log = TRUE)) -
    (tau_new^2 - tau^2) / (2 * tau_sd^2) +
    (1 - q) * log(scale)
}

# One interweaving proposal for every species at once, since species are
# independent given the shared quantities. Draws S normals and then S
# uniforms. With adapt = TRUE (burn-in) the log of each species' step moves
# by (acceptance probability - target) over the square root of the running
# count t, as count_size_step() adapts its step. Returns own, tau, eta, which
# species accepted, the steps and t.
count_interweave_step <- function(own, tau, eta, l1, l0, own_mean, own_sd, tau_sd, step, adapt, t) {
  S <- length(tau)
  scale <- exp(step * stats::rnorm(S))
  u <- stats::runif(S)
  lr <- count_interweave_logratio(scale, eta, l1, l0, own, own_mean, own_sd, tau, tau_sd)
  accepted <- is.finite(lr) & log(u) < lr
  if (any(accepted)) {
    own[, accepted] <- sweep(own[, accepted, drop = FALSE], 2, scale[accepted], "/")
    eta[, accepted] <- sweep(eta[, accepted, drop = FALSE], 2, scale[accepted], "/")
    tau[accepted] <- tau[accepted] * scale[accepted]
  }
  if (adapt) {
    t <- t + 1L
    alpha <- ifelse(is.finite(lr), pmin(1, exp(lr)), 0)
    step <- exp(log(step) + (alpha - count_move_target_acceptance) / sqrt(t))
    step <- pmin(pmax(step, 1e-3), 1e2)
  }
  list(own = own, tau = tau, eta = eta, accepted = accepted, step = step, t = t)
}

# The centring move: for each species, a proposal that adds d to its
# intercept and its predictor and subtracts tau * d from its tau_0, so that
# tau_0 + tau * eta, and so l1, does not change. It moves along the ridge that
# the counts leave between the intercept and tau_0, which is long for common
# species, whose predictor is far from zero at every site; it is the move a
# sampler on tau_0' = tau_0 + tau * b0 (the count part centred on the
# intercept) would make, without changing the model or its priors. Only the
# occupancy probability and the priors of the intercept and tau_0 change.
# b0_mean and b0_sd are the intercept prior's mean (mu_b0, or 0 under the
# fixed prior) and standard deviation. Returns one log ratio per species.
count_centre_logratio <- function(d, eta, l1, l0, b0, b0_mean, b0_sd, tau0, tau, tau0_sd,
                                  tau0_mean = 0) {
  eta_new <- sweep(eta, 2, d, "+")
  colSums(count_occupancy_marginal(eta_new, l1, l0) - count_occupancy_marginal(eta, l1, l0)) +
    stats::dnorm(b0 + d, b0_mean, b0_sd, log = TRUE) - stats::dnorm(b0, b0_mean, b0_sd, log = TRUE) +
    stats::dnorm(tau0 - tau * d, tau0_mean, tau0_sd, log = TRUE) -
    stats::dnorm(tau0, tau0_mean, tau0_sd, log = TRUE)
}

# One centring proposal for every species at once. Draws S normals and then
# S uniforms; adapts each species' step during burn-in as
# count_interweave_step() does. Returns b0, tau0, eta, which species
# accepted, the steps and t.
count_centre_step <- function(b0, tau0, tau, eta, l1, l0, b0_mean, b0_sd, tau0_sd, step, adapt, t,
                              tau0_mean = 0) {
  S <- length(tau)
  d <- step * stats::rnorm(S)
  u <- stats::runif(S)
  lr <- count_centre_logratio(d, eta, l1, l0, b0, b0_mean, b0_sd, tau0, tau, tau0_sd, tau0_mean)
  accepted <- is.finite(lr) & log(u) < lr
  if (any(accepted)) {
    b0[accepted] <- b0[accepted] + d[accepted]
    tau0[accepted] <- tau0[accepted] - tau[accepted] * d[accepted]
    eta[, accepted] <- sweep(eta[, accepted, drop = FALSE], 2, d[accepted], "+")
  }
  if (adapt) {
    t <- t + 1L
    alpha <- ifelse(is.finite(lr), pmin(1, exp(lr)), 0)
    step <- exp(log(step) + (alpha - count_move_target_acceptance) / sqrt(t))
    step <- pmin(pmax(step, 1e-3), 1e2)
  }
  list(b0 = b0, tau0 = tau0, eta = eta, accepted = accepted, step = step, t = t)
}

# The compensated shift (option 3): every B0, mu_b0 and the predictor move by
# delta, and each tau_0 by -tau * delta, so that the expected count where
# present, tau_0 + tau * eta, does not change and neither does l1. The ratio
# is the occupancy part of b0_shift_logratio() and the prior of tau_0. The
# priors of the intercepts cancel because B0 - mu_b0 does not change.
count_shift_compensated_logratio <- function(delta, eta, l1, l0, mu_b0, hyper, tau0, tau, tau0_sd,
                                             tau0_mean = 0) {
  b0_shift_logratio(delta, eta, l1, l0, mu_b0, hyper)$logratio +
    sum(stats::dnorm(tau0 - tau * delta, tau0_mean, tau0_sd, log = TRUE) -
          stats::dnorm(tau0, tau0_mean, tau0_sd, log = TRUE))
}

# The recomputing shift (option 1): every B0, mu_b0 and the predictor move by
# delta and tau_0 stays, so the expected count where present moves too and
# l1 is recomputed at the proposed predictor by loglik(), a function of a
# predictor that returns list(l1, l0).
count_shift_recompute_logratio <- function(delta, eta, loglik, mu_b0, hyper,
                                           current = NULL, proposed = NULL) {
  if (is.null(current)) {
    ll <- loglik(eta)
    current <- sum(count_occupancy_marginal(eta, ll$l1, ll$l0))
  }
  if (is.null(proposed)) {
    ll_new <- loglik(eta + delta)
    proposed <- sum(count_occupancy_marginal(eta + delta, ll_new$l1, ll_new$l0))
  }
  proposed - current +
    stats::dnorm(mu_b0 + delta, hyper$mu_b0_mean, hyper$mu_b0_sd, log = TRUE) -
    stats::dnorm(mu_b0, hyper$mu_b0_mean, hyper$mu_b0_sd, log = TRUE)
}

# Adapt the proposal standard deviation of a shift move after one proposal,
# as b0_shift_step() adapts its own.
count_shift_adapt <- function(sd, lr, t) {
  alpha <- if (is.finite(lr)) min(1, exp(lr)) else 0
  sd <- exp(log(sd) + (alpha - b0_shift_target_acceptance) / sqrt(t))
  min(max(sd, 1e-3), 1e2)
}

# `proposals` compensated shifts. Each draws delta from R's RNG, then a
# uniform. Returns B0, mu_b0, tau0, eta, the number accepted, sd and t.
count_shift_compensated <- function(B0, mu_b0, tau0, tau, eta, l1, l0, hyper, tau0_sd,
                                    sd, proposals, adapt, t, tau0_mean = 0) {
  accepted <- 0L
  for (k in seq_len(proposals)) {
    delta <- stats::rnorm(1, 0, sd)
    u <- stats::runif(1)
    lr <- count_shift_compensated_logratio(delta, eta, l1, l0, mu_b0, hyper, tau0, tau, tau0_sd,
                                           tau0_mean)
    if (is.finite(lr) && log(u) < lr) {
      B0 <- B0 + delta
      mu_b0 <- mu_b0 + delta
      tau0 <- tau0 - tau * delta
      eta <- eta + delta
      accepted <- accepted + 1L
    }
    if (adapt) {
      t <- t + 1L
      sd <- count_shift_adapt(sd, lr, t)
    }
  }
  list(B0 = B0, mu_b0 = mu_b0, tau0 = tau0, eta = eta, accepted = accepted, sd = sd, t = t)
}

# `proposals` recomputing shifts. loglik(eta) returns list(l1, l0) at a
# predictor. Returns B0, mu_b0, eta, l1 (at the returned predictor), the
# number accepted, sd and t.
count_shift_recompute <- function(B0, mu_b0, eta, loglik, hyper, sd, proposals, adapt, t) {
  ll <- loglik(eta)
  current <- sum(count_occupancy_marginal(eta, ll$l1, ll$l0))
  accepted <- 0L
  for (k in seq_len(proposals)) {
    delta <- stats::rnorm(1, 0, sd)
    u <- stats::runif(1)
    ll_new <- loglik(eta + delta)
    proposed <- sum(count_occupancy_marginal(eta + delta, ll_new$l1, ll_new$l0))
    lr <- count_shift_recompute_logratio(delta, eta, loglik, mu_b0, hyper,
                                         current = current, proposed = proposed)
    if (is.finite(lr) && log(u) < lr) {
      B0 <- B0 + delta
      mu_b0 <- mu_b0 + delta
      eta <- eta + delta
      ll <- ll_new
      current <- proposed
      accepted <- accepted + 1L
    }
    if (adapt) {
      t <- t + 1L
      sd <- count_shift_adapt(sd, lr, t)
    }
  }
  list(B0 = B0, mu_b0 = mu_b0, eta = eta, l1 = ll$l1, accepted = accepted, sd = sd, t = t)
}

# What infos$count$shift records: the mode and, for each move that ran, each
# chain's final proposal sd and its acceptance rates over the kept iterations
# and over burn-in (NaN when there was no burn-in). parts holds each chain's
# state of the moves, named "compensated" and "recompute".
count_shift_record <- function(mode, parts) {
  out <- list(mode = mode)
  for (move in c("compensated", "recompute")) {
    if (is.null(parts[[1]][[move]])) next
    rate <- function(phase) vapply(parts, function(p)
      p[[move]]$accepted[[phase]] / p[[move]]$proposed[[phase]], numeric(1))
    out[[move]] <- list(sd = vapply(parts, function(p) p[[move]]$sd, numeric(1)),
                        acceptance = rate("kept"), acceptance_burnin = rate("burnin"))
  }
  out
}
