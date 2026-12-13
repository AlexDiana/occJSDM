# Helpers for the tests of the shared-predictor count model.

# A fit of a simulated fixture with countModel = list(occupancy = TRUE).
shared_fit <- function(sim, spatial = FALSE, MCMCparams = FIXTURE_MCMC)
  fit_fixture(sim, spatial = spatial, MCMCparams = MCMCparams,
              countModel = list(occupancy = TRUE, offset = "Effort"))

# The log joint density of the shared-predictor model with the occupancy
# state summed out, written straight from "The model" in the design with
# stats::dnbinom(), stats::dnorm() and stats::plogis() only, for pinning the
# Metropolis ratios of R/count_moves.R. The predictor is design %*% own (own
# is q by S: each species' intercept, coefficients, loadings and spatial
# coefficients); each site and species adds log(psi * prod(NB of its counts)
# + (1 - psi) * (all its counts are zero)); then the Normal log densities of
# own, tau0 and tau (the half-normal's constant is left out). With mu_b0 and
# hyper given, the first row of own_mean is mu_b0 and mu_b0's own Normal
# density is added.
shared_log_joint <- function(y, site_index, effort, design, own, tau0, tau, size,
                             own_mean, own_sd, tau0_sd, tau_sd, mu_b0 = NULL, hyper = NULL) {
  eta <- design %*% own
  total <- 0
  for (s in seq_len(ncol(own))) {
    for (i in seq_len(nrow(design))) {
      rows <- which(site_index == i & !is.na(y[, s]))
      psi <- stats::plogis(eta[i, s])
      mu <- effort[rows] * exp(tau0[s] + tau[s] * eta[i, s])
      present <- prod(stats::dnbinom(y[rows, s], size = size[s], mu = mu))
      absent <- as.numeric(all(y[rows, s] == 0))
      total <- total + log(psi * present + (1 - psi) * absent)
    }
  }
  if (!is.null(mu_b0)) {
    own_mean[1, ] <- mu_b0
    total <- total + stats::dnorm(mu_b0, hyper$mu_b0_mean, hyper$mu_b0_sd, log = TRUE)
  }
  total + sum(stats::dnorm(own, own_mean, own_sd, log = TRUE)) +
    sum(stats::dnorm(tau0, 0, tau0_sd, log = TRUE)) + sum(stats::dnorm(tau, 0, tau_sd, log = TRUE))
}
