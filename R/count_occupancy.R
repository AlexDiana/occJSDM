# The likelihood pieces of the shared-predictor count model,
# countModel = list(occupancy = TRUE)
# (dev/superpowers/specs/2026-11-12-count-model-design.md, "The model" and
# "How it is fitted"; dev/superpowers/plans/2026-12-05-count-model-stage3.md,
# Task 4).
#
# One JSDM predictor eta (sites by species) is the logit of occupancy, and,
# through two parameters per species, tau_0 and tau, the log of the expected
# count per unit of effort where the species is present:
#
#   z[i, s]          ~ Bernoulli(plogis(eta[i, s]))
#   y[m, s] | z = 1  ~ NegBin(mean = effort[m] * exp(tau0[s] + tau[s] * eta[i, s]), size[s])
#   y[m, s] | z = 0  = 0
#
# for every sample row m at site i. By default a count at an occupied site can
# be zero ("mixed"). Under zeros = "absence" a site where every observed count
# is zero is an absence, and the counts of a present site follow the negative
# binomial conditioned on at least one being positive (Task 12a).
#
# The likelihood enters the sampler only through k and Omega, the two inputs
# of the Gaussian block that update_jSDMcoef() shares with the binary model.
# With omega1 ~ PG(1, eta) for occupancy and, at the occupied cells, one
# omega2 ~ PG(y + size, phi) per sample row, phi = tau0 + tau * eta + o and
# o = log_effort - log(size), the augmented log density is Gaussian in eta:
#
#   S0    = sum over the site's occupied rows of omega2
#   S1    = sum over the site's occupied rows of (y - size) / 2 - omega2 * o
#   k     = (z - 1/2) + tau * (S1 - tau0 * S0)
#   Omega = omega1 + tau^2 * S0
#
# and Gaussian in (tau0, tau) given eta, which count_tau_draw() uses.

# The log expected count per unit of effort where present: tau0 + tau * eta,
# sites by species.
count_abundance_predictor <- function(eta, tau0, tau) {
  sweep(sweep(eta, 2, tau, "*"), 2, tau0, "+")
}

# Per site and species, the log-likelihood of the site's observed counts given
# presence (l1) and given absence (l0). y and log_mean are sample rows by
# species, site_index maps each row to one of the n sites, and size has one
# value per species. A missing count is left out. l0 is 0 where no observed
# count of the site is positive and -Inf where one is.
#
# Under zeros = "absence", with P0 the probability under the negative binomial
# that every observed count of the site is zero, l1 is the log-likelihood of
# the counts minus log(1 - P0) where a count is positive, and -Inf where every
# observed count is zero: the hurdle likelihood. A site with no observed count
# has l1 = l0 = 0 under both settings. The list also holds log_p0, the log of
# P0, sites by species.
count_occupancy_loglik <- function(y, log_mean, size, site_index, n, zeros = "mixed") {
  if (!identical(zeros, "mixed") && !identical(zeros, "absence"))
    stop("zeros must be \"mixed\" or \"absence\"", call. = FALSE)
  seen <- !is.na(y)
  y0 <- y
  y0[!seen] <- 0
  ll <- nbLogPmf_cpp(y0, log_mean, size)
  ll[!seen] <- 0
  positive <- seen & y0 > 0
  l1 <- count_site_sum(ll, site_index, n)
  any_positive <- count_site_sum(1 * positive, site_index, n) > 0
  l0 <- matrix(0, n, ncol(y))
  l0[any_positive] <- -Inf
  if (identical(zeros, "absence")) {
    lp0 <- nbLogPmf_cpp(0 * y0, log_mean, size)
    lp0[!seen] <- 0
    log_p0 <- count_site_sum(lp0, site_index, n)
    observed <- count_site_sum(1 * seen, site_index, n) > 0
    l1[any_positive] <- l1[any_positive] - log(-expm1(log_p0[any_positive]))
    l1[observed & !any_positive] <- -Inf
    return(list(l1 = l1, l0 = l0, log_p0 = log_p0))
  }
  list(l1 = l1, l0 = l0)
}

# Sum the rows of x (sample rows by species) within each of the n sites, as an
# unnamed n by S matrix; a site with no row gets 0.
count_site_sum <- function(x, site_index, n) {
  out <- matrix(0, n, ncol(x))
  summed <- rowsum(x, site_index, reorder = TRUE)
  out[as.integer(rownames(summed)), ] <- summed
  out
}

# Per site and species, the log of psi * exp(l1) + (1 - psi) * exp(l0) with
# psi = plogis(eta): the log-likelihood of the site's counts with the
# occupancy state summed out, formed on the log scale as b0_shift_loglik()
# forms its terms.
count_occupancy_marginal <- function(eta, l1, l0) {
  a <- stats::plogis(eta, log.p = TRUE) + l1
  b <- stats::plogis(-eta, log.p = TRUE) + l0
  m <- pmax(a, b)
  out <- m + log1p(exp(-abs(a - b)))
  out[m == -Inf] <- -Inf
  out
}

# Draw the occupancy state from its full conditional given eta and the
# counts: each cell is 1 with probability plogis(eta + l1 - l0), from one
# call of stats::runif(). A cell with a positive count (l0 = -Inf) is 1.
count_occupancy_z <- function(eta, l1, l0) {
  p <- stats::plogis(eta + l1 - l0)
  u <- stats::runif(length(p))
  z <- matrix(as.numeric(u < p), nrow(eta), ncol(eta))
  z
}

# k and Omega of the shared-predictor model, with S0 and S1, all sites by
# species. omega1 is drawn first, with samplePGvariables_parallel(eta); then
# count_working_response() draws omega2 for every cell, with the counts of the
# unoccupied cells set to missing so that they add nothing.
#
# Under zeros = "absence", m (sites by species, from count_truncation_draw())
# adds m all-zero copies of each present site's observed sample rows: each
# row gains one weight from PG(m * size, phi) and a term -m * size / 2 in S1,
# with the same offset o as the row itself.
count_occupancy_working_response <- function(y, z, eta, tau0, tau, size, site_index, log_effort,
                                             m = NULL) {
  omega1 <- samplePGvariables_parallel(eta)
  occupied <- z[site_index, , drop = FALSE] == 1
  y_occ <- y
  y_occ[!occupied] <- NA
  a <- count_abundance_predictor(eta, tau0, tau)
  working <- count_working_response(y_occ, a, size, site_index, log_effort)
  S0 <- working$Omega
  S1 <- working$k
  if (!is.null(m)) {
    copies <- m[site_index, , drop = FALSE]
    copies[!occupied | is.na(y)] <- 0
    o <- outer(log_effort, log(size), "-")
    shape <- sweep(copies, 2, size, "*")
    omega_c <- samplePGcount_cpp(shape, a[site_index, , drop = FALSE] + o)
    omega_c[copies == 0] <- 0
    k_c <- -shape / 2 - omega_c * o
    k_c[copies == 0] <- 0
    S0 <- S0 + unname(rowsum(omega_c, site_index, reorder = TRUE))
    S1 <- S1 + unname(rowsum(k_c, site_index, reorder = TRUE))
  }
  k <- (z - 0.5) + sweep(S1 - sweep(S0, 2, tau0, "*"), 2, tau, "*")
  Omega <- omega1 + sweep(S0, 2, tau^2, "*")
  list(k = k, Omega = Omega, S0 = S0, S1 = S1)
}

# Draw tau_0 and tau for every species from their joint conditional given
# eta and the Polya-Gamma weights, summarised by S0 and S1 (sites by
# species). The conditional is bivariate normal, with tau truncated to
# positive values: precision sum(S0 * (1, eta) (1, eta)') plus the prior
# precisions, and linear term sum(S1 * (1, eta)). tau is drawn from its
# truncated marginal by inversion in the upper tail on the log scale, so that
# it stays finite and positive when the untruncated mean is many standard
# deviations below zero; then tau_0 from its normal conditional given tau.
# Draws S uniforms and then S normals.
count_tau_draw <- function(eta, S0, S1, tau0_sd, tau_sd) {
  q11 <- colSums(S0) + 1 / tau0_sd^2
  q12 <- colSums(S0 * eta)
  q22 <- colSums(S0 * eta^2) + 1 / tau_sd^2
  b1 <- colSums(S1)
  b2 <- colSums(S1 * eta)
  det <- q11 * q22 - q12^2
  v11 <- q22 / det
  v12 <- -q12 / det
  v22 <- q11 / det
  m1 <- v11 * b1 + v12 * b2
  m2 <- v12 * b1 + v22 * b2
  S <- length(q11)
  sd2 <- sqrt(v22)
  log_tail <- stats::pnorm(0, m2, sd2, lower.tail = FALSE, log.p = TRUE)
  tau <- stats::qnorm(log(stats::runif(S)) + log_tail, m2, sd2, lower.tail = FALSE, log.p = TRUE)
  tau <- pmax(tau, .Machine$double.xmin)
  cond_mean <- m1 + v12 / v22 * (tau - m2)
  cond_sd <- sqrt(pmax(v11 - v12^2 / v22, 0))
  tau0 <- cond_mean + cond_sd * stats::rnorm(S)
  list(tau0 = unname(tau0), tau = unname(tau))
}
