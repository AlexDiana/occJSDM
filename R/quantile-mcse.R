#' Effective sample size of a matrix of chains, as `posterior` computes it
#'
#' The effective sample size of Vehtari, Gelman, Simpson, Carpenter and
#' Burkner (2021): autocovariances of each chain by fast Fourier transform,
#' combined over chains with the between-chain variance, summed under Geyer's
#' initial monotone sequence, and the estimate capped at `S log10(S)` for `S`
#' draws. It is `posterior:::.ess()` written out, and is used here only on the
#' split indicator series behind [quantileMCSE()]; the effective sample size
#' that the package reports is still coda's.
#'
#' @param x A numeric matrix with one column per chain.
#' @return One number, `NA` when `x` has a missing or infinite entry, is all
#'   one value, or has fewer than three rows.
#' @noRd
geyerESS <- function(x) {
  niter <- nrow(x)
  nchain <- ncol(x)
  if (niter < 3L || anyNA(x) || any(is.infinite(x)) ||
      max(x) - min(x) <= .Machine$double.eps * max(1, abs(x[1]))) {
    return(NA_real_)
  }

  # Autocovariance of every chain at once (mvfft() transforms each column),
  # scaled as posterior's autocovariance() scales it. A chain that never
  # moved has an autocovariance of zero at every lag.
  varx <- apply(x, 2, stats::var)
  m <- 2L * stats::nextn(niter)
  yc <- rbind(sweep(x, 2, colMeans(x)), matrix(0, m - niter, nchain))
  ac <- Re(stats::mvfft(abs(stats::mvfft(yc))^2, inverse = TRUE))[
    seq_len(niter), , drop = FALSE]
  moved <- varx > 0
  ac[, moved] <- sweep(ac[, moved, drop = FALSE], 2,
                       varx[moved] * (niter - 1) / niter / ac[1, moved], `*`)
  ac[, !moved] <- 0
  acov_means <- rowMeans(ac)

  mean_var <- acov_means[1] * niter / (niter - 1)
  var_plus <- mean_var * (niter - 1) / niter
  if (nchain > 1) var_plus <- var_plus + stats::var(colMeans(x))

  # Geyer's initial positive sequence, then his initial monotone sequence.
  rho <- rep.int(0, niter)
  t <- 0
  rho_even <- 1
  rho[1] <- rho_even
  rho_odd <- 1 - (mean_var - acov_means[2]) / var_plus
  rho[2] <- rho_odd
  while (t < niter - 5 && !is.nan(rho_even + rho_odd) &&
         rho_even + rho_odd > 0) {
    t <- t + 2
    rho_even <- 1 - (mean_var - acov_means[t + 1]) / var_plus
    rho_odd <- 1 - (mean_var - acov_means[t + 2]) / var_plus
    if (rho_even + rho_odd >= 0) {
      rho[t + 1] <- rho_even
      rho[t + 2] <- rho_odd
    }
  }
  max_t <- t
  if (rho_even > 0) rho[max_t + 1] <- rho_even
  t <- 0
  while (t <= max_t - 4) {
    t <- t + 2
    if (rho[t + 1] + rho[t + 2] > rho[t - 1] + rho[t]) {
      rho[t + 1] <- (rho[t - 1] + rho[t]) / 2
      rho[t + 2] <- rho[t + 1]
    }
  }

  s <- nchain * niter
  # 1:max_t, not seq_len(max_t): with half chains of fewer than six draws the
  # sequence stops at once, max_t is 0, and posterior then sums rho[1], which
  # is 1. Matching it keeps the two equal on very short chains.
  tau <- -1 + 2 * sum(rho[1:max_t]) + rho[max_t + 1]
  s / max(tau, 1 / log10(s))
}

#' Monte Carlo standard error of posterior quantiles
#'
#' For each probability in `probs`, the quantile of the draws (as
#' `stats::quantile()` computes it by default), the effective sample size of
#' that quantile, and its Monte Carlo standard error: how far the quantile
#' would typically move if the chains were run again. It follows
#' `posterior::mcse_quantile()` and `posterior::ess_quantile()` (Vehtari and
#' others 2021, section 4.3). The effective sample size is that of the
#' indicator of a draw being at or below the quantile, over the half chains,
#' and the standard error is half the distance between the draws at the
#' 15.9% and 84.1% points of a beta distribution of the quantile's position.
#'
#' @param x A numeric matrix of one parameter's draws, one column per chain.
#' @param probs Probabilities, strictly between 0 and 1.
#' @return A matrix with one row per probability and the columns `q`, `ess`
#'   and `mcse`. `ess` and `mcse` are `NA` where [geyerESS()] is (all draws
#'   one value, or fewer than three draws in half a chain), and `q` is `NA`
#'   when a draw is missing.
#' @references
#' Vehtari, A., Gelman, A., Simpson, D., Carpenter, B. and Burkner, P.-C.
#' (2021). Rank-normalization, folding, and localization: an improved R-hat
#' for assessing convergence of MCMC (with discussion). *Bayesian Analysis*
#' 16, 667-718. \doi{10.1214/20-BA1221}
#' @noRd
quantileMCSE <- function(x, probs = c(0.025, 0.975)) {
  x <- as.matrix(x)
  out <- matrix(NA_real_, length(probs), 3L,
                dimnames = list(NULL, c("q", "ess", "mcse")))
  if (anyNA(x)) {
    return(out)
  }
  niter <- nrow(x)
  sorted <- sort(as.vector(x))
  s <- length(sorted)
  # The half chains, as posterior's .split_chains() cuts them: an odd chain
  # loses its middle draw.
  halves <- if (niter > 1L) {
    cbind(x[seq_len(floor(niter / 2)), , drop = FALSE],
          x[ceiling(niter / 2 + 1):niter, , drop = FALSE])
  } else {
    x
  }
  for (k in seq_along(probs)) {
    prob <- probs[k]
    # stats::quantile(type = 7) on the sorted draws.
    h <- (s - 1) * prob + 1
    lo <- floor(h)
    q <- sorted[lo] + (h - lo) * (sorted[min(lo + 1, s)] - sorted[lo])
    ess <- geyerESS(halves <= q)
    mcse <- NA_real_
    if (!is.na(ess)) {
      a <- stats::qbeta(c(0.1586553, 0.8413447), ess * prob + 1,
                        ess * (1 - prob) + 1)
      mcse <- (sorted[min(ceiling(a[2] * s), s)] -
                 sorted[max(floor(a[1] * s), 1)]) / 2
    }
    out[k, ] <- c(q, ess, mcse)
  }
  out
}

#' How far a 95% interval's end nearest zero is from zero, in standard errors
#'
#' For one coefficient: take the end of its 95% interval that is nearer zero,
#' and divide its distance from zero by its Monte Carlo standard error (see
#' [quantileMCSE()]). Below about 2, another run of the same length could put
#' that end on the other side of zero, so whether the interval excludes zero
#' is not settled by the chains. This weighs the precision of the chains
#' against the size of the effect, as an effective sample size alone cannot:
#' an interval of 2.1 to 2.2 is settled with few effective draws, and one of
#' 0.001 to 3 is not with many.
#'
#' @param x A numeric matrix of one coefficient's draws, one column per chain.
#' @param both Whether to compute the standard error of both ends. With
#'   `FALSE`, only that of the end nearer zero, which is all `margin` needs;
#'   the other is `NA`.
#' @return A list with `lower` and `upper` (the 2.5% and 97.5% quantiles),
#'   `mcse_lower` and `mcse_upper`, and `margin`. `margin` is `Inf` when that
#'   end is away from zero and has a standard error of zero, and `NA` when its
#'   standard error cannot be computed.
#' @noRd
zeroMargin <- function(x, both = TRUE) {
  x <- as.matrix(x)
  if (both) {
    qm <- quantileMCSE(x, c(0.025, 0.975))
  } else {
    # Only the end nearer zero needs its standard error.
    qm <- matrix(NA_real_, 2L, 3L, dimnames = list(NULL, c("q", "ess", "mcse")))
    if (!anyNA(x)) {
      qm[, "q"] <- stats::quantile(x, c(0.025, 0.975), names = FALSE)
      k <- if (abs(qm[1, "q"]) <= abs(qm[2, "q"])) 1L else 2L
      qm[k, ] <- quantileMCSE(x, c(0.025, 0.975)[k])
    }
  }
  near <- if (is.na(qm[1, "q"])) NA_integer_ else
    if (abs(qm[1, "q"]) <= abs(qm[2, "q"])) 1L else 2L
  margin <- if (is.na(near) || is.na(qm[near, "mcse"])) {
    NA_real_
  } else if (qm[near, "mcse"] == 0) {
    if (qm[near, "q"] == 0) NA_real_ else Inf
  } else {
    abs(qm[near, "q"]) / qm[near, "mcse"]
  }
  list(lower = unname(qm[1, "q"]), upper = unname(qm[2, "q"]),
       mcse_lower = unname(qm[1, "mcse"]), mcse_upper = unname(qm[2, "mcse"]),
       margin = unname(margin))
}

#' Probability that an effect is positive, allowing for Monte Carlo error
#'
#' Under a normal approximation to the posterior, `P(effect > 0)` is
#' `pnorm(mu / sigma)`. The mean `mu` is known only through the draws, with
#' a Monte Carlo standard error of `sigma / sqrt(ess)`; integrating over it
#' gives `pnorm(mean / (sd * sqrt(1 + 1 / ess)))` (Alex Diana's proposal on
#' PR 60). `NA` when `sd` or `ess` is missing or not positive.
#'
#' @param mean,sd,ess The posterior mean, standard deviation and effective
#'   sample size of one coefficient.
#' @noRd
pPositive <- function(mean, sd, ess) {
  if (is.na(mean) || is.na(sd) || is.na(ess) || sd <= 0 || ess <= 0) {
    return(NA_real_)
  }
  stats::pnorm(mean / (sd * sqrt(1 + 1 / ess)))
}

#' Limits of the effect-aware check
#'
#' `margin`: a coefficient is flagged when the end of its 95% interval
#' nearest zero is fewer than this many Monte Carlo standard errors from zero
#' (see [zeroMargin()]). `min_ess`: the smallest effective sample size
#' accepted for a coefficient without a warning, a backstop for chains so
#' short that their standard errors cannot be trusted. Other parameters keep
#' the floor of 50.
#' @noRd
EFFECT_LIMITS <- list(margin = 2, min_ess = 100)
