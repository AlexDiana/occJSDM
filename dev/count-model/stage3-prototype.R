# Prototype of the shared-predictor sampler, written to check the formulas in
# the count model stage 3 plan (dev/superpowers/plans/2026-12-05-count-model-stage3.md)
# before the plan stated them. Covariates only: no latent factors, no spatial
# field, fixed normal priors on the coefficients. It uses the stage 1 pieces of
# the package (the Polya-Gamma sampler, the log density and the size update).
#
# Run from anywhere, one process per number of samples per site:
#   Rscript --vanilla dev/count-model/stage3-prototype.R <package root> <samples per site>
# It fits the same data twice, without and with the interweaving step, and
# prints recovery, coverage and effective sample sizes. Run 5 December 2026 at
# 3 and 1 samples per site (215 s and 78 s); the plan quotes the results.
args <- commandArgs(trailingOnly = TRUE)
pkg <- args[1]
M_per_site <- as.integer(args[2])
suppressMessages(devtools::load_all(pkg, quiet = TRUE))

set.seed(101)
n <- 300; S <- 6; p <- 2
X <- cbind(1, matrix(rnorm(n * p), n, p))
beta_true <- rbind(rnorm(S, 0, 1), matrix(rnorm(p * S, 0, 1), p, S))
eta_true <- X %*% beta_true
tau0_true <- rnorm(S, 0.5, 0.5)
tau_true <- runif(S, 0.3, 1.2)
size_true <- rep(2, S)
site_index <- rep(seq_len(n), each = M_per_site)
N <- length(site_index)
effort <- runif(N, 0.5, 3)
log_effort <- log(effort)
z_true <- matrix(rbinom(n * S, 1, plogis(eta_true)), n, S)
mu <- exp(sweep(sweep(eta_true, 2, tau_true, "*"), 2, tau0_true, "+"))[site_index, ] * effort
y <- matrix(rnbinom(N * S, size = rep(size_true, each = N), mu = as.vector(mu)), N, S) *
  z_true[site_index, ]

sd_beta <- 2; sd_tau0 <- 2; sd_tau <- 1; size_prior_sd <- 0.5
positive <- rowsum((y > 0) * 1, site_index) > 0

# l1: log probability of a site's counts if occupied; l0: 0 if all zero, -Inf otherwise.
pair_loglik <- function(eta, tau0, tau, size) {
  log_mean <- sweep(sweep(eta, 2, tau, "*"), 2, tau0, "+")[site_index, ] + log_effort
  l1 <- rowsum(occJSDM:::nbLogPmf_cpp(y, log_mean, size), site_index)
  list(l1 = unname(l1), l0 = ifelse(positive, -Inf, 0))
}
col_loglik <- function(eta, l1, l0) {   # per species, z summed out
  a <- plogis(eta, log.p = TRUE) + l1
  b <- plogis(-eta, log.p = TRUE) + l0
  m <- pmax(a, b)
  colSums(m + log1p(exp(-abs(a - b))))
}

run <- function(niter, interweave, seed) {
  set.seed(seed); occJSDM:::setOccJSDMSeed(seed)
  beta <- matrix(0, p + 1, S); tau0 <- rep(0, S); tau <- rep(1, S); size <- rep(1, S)
  step_size <- rep(0.5, S); t_size <- 0L; step_c <- rep(0.3, S)
  keep <- list(beta = array(NA, c(p + 1, S, niter)), tau0 = matrix(NA, S, niter),
               tau = matrix(NA, S, niter), size = matrix(NA, S, niter),
               psi = array(NA, c(n, S, niter)))
  acc_c <- 0
  for (it in seq_len(niter)) {
    eta <- X %*% beta
    # (c) rescale each species' coefficients against tau, z summed out
    if (interweave) {
      pl <- pair_loglik(eta, tau0, tau, size)
      cc <- exp(step_c * rnorm(S)); u <- runif(S)
      tau_new <- tau * cc
      eta_new <- sweep(eta, 2, cc, "/")
      beta_new <- sweep(beta, 2, cc, "/")
      lp <- function(b) colSums(dnorm(b, 0, sd_beta, log = TRUE))
      lr <- col_loglik(eta_new, pl$l1, pl$l0) - col_loglik(eta, pl$l1, pl$l0) +
        lp(beta_new) - lp(beta) - (tau_new^2 - tau^2) / (2 * sd_tau^2) +
        (1 - (p + 1)) * log(cc)
      ok <- log(u) < lr
      acc_c <- acc_c + mean(ok)
      beta[, ok] <- beta_new[, ok]; tau[ok] <- tau_new[ok]
      eta <- X %*% beta
    }
    # z
    pl <- pair_loglik(eta, tau0, tau, size)
    z <- (positive | matrix(runif(n * S), n, S) < plogis(eta + pl$l1)) * 1
    # weights, k and Omega
    omega1 <- occJSDM:::samplePGcount_cpp(matrix(1, n, S), eta)
    zr <- z[site_index, ]
    o <- outer(log_effort, log(size), "-")
    phi <- sweep(sweep(eta, 2, tau, "*"), 2, tau0, "+")[site_index, ] + o
    omega2 <- occJSDM:::samplePGcount_cpp(sweep(y, 2, size, "+"), phi) * zr
    S0 <- unname(rowsum(omega2, site_index))
    S1 <- unname(rowsum((sweep(y, 2, size, "-") / 2 - omega2 * o) * zr, site_index))
    k <- (z - 0.5) + sweep(S1 - sweep(S0, 2, tau0, "*"), 2, tau, "*")
    Omega <- omega1 + sweep(S0, 2, tau^2, "*")
    for (j in seq_len(S)) {
      Q <- crossprod(X * Omega[, j], X) + diag(1 / sd_beta^2, p + 1)
      R <- chol(Q)
      m <- backsolve(R, forwardsolve(t(R), crossprod(X, k[, j])))
      beta[, j] <- m + backsolve(R, rnorm(p + 1))
    }
    eta <- X %*% beta
    # tau0 and tau, from the same weights
    for (j in seq_len(S)) {
      Q <- matrix(c(sum(S0[, j]), sum(S0[, j] * eta[, j]), sum(S0[, j] * eta[, j]),
                    sum(S0[, j] * eta[, j]^2)), 2) + diag(c(1 / sd_tau0^2, 1 / sd_tau^2))
      b <- c(sum(S1[, j]), sum(S1[, j] * eta[, j]))
      V <- solve(Q); m <- V %*% b
      lo <- pnorm(0, m[2], sqrt(V[2, 2]))
      tau[j] <- qnorm(lo + runif(1) * (1 - lo), m[2], sqrt(V[2, 2]))
      tau0[j] <- rnorm(1, m[1] + V[1, 2] / V[2, 2] * (tau[j] - m[2]),
                       sqrt(V[1, 1] - V[1, 2]^2 / V[2, 2]))
    }
    # size, weights summed out, occupied cells only
    log_mean <- sweep(sweep(eta, 2, tau, "*"), 2, tau0, "+")[site_index, ] + log_effort
    st <- occJSDM:::count_size_step(size, y, log_mean, zr == 1, size_prior_sd, step_size,
                                    adapt = it <= niter / 2, t = t_size)
    size <- st$r; step_size <- st$step; t_size <- st$t
    keep$beta[, , it] <- beta; keep$tau0[, it] <- tau0; keep$tau[, it] <- tau
    keep$size[, it] <- size; keep$psi[, , it] <- plogis(eta)
  }
  keep$acc_c <- acc_c / niter
  keep
}

summarise <- function(fit, label) {
  burn <- seq_len(dim(fit$tau)[2]) > dim(fit$tau)[2] / 2
  q <- function(a, truth) {
    lo <- apply(a, 1, quantile, 0.025); hi <- apply(a, 1, quantile, 0.975)
    c(err = mean(rowMeans(a) - truth), rmse = sqrt(mean((rowMeans(a) - truth)^2)),
      cover = mean(truth >= lo & truth <= hi))
  }
  beta <- matrix(fit$beta[, , burn], ncol = sum(burn))
  psi <- matrix(fit$psi[, , burn], ncol = sum(burn))
  cat("==", label, "\n")
  print(round(rbind(beta = q(beta, as.vector(beta_true)), tau0 = q(fit$tau0[, burn], tau0_true),
                    tau = q(fit$tau[, burn], tau_true), log_size = q(log(fit$size[, burn]), log(size_true)),
                    psi = q(psi, as.vector(plogis(eta_true)))), 3))
  cat("tau posterior means:", round(rowMeans(fit$tau[, burn]), 2), "\n")
  cat("ESS tau:", round(coda::effectiveSize(t(fit$tau[, burn]))), "\n")
  cat("ESS B0 :", round(coda::effectiveSize(t(fit$beta[1, , burn]))), "\n")
  if (!is.null(fit$acc_c)) cat("interweave acceptance:", round(fit$acc_c, 2), "\n")
}

cat("M =", M_per_site, " share of sites occupied:", round(mean(z_true), 2),
    " share of zero counts:", round(mean(y == 0), 2), "\n")
cat("tau truth:", round(tau_true, 2), "\n")
t0 <- proc.time()[3]
summarise(run(4000, FALSE, 1), "no interweaving")
summarise(run(4000, TRUE, 1), "with interweaving")
cat("seconds:", round(proc.time()[3] - t0), "\n")
