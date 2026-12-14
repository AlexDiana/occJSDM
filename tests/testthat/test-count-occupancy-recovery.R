# Recovery in the shared-predictor count model, on data built here so that
# the truth is gentle and known. Skipped on CRAN: it takes a few minutes.

test_that("a shared-predictor fit recovers occupancy, tau_0, tau and the share of occupied sites", {
  skip_on_cran()
  set.seed(41)
  n <- 150; S <- 6; M <- 3
  X <- scale(matrix(stats::rnorm(2 * n), n, 2))
  b0 <- c(-1, -0.5, 0, 0, 0.5, 1)
  B <- rbind(c(0.8, -0.8, 0.8, -0.8, 0.8, -0.8), c(-0.5, 0.5, 0.5, -0.5, 0.5, -0.5))
  eta <- matrix(b0, n, S, byrow = TRUE) + X %*% B
  tau0 <- rep(1, S); tau <- c(0.5, 0.8, 1.1, 0.5, 0.8, 1.1)
  site <- rep(seq_len(n), each = M)
  effort <- stats::runif(n * M, 0.5, 2)
  z <- matrix(stats::rbinom(n * S, 1, stats::plogis(eta)), n, S)
  mu <- effort * exp(sweep(sweep(eta, 2, tau, "*"), 2, tau0, "+"))[site, ]
  y <- matrix(stats::rnbinom(n * M * S, size = 2, mu = as.vector(mu)), n * M, S) * z[site, ]
  colnames(y) <- paste0("sp", 1:S)
  info <- data.frame(Site = site, days = effort, x1 = X[site, 1], x2 = X[site, 2])
  set.seed(42)
  fit <- suppressMessages(runOccJSDM(list(info = info, OTU = y), occCovariates = c("x1", "x2"),
    listParams = list(n_factors = 0L), countModel = list(occupancy = TRUE, offset = "days"),
    MCMCparams = list(nchain = 2, nburn = 1500, niter = 1500, nthin = 1)))
  jsdm <- fit$results_output$jsdm_output
  psi <- fit$results_output$psi_output
  expect_gt(stats::cor(as.vector(psi), as.vector(stats::plogis(eta))), 0.9)
  expect_lt(mean(abs(psi - stats::plogis(eta))), 0.08)
  expect_lt(abs(mean(fit$results_output$z_output) - mean(z)), 0.05)
  tau0_mean <- apply(jsdm$count_tau0_output, 1, mean)
  expect_lt(max(abs(tau0_mean - tau0)), 0.6)
  tau_q <- apply(jsdm$count_tau_output, 1, stats::quantile, c(0.025, 0.975))
  expect_gte(sum(tau >= tau_q[1, ] & tau <= tau_q[2, ]), 4)
})
