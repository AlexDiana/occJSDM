# The effect-aware check of R/quantile-mcse.R and its use in
# R/diagnostics.R: the Monte Carlo standard error of the ends of a 95%
# interval, and how far the end nearer zero is from zero in those units.

# Chains of AR(1) draws, one column per chain.
ar_chains <- function(niter, nchain, rho, seed) {
  set.seed(seed)
  sapply(seq_len(nchain), function(ch) {
    as.numeric(stats::arima.sim(list(ar = rho), niter)) * sqrt(1 - rho^2)
  })
}

# The same draws, shifted so that their 2.5% quantile is `lower`.
with_lower_end <- function(x, lower) {
  x - stats::quantile(x, 0.025, names = FALSE) + lower
}

# geyerESS() and quantileMCSE() against posterior ----------------------------

test_that("quantileMCSE() equals posterior's quantile, ess_quantile and mcse_quantile", {
  skip_if_not_installed("posterior")
  set.seed(1L)
  for (r in 1:60) {
    niter <- sample(c(7L, 50L, 101L, 400L), 1L)
    nchain <- sample(1:4, 1L)
    x <- ar_chains(niter, nchain, stats::runif(1, 0, 0.95), seed = r) +
      stats::rnorm(1, 0, 0.3)
    for (prob in c(0.025, 0.5, 0.975)) {
      got <- occJSDM:::quantileMCSE(x, prob)
      expect_equal(got[1, "q"], stats::quantile(x, prob, names = FALSE),
                   tolerance = 1e-12, ignore_attr = TRUE)
      expect_equal(got[1, "ess"],
                   suppressWarnings(posterior::ess_quantile(x, prob)),
                   tolerance = 1e-10, ignore_attr = TRUE,
                   info = paste(r, prob))
      expect_equal(got[1, "mcse"],
                   suppressWarnings(posterior::mcse_quantile(x, prob)),
                   tolerance = 1e-10, ignore_attr = TRUE,
                   info = paste(r, prob))
    }
  }
})

test_that("quantileMCSE() gives the values posterior 1.5.0 gave", {
  # Pinned so the agreement is checked where posterior is not installed.
  x <- ar_chains(200L, 2L, 0.8, seed = 7L)
  got <- occJSDM:::quantileMCSE(x, c(0.025, 0.975))
  expect_equal(unname(got[, "ess"]), c(256.402593909691, 140.817378690831),
               tolerance = 1e-10)
  expect_equal(unname(got[, "mcse"]), c(0.137960146519085, 0.289441039427105),
               tolerance = 1e-10)
})

test_that("quantileMCSE() gives NA where the draws are missing or all one value", {
  x <- ar_chains(50L, 2L, 0.5, seed = 3L)
  x[4L, 2L] <- NA
  expect_true(all(is.na(occJSDM:::quantileMCSE(x))))
  flat <- matrix(0.3, 50L, 2L)
  got <- occJSDM:::quantileMCSE(flat)
  expect_equal(unname(got[, "q"]), c(0.3, 0.3))
  expect_true(all(is.na(got[, c("ess", "mcse")])))
})

test_that("the standard error of a quantile shrinks as the chains lengthen", {
  short <- occJSDM:::quantileMCSE(ar_chains(500L, 2L, 0.5, seed = 4L), 0.025)
  long <- occJSDM:::quantileMCSE(ar_chains(8000L, 2L, 0.5, seed = 4L), 0.025)
  expect_lt(long[1, "mcse"], short[1, "mcse"] / 2)
})

# zeroMargin() ----------------------------------------------------------------

test_that("an interval of 2.1 to 2.2 is settled with an ESS of about 100", {
  # Alex Diana's first example (13 December 2026).
  x <- ar_chains(1000L, 2L, 0.905, seed = 11L) * 0.0255
  x <- with_lower_end(x, 2.1)
  zm <- occJSDM:::zeroMargin(x)
  expect_equal(zm$lower, 2.1)
  expect_lt(zm$upper, 2.25)
  ess <- sum(coda::effectiveSize(coda::mcmc.list(
    lapply(1:2, function(ch) coda::mcmc(x[, ch])))))
  expect_gt(ess, 70)
  expect_lt(ess, 140)
  expect_gt(zm$margin, 50)
})

test_that("an interval of 0.001 to 3 is not settled with an ESS of about 1,000", {
  # Alex Diana's second example.
  x <- ar_chains(1000L, 2L, 1 / 3, seed = 12L) * 0.765
  x <- with_lower_end(x, 0.001)
  zm <- occJSDM:::zeroMargin(x)
  expect_equal(zm$lower, 0.001)
  expect_gt(zm$upper, 2.5)
  ess <- sum(coda::effectiveSize(coda::mcmc.list(
    lapply(1:2, function(ch) coda::mcmc(x[, ch])))))
  expect_gt(ess, 700)
  expect_lt(zm$margin, 0.1)
})

test_that("zeroMargin() uses the end nearer zero, on either side of it", {
  x <- ar_chains(1000L, 2L, 0.3, seed = 13L)
  qm <- occJSDM:::quantileMCSE(x, c(0.025, 0.975))

  # An interval below zero: the upper end is the near one.
  below <- x - qm[2, "q"] - 0.05
  zm <- occJSDM:::zeroMargin(below)
  expect_equal(zm$upper, -0.05)
  expect_equal(zm$margin, 0.05 / zm$mcse_upper)

  # An interval across zero: the end with the smaller size.
  across <- x - qm[1, "q"] - 0.02
  zm <- occJSDM:::zeroMargin(across)
  expect_equal(zm$lower, -0.02)
  expect_equal(zm$margin, 0.02 / zm$mcse_lower)
})

test_that("zeroMargin(both = FALSE) gives the same margin with one standard error", {
  x <- ar_chains(300L, 3L, 0.6, seed = 14L) + 0.4
  both <- occJSDM:::zeroMargin(x)
  near <- occJSDM:::zeroMargin(x, both = FALSE)
  expect_equal(near$margin, both$margin)
  expect_equal(near$mcse_lower, both$mcse_lower)
  expect_true(is.na(near$mcse_upper))
})

test_that("zeroMargin() is NA when the draws are all one value", {
  expect_true(is.na(occJSDM:::zeroMargin(matrix(0, 40L, 2L))$margin))
  expect_true(is.na(occJSDM:::zeroMargin(matrix(1, 40L, 2L))$margin))
})

# blockRhatESS() and computeDiagnostics() -----------------------------------

# A results_output with B0 and one block of coefficients whose draws are
# given, as [ncov, nspecies, niter, nchain].
coef_output <- function(B = NULL, beta_theta = NULL) {
  niter <- dim(if (is.null(B)) beta_theta else B)[3]
  nchain <- dim(if (is.null(B)) beta_theta else B)[4]
  set.seed(21L)
  out <- list(jsdm_output = list(
    B0_output = array(stats::rnorm(2L * niter * nchain), c(2L, niter, nchain))))
  if (!is.null(B)) out$jsdm_output$B_output <- B
  if (!is.null(beta_theta)) out$beta_theta_output <- beta_theta
  out
}

# Coefficients of independent normal draws, sd 1, the first near zero.
coef_block <- function(ncov, nspecies, niter = 400L, nchain = 2L, seed = 22L) {
  set.seed(seed)
  arr <- array(stats::rnorm(ncov * nspecies * niter * nchain),
               c(ncov, nspecies, niter, nchain))
  arr <- arr + 5
  # Coefficient [1, 1]: its lower end at 0.001.
  arr[1, 1, , ] <- with_lower_end(arr[1, 1, , ], 0.001)
  arr
}

capture_all <- function(results_output, ...) {
  warns <- character()
  msgs <- withCallingHandlers(
    testthat::capture_messages(computeDiagnostics(results_output, ...)),
    warning = function(w) {
      warns <<- c(warns, conditionMessage(w))
      invokeRestart("muffleWarning")
    })
  list(messages = msgs, warnings = warns)
}

test_that("blockRhatESS() gives a zero margin to the effects only", {
  arr <- coef_block(2L, 3L)
  block <- occJSDM:::blockRhatESS(arr, 6L, 400L, 2L,
                                  effect = c(TRUE, FALSE, TRUE, TRUE, FALSE, TRUE))
  expect_true(all(is.na(block$zero_margin[c(2, 5)])))
  expect_equal(block$zero_margin[1],
               occJSDM:::zeroMargin(arr[1, 1, , ])$margin)
  expect_equal(block$zero_margin[4],
               occJSDM:::zeroMargin(arr[2, 2, , ])$margin)
  expect_null(occJSDM:::blockRhatESS(arr, 6L, 400L, 2L)$zero_margin)
})

test_that("computeDiagnostics() counts the coefficients near zero, without a warning", {
  out <- capture_all(coef_output(B = coef_block(2L, 3L)))
  expect_true(any(grepl(
    "Zero  | 1 of 6 coefficients: 95% interval end within 2 MCSE of zero",
    out$messages, fixed = TRUE)))
  expect_true(any(grepl("zero_margin in returnConvergenceDiagnostics()",
                        out$messages, fixed = TRUE)))
  expect_length(out$warnings, 0L)
})

test_that("computeDiagnostics() prints no pointer when nothing is near zero", {
  arr <- coef_block(2L, 3L)
  arr[1, 1, , ] <- arr[1, 1, , ] + 3
  out <- capture_all(coef_output(B = arr))
  expect_true(any(grepl("Zero  | 0 of 6 coefficients", out$messages, fixed = TRUE)))
  expect_false(any(grepl("[Whether", out$messages, fixed = TRUE)))
})

test_that("computeDiagnostics() leaves the intercept of beta_theta out of the count", {
  arr <- coef_block(3L, 2L)
  out <- capture_all(coef_output(beta_theta = arr))
  # Row 1 is the intercept, so the coefficient near zero is not counted.
  expect_true(any(grepl("Zero  | 0 of 4 coefficients", out$messages, fixed = TRUE)))
  arr[2, 1, , ] <- with_lower_end(arr[2, 1, , ], 0.001)
  out <- capture_all(coef_output(beta_theta = arr))
  expect_true(any(grepl("Zero  | 1 of 4 coefficients", out$messages, fixed = TRUE)))
})

test_that("computeDiagnostics() has no zero line for blocks that are not coefficients", {
  out <- capture_all(coef_output(B = coef_block(2L, 3L)))
  b0 <- which(grepl("Parameter Set: B0 ", out$messages, fixed = TRUE))
  b <- which(grepl("Parameter Set: B ", out$messages, fixed = TRUE))
  expect_length(b0, 1L)
  zero <- which(grepl("Zero  |", out$messages, fixed = TRUE))
  expect_true(all(zero > b))
  expect_length(zero, 1L)
})

test_that("computeDiagnostics() warns about a coefficient with an ESS under 100", {
  # AR(1) chains with an ESS of about 60 to 90 in total: under the floor of
  # 100 for coefficients, over the floor of 50 for everything else.
  set.seed(23L)
  arr <- array(0, c(1L, 2L, 400L, 2L))
  for (s in 1:2) for (ch in 1:2) {
    arr[1, s, , ch] <- ar_chains(400L, 1L, 0.83, seed = 30L + 2L * s + ch) + 5
  }
  out <- capture_all(coef_output(B = arr))
  ess <- occJSDM:::blockRhatESS(arr, 2L, 400L, 2L)$ess
  expect_true(min(ess) > 50 && min(ess) < 100)
  expect_true(any(grepl("Low ESS in 'B'. Min ESS of a coefficient < 100",
                        out$warnings, fixed = TRUE)))

  # The same draws in a block that is not of coefficients: no warning.
  ro <- list(jsdm_output = list(B0_output = arr[1, , , ]))
  expect_false(any(grepl("Low ESS", capture_all(ro)$warnings)))
})

test_that("computeDiagnostics() leaves the embedding rows of B out of the count", {
  # A grouped fit with embedding_rows: B (measured) is counted and
  # B (embedding) is not, and without embedding_rows B is not counted.
  arr <- coef_block(3L, 2L)
  arr[3, 2, , ] <- with_lower_end(arr[3, 2, , ], 0.001)
  ro <- coef_output(B = arr)
  ro$jsdm_output$lambda_output <- array(abs(stats::rnorm(2L * 400L * 2L)) + 1,
                                        c(2L, 400L, 2L))
  out <- capture_all(ro, embedding_rows = c(FALSE, TRUE, TRUE))
  expect_true(any(grepl("Zero  | 1 of 2 coefficients", out$messages, fixed = TRUE)))
  expect_length(grep("Zero  |", out$messages, fixed = TRUE), 1L)

  out <- capture_all(ro)
  expect_length(grep("Zero  |", out$messages, fixed = TRUE), 0L)
})

# returnConvergenceDiagnostics() ---------------------------------------------

test_that("returnConvergenceDiagnostics() gives zero_margin to effects only", {
  fit <- list(
    results_output = coef_output(B = coef_block(2L, 3L, niter = 100L),
                                 beta_theta = coef_block(2L, 3L, niter = 100L)),
    infos = list(speciesNames = paste0("sp", 1:3)),
    X_psi = matrix(0, 1, 2, dimnames = list(NULL, c("a", "b"))),
    X_theta = matrix(0, 1, 2, dimnames = list(NULL, c("(Intercept)", "c"))))
  out <- returnConvergenceDiagnostics(fit)
  expect_true(all(is.finite(out$mcse_q2.5)))
  expect_true(all(is.finite(out$mcse_q97.5)))
  expect_true(all(is.na(out$zero_margin[out$param == "beta0_psi"])))
  expect_true(all(!is.na(out$zero_margin[out$param == "beta_psi"])))
  theta <- out[out$param == "beta_theta", ]
  expect_true(all(is.na(theta$zero_margin[theta$label1 == "(Intercept)"])))
  expect_true(all(!is.na(theta$zero_margin[theta$label1 == "c"])))
  row <- out[out$param == "beta_psi" & out$idx1 == 1 & out$idx2 == 1, ]
  expect_lt(row$zero_margin, 2)

  # Embedding columns of a grouped fit get none.
  fit$infos$coef_prior <- list(type = "grouped", is_emb = c(FALSE, TRUE))
  out <- returnConvergenceDiagnostics(fit)
  expect_true(all(is.na(out$zero_margin[out$param == "beta_psi" & out$label1 == "b"])))
  expect_true(all(!is.na(out$zero_margin[out$param == "beta_psi" & out$label1 == "a"])))
})

# pPositive() ------------------------------------------------------------------

test_that("pPositive() is Alex Diana's normal approximation with Monte Carlo error", {
  expect_equal(occJSDM:::pPositive(1.5, 0.765, 1000),
               stats::pnorm(1.5 / (0.765 * sqrt(1 + 1 / 1000))))
  # The correction is small: at an ESS of 100 it moves 0.975 by about 6e-4.
  expect_lt(abs(occJSDM:::pPositive(1.96, 1, 100) - stats::pnorm(1.96)), 1e-3)
  # With very few effective draws it pulls the probability towards one half.
  expect_lt(occJSDM:::pPositive(1.96, 1, 1), stats::pnorm(1.96))
  expect_equal(occJSDM:::pPositive(0, 1, 100), 0.5)
  expect_true(is.na(occJSDM:::pPositive(1, 0, 100)))
  expect_true(is.na(occJSDM:::pPositive(1, 1, NA)))
})

test_that("returnConvergenceDiagnostics() gives p_positive to effects only", {
  fit <- list(
    results_output = coef_output(B = coef_block(2L, 3L, niter = 100L),
                                 beta_theta = coef_block(2L, 3L, niter = 100L)),
    infos = list(speciesNames = paste0("sp", 1:3)),
    X_psi = matrix(0, 1, 2, dimnames = list(NULL, c("a", "b"))),
    X_theta = matrix(0, 1, 2, dimnames = list(NULL, c("(Intercept)", "c"))))
  out <- returnConvergenceDiagnostics(fit)
  expect_identical(is.na(out$p_positive), is.na(out$zero_margin))
  row <- out[out$param == "beta_psi" & out$idx1 == 2 & out$idx2 == 3, ]
  expect_equal(row$p_positive,
               stats::pnorm(row$mean / (row$sd * sqrt(1 + 1 / row$ess))))
})
