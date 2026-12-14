# Tier 1: R/diagnostics.R.
#
# This file closes the coverage gap recorded under the diagnostics item in
# TODO.md: R/diagnostics.R had eight functions and no tests, three of them
# exported and user-facing.
#
# Most assertions here run on hand-built arrays rather than on a fitted model.
# That is deliberate and it is stronger, not weaker, than fitting: the shape
# and NA contracts below are properties of the diagnostics code alone, so
# testing them on synthetic input keeps them free of the RNG
# non-reproducibility described in helper-fixtures.R, and costs no fit time.
#
# Where a fitted object is genuinely needed (the two wrappers), the cached
# tier-1 fixtures are reused.

# Helper: a [dim1, dim2, niter, nchain] array of independent draws.
diag_array <- function(dim1 = 2L, dim2 = 3L, niter = 50L, nchain = 2L,
                       seed = 42L) {
  set.seed(seed)
  array(stats::rnorm(dim1 * dim2 * niter * nchain),
        dim = c(dim1, dim2, niter, nchain))
}

# as4d() -------------------------------------------------------------------
#
# Every other function in the file starts by calling this, so its padding rule
# is load-bearing for all of them.

test_that("as4d() pads 2- and 3-dimensional arrays to 4 dimensions", {
  # [niter, nchain]: a scalar parameter, padded on both index dimensions.
  scalar_par <- array(1:20, dim = c(10L, 2L))
  expect_equal(dim(occJSDM:::as4d(scalar_par)), c(1L, 1L, 10L, 2L))

  # [dim1, niter, nchain]: a species-indexed parameter, padded on dim2 only.
  vector_par <- array(1:60, dim = c(3L, 10L, 2L))
  expect_equal(dim(occJSDM:::as4d(vector_par)), c(3L, 1L, 10L, 2L))

  # Already 4d: returned untouched.
  full <- diag_array()
  expect_identical(occJSDM:::as4d(full), full)
})

test_that("as4d() preserves draws in the order the diagnostics expect", {
  # Padding must not permute the data: element [x, , i] of a 3d array has to
  # land at [x, 1, , i] of the padded one, or every Rhat and ESS below is
  # computed on the wrong series.
  vector_par <- array(stats::rnorm(3 * 10 * 2), dim = c(3L, 10L, 2L))
  padded <- occJSDM:::as4d(vector_par)
  expect_equal(padded[2L, 1L, , 2L], vector_par[2L, , 2L])
})

test_that("as4d() rejects input that is not an array of 2 to 4 dimensions", {
  expect_error(occJSDM:::as4d(1:10), "2, 3, or 4 dimensions")
  expect_error(occJSDM:::as4d(array(1:8, dim = c(2L, 2L, 2L, 1L, 1L))),
               "2, 3, or 4 dimensions")
})

# computeRhat() ------------------------------------------------------------

test_that("computeRhat() returns one Rhat per parameter element", {
  rhat <- occJSDM:::computeRhat(diag_array(dim1 = 2L, dim2 = 3L))
  expect_true(is.matrix(rhat))
  expect_equal(dim(rhat), c(2L, 3L))
})

test_that("computeRhat() reports the rank-normalised R-hat", {
  # The statistic of R/rank-rhat.R, element by element (see
  # test-rank-rhat.R), and not the Gelman-Rubin statistic of coda that the
  # package reported up to 0.3.2.
  arr <- diag_array(dim1 = 2L, dim2 = 3L, niter = 51L, nchain = 3L)
  arr[2L, 3L, , 2L] <- arr[2L, 3L, , 2L] + 1
  rhat <- occJSDM:::computeRhat(arr)
  for (x in 1:2) for (y in 1:3) {
    expect_equal(rhat[x, y], reference_rhat(arr[x, y, , ]), tolerance = 1e-12,
                 info = paste(x, y))
  }
})

test_that("computeRhat() is all NA with a single chain", {
  # Documented behaviour: the package reports no R-hat for one chain. It must
  # return NA rather than erroring, because returnConvergenceDiagnostics()
  # calls it unconditionally.
  rhat <- occJSDM:::computeRhat(diag_array(nchain = 1L))
  expect_true(all(is.na(rhat)))
})

test_that("computeRhat() returns NA for a parameter that never moved", {
  # A fixed parameter is normal in this package (tau outside the continuous
  # model, for one), so the guard has to hold or diagnostics fall over on
  # ordinary fits.
  arr <- diag_array(dim1 = 2L, dim2 = 1L)
  arr[1L, 1L, , ] <- 3.7
  rhat <- occJSDM:::computeRhat(arr)
  expect_true(is.na(rhat[1L, 1L]))
  expect_false(is.na(rhat[2L, 1L]))
})

test_that("computeRhat() returns NA when one chain of a parameter never moved", {
  # As it always has: the table gives no R-hat for a parameter one of whose
  # chains is stuck, and the lessons tell readers to treat a missing R-hat as
  # a flag.
  arr <- diag_array(dim1 = 2L, dim2 = 1L)
  arr[1L, 1L, , 2L] <- 3.7
  rhat <- occJSDM:::computeRhat(arr)
  expect_true(is.na(rhat[1L, 1L]))
  expect_false(is.na(rhat[2L, 1L]))
})

test_that("computeRhat() finds no divergence between chains from one process", {
  # Independent draws from the same distribution: Rhat should sit near 1. The
  # bound is loose on purpose. This asserts the statistic is wired up and
  # oriented correctly, not that it hits a particular value.
  rhat <- occJSDM:::computeRhat(diag_array(niter = 400L, nchain = 3L))
  expect_true(all(is.finite(rhat)))
  expect_true(all(rhat < 1.1))
})

test_that("computeRhat() detects chains that disagree", {
  # The complement of the test above: offsetting one chain far from the other
  # must push Rhat up. Without this, a computeRhat() that returned 1 for
  # everything would pass the whole file.
  arr <- diag_array(dim1 = 1L, dim2 = 1L, niter = 200L, nchain = 2L)
  arr[1L, 1L, , 2L] <- arr[1L, 1L, , 2L] + 50
  expect_gt(occJSDM:::computeRhat(arr)[1L, 1L], 1.1)
})

# computeESSparams() -------------------------------------------------------

test_that("computeESSparams() returns one ESS per parameter element", {
  ess <- occJSDM:::computeESSparams(diag_array(dim1 = 2L, dim2 = 3L))
  expect_true(is.matrix(ess))
  expect_equal(dim(ess), c(2L, 3L))
  expect_true(all(ess > 0))
})

test_that("computeESSparams() pools chains", {
  # ESS is computed across the pooled chains, so doubling the number of chains
  # of independent draws should roughly double it. Asserted as an inequality
  # for the reason given in helper-fixtures.R.
  one <- occJSDM:::computeESSparams(
    diag_array(dim1 = 1L, dim2 = 1L, niter = 200L, nchain = 1L))
  two <- occJSDM:::computeESSparams(
    diag_array(dim1 = 1L, dim2 = 1L, niter = 200L, nchain = 2L))
  expect_gt(two[1L, 1L], one[1L, 1L])
})

test_that("computeESSparams() accepts a padded scalar parameter", {
  ess <- occJSDM:::computeESSparams(array(stats::rnorm(100L), dim = c(50L, 2L)))
  expect_equal(dim(ess), c(1L, 1L))
})

# paramOutputToLong() ------------------------------------------------------

test_that("paramOutputToLong() emits one row per draw per chain per element", {
  long <- occJSDM:::paramOutputToLong(
    diag_array(dim1 = 2L, dim2 = 3L, niter = 10L, nchain = 2L))
  expect_equal(nrow(long), 2L * 3L * 10L * 2L)
  expect_named(long,
               c("param", "label1", "label2", "chain", "iter", "value"))
})

test_that("paramOutputToLong() honours supplied dimension labels", {
  long <- occJSDM:::paramOutputToLong(
    diag_array(dim1 = 2L, dim2 = 2L, niter = 5L),
    param_name = "beta_psi",
    dimnames1 = c("cov_a", "cov_b"),
    dimnames2 = c("sp1", "sp2"))
  expect_setequal(long$label1, c("cov_a", "cov_b"))
  expect_setequal(long$label2, c("sp1", "sp2"))
  expect_true(all(long$param == "beta_psi"))
})

test_that("paramOutputToLong() defaults labels to the index positions", {
  long <- occJSDM:::paramOutputToLong(
    diag_array(dim1 = 2L, dim2 = 1L, niter = 5L))
  expect_setequal(long$label1, c("1", "2"))
})

# summarisePosterior() -----------------------------------------------------

test_that("summarisePosterior() returns the documented columns, one row per element", {
  out <- occJSDM:::summarisePosterior(diag_array(dim1 = 2L, dim2 = 3L))
  expect_named(out, c("param", "idx1", "idx2", "label1", "label2",
                      "mean", "sd", "q2.5", "q97.5", "rhat", "ess",
                      "mcse_q2.5", "mcse_q97.5", "zero_margin",
                      "p_positive"))
  expect_equal(nrow(out), 2L * 3L)
})

test_that("summarisePosterior() summarises the draws it was given", {
  # Deterministic given the input array, so this is safe to assert exactly:
  # the arithmetic is the function's own, not the sampler's.
  arr <- diag_array(dim1 = 2L, dim2 = 2L, niter = 30L, nchain = 2L)
  out <- occJSDM:::summarisePosterior(arr)
  row <- out[out$idx1 == 2L & out$idx2 == 1L, ]
  draws <- as.vector(arr[2L, 1L, , ])
  expect_equal(row$mean, mean(draws))
  expect_equal(row$sd, stats::sd(draws))
  expect_equal(row$q2.5, as.numeric(stats::quantile(draws, .025)))
  expect_equal(row$q97.5, as.numeric(stats::quantile(draws, .975)))
})

test_that("summarisePosterior() credible interval brackets the mean", {
  out <- occJSDM:::summarisePosterior(diag_array(niter = 100L))
  expect_true(all(out$q2.5 <= out$mean))
  expect_true(all(out$mean <= out$q97.5))
})

test_that("summarisePosterior() reports the rank-normalised R-hat in its rhat column", {
  arr <- diag_array(dim1 = 2L, dim2 = 2L, niter = 60L, nchain = 2L)
  out <- occJSDM:::summarisePosterior(arr)
  for (row in seq_len(nrow(out))) {
    expect_equal(out$rhat[row], reference_rhat(arr[out$idx1[row], out$idx2[row], , ]),
                 tolerance = 1e-12, info = paste("row", row))
  }
})

test_that("summarisePosterior() carries NA rhat through from a single chain", {
  out <- occJSDM:::summarisePosterior(diag_array(nchain = 1L))
  expect_true(all(is.na(out$rhat)))
  expect_true(all(is.finite(out$ess)))
})

# plotTraceplot() ----------------------------------------------------------

test_that("plotTraceplot() returns a ggplot over the supplied draws", {
  p <- plotTraceplot(diag_array(dim1 = 2L, dim2 = 2L, niter = 10L))
  expect_s3_class(p, "ggplot")
  expect_equal(nrow(p$data), 2L * 2L * 10L * 2L)
})

test_that("plotTraceplot() facets on one dimension when the second is absent", {
  # dim2 == 1 is the common case (a species-indexed parameter). Faceting on
  # both would produce a column of empty strips.
  one_dim <- plotTraceplot(diag_array(dim1 = 3L, dim2 = 1L, niter = 10L))
  two_dim <- plotTraceplot(diag_array(dim1 = 3L, dim2 = 2L, niter = 10L))
  expect_length(one_dim$facet$params$facets, 1L)
  expect_length(two_dim$facet$params$facets, 2L)
})

test_that("plotTraceplot() labels the y axis with the parameter name", {
  p <- plotTraceplot(diag_array(dim1 = 1L, dim2 = 1L, niter = 10L),
                     param_name = "beta0_psi")
  expect_equal(p$labels$y, "beta0_psi")
})

# returnConvergenceDiagnostics() -------------------------------------------

cached_convergence <- function() {
  cached_fixture("convergence_twostage",
                 function() returnConvergenceDiagnostics(fixture_twostage()))
}

test_that("returnConvergenceDiagnostics() returns the documented table", {
  out <- cached_convergence()
  expect_s3_class(out, "tbl_df")
  expect_named(out, c("param", "idx1", "idx2", "label1", "label2",
                      "mean", "sd", "q2.5", "q97.5", "rhat", "ess",
                      "mcse_q2.5", "mcse_q97.5", "zero_margin",
                      "p_positive"))
  expect_gt(nrow(out), 0L)
})

test_that("returnConvergenceDiagnostics() covers the two-stage parameter blocks", {
  # A two-stage eDNA fit has the detection blocks as well as the occupancy
  # ones. If a block silently stopped being assembled, the table would still
  # be well formed, so the contents have to be asserted separately. The fit
  # uses the default community prior, so mu_b0 is reported too.
  out <- cached_convergence()
  expect_setequal(unique(out$param),
                  c("beta0_psi", "mu_b0", "beta_psi", "beta_theta", "p", "q", "theta0"))
})

test_that("returnConvergenceDiagnostics() labels rows with species names", {
  fit <- fixture_twostage()
  out <- cached_convergence()
  beta0 <- out[out$param == "beta0_psi", ]
  expect_equal(nrow(beta0), as.integer(FIXTURE_S))
  expect_setequal(beta0$label1, as.character(fit$infos$speciesNames))
})

test_that("returnConvergenceDiagnostics() skips blocks a fit does not have", {
  # Documented behaviour: components absent from results_output are silently
  # dropped rather than erroring. The continuous fit is the case that matters,
  # since it has no two-stage detection blocks.
  out <- returnConvergenceDiagnostics(fixture_continuous())
  expect_gt(nrow(out), 0L)
  expect_true("beta0_psi" %in% out$param)
  expect_false(any(c("p", "q") %in% out$param))
})

# computeDiagnostics() -----------------------------------------------------
#
# This one reports by printing, so its contract is its console output. Capture
# messages and warnings together: the tier-1 fixture trips the convergence
# thresholds by construction (see the low-ESS test), so a test that captured
# only messages would leak a dozen warnings into the run and bury real ones.

capture_diagnostics <- function(results_output) {
  warns <- character()
  msgs <- withCallingHandlers(
    testthat::capture_messages(computeDiagnostics(results_output)),
    warning = function(w) {
      warns <<- c(warns, conditionMessage(w))
      invokeRestart("muffleWarning")
    })
  list(messages = paste(msgs, collapse = ""), warnings = warns)
}

# Cached via the helper-fixtures.R cache: several tests below want the same
# console capture, and it costs a gelman.diag() call per parameter element.
# Measured at 1.0 s for the whole file either way, so this is tidiness rather
# than a budget fix -- the tier-1 total is 23 s and test-recovery.R is 13 s of
# it. Do not assume removing the cache would cost anything material.
cached_diagnostics <- function() {
  cached_fixture("diagnostics_twostage",
                 function() capture_diagnostics(fixture_twostage()$results_output))
}

test_that("computeDiagnostics() returns NULL invisibly", {
  fit <- fixture_twostage()
  expect_invisible(
    suppressWarnings(suppressMessages(computeDiagnostics(fit$results_output))))
  out <- suppressWarnings(suppressMessages(
    computeDiagnostics(fit$results_output)))
  expect_null(out)
})

test_that("computeDiagnostics() reports every sampled block of a two-stage fit", {
  # Both the detection blocks carried at the top level of results_output and
  # the JSDM blocks nested under jsdm_output must appear. They are assembled
  # by two different code paths, so one can go missing without the other.
  out <- cached_diagnostics()
  for (block in c("beta_theta", "p", "q", "theta0",
                  "B0", "B", "L", "sigmah")) {
    expect_match(out$messages, paste0("Parameter Set: ", block, " "),
                 fixed = TRUE, info = block)
  }
  expect_match(out$messages, "ESS")
})

test_that("computeDiagnostics() names blocks differently from returnConvergenceDiagnostics()", {
  # Documenting a real footgun rather than asserting it is good. The two
  # exported diagnostics functions use different vocabularies for the same
  # parameters: computeDiagnostics() strips "_output" off the storage name and
  # prints "B0", while returnConvergenceDiagnostics() relabels it "beta0_psi".
  # Anyone matching output from one against the other needs to know. If these
  # are ever reconciled, this test should fail and be deleted.
  out <- cached_diagnostics()
  expect_match(out$messages, "Parameter Set: B0 ", fixed = TRUE)
  expect_false(grepl("Parameter Set: beta0_psi", out$messages, fixed = TRUE))
  expect_true("beta0_psi" %in% cached_convergence()$param)
})

test_that("computeDiagnostics() skips the latent-state blocks", {
  # z, w, psi, theta and the variance partition are site- or draw-level latent
  # quantities, not parameters to assess for convergence. Printing them would
  # bury the blocks that matter under thousands of rows.
  out <- cached_diagnostics()
  for (skipped in c("z", "w", "psi", "theta", "idx_ls", "varPart")) {
    expect_false(
      grepl(paste0("Parameter Set: ", skipped, " "), out$messages, fixed = TRUE),
      info = skipped)
  }
})

test_that("computeDiagnostics() warns when effective sample size is low", {
  # The tier-1 fixture runs 20 iterations on 2 chains, so ESS is far below the
  # 50 threshold by construction. This asserts the warning path fires at all,
  # which is the half of the function a user actually depends on.
  out <- cached_diagnostics()
  expect_true(any(grepl("Low ESS", out$warnings)))
})

test_that("computeDiagnostics() warns on a block that has not converged", {
  # The other threshold, max R-hat > 1.05. Asserted on the same short fixture
  # for the same reason: 20 iterations do not converge.
  out <- cached_diagnostics()
  expect_true(any(grepl("Convergence issue", out$warnings)))
})

# blockRhatESS() -----------------------------------------------------------
#
# computeDiagnostics() used to hand a whole parameter block to
# coda::gelman.diag() and coda::effectiveSize(). Even with
# multivariate = FALSE, gelman.diag() forms parameters-by-parameters
# covariance matrices, so a block of a few thousand coefficients cost minutes
# and gigabytes after the sampler had finished. blockRhatESS() computes the
# two statistics one parameter at a time. For the effective sample size coda
# is the oracle throughout: the contract is equality with what coda returned,
# to numerical tolerance, including in the degenerate cases, not merely
# plausible values. The R-hat was coda's too up to 0.3.2. It is now the
# rank-normalised R-hat (R/rank-rhat.R, tested in test-rank-rhat.R), and its
# oracle here is that statistic computed for each parameter taken out of the
# block (reference_rhat_block() in helper-rank-rhat.R).

# The effective sample size computeDiagnostics() took from coda up to 0.3.0,
# and the R-hat of each parameter computed apart, for a block of shape
# [n_params, niter, nchain].
reference_block <- function(arr) {
  d <- dim(arr)
  chains <- coda::mcmc.list(lapply(seq_len(d[3L]), function(ch) {
    coda::mcmc(t(matrix(arr[, , ch], nrow = d[1L], ncol = d[2L])))
  }))
  rhat <- if (d[3L] > 1L) reference_rhat_block(arr) else rep(NA_real_, d[1L])
  list(rhat = rhat, ess = unname(coda::effectiveSize(chains)))
}

block_rhat_ess <- function(arr) {
  d <- dim(arr)
  occJSDM:::blockRhatESS(arr, d[1L], d[2L], d[3L])
}

# Autocorrelated draws, one AR(1) coefficient per parameter, with each chain
# started from its own offset so that R-hat is not trivially 1.
ar1_block <- function(rho, niter = 200L, nchain = 2L, offset = 0.3,
                      seed = 7L) {
  set.seed(seed)
  n_params <- length(rho)
  arr <- array(stats::rnorm(n_params * niter * nchain),
               dim = c(n_params, niter, nchain))
  for (t in seq_len(niter)[-1L]) {
    arr[, t, ] <- rho * arr[, t - 1L, ] + arr[, t, ]
  }
  arr + rep(offset * seq_len(nchain), each = n_params * niter)
}

expect_matches_reference <- function(arr, tolerance = 1e-8) {
  new <- block_rhat_ess(arr)
  old <- reference_block(arr)
  expect_equal(new$rhat, old$rhat, tolerance = tolerance)
  expect_equal(new$ess, old$ess, tolerance = tolerance)
}

test_that("blockRhatESS() equals the references on autocorrelated chains", {
  # Positive, negative, near-zero and near-unit-root autocorrelation, so the
  # AR order chosen for the spectral density ranges from 0 upwards.
  expect_matches_reference(ar1_block(c(0, 0.3, 0.6, 0.9, 0.98, -0.5, -0.9),
                                nchain = 3L))
  expect_matches_reference(ar1_block(c(0.5, 0.8), niter = 5000L))
})

test_that("blockRhatESS() equals the references on a block of one parameter", {
  # The scalar blocks (sigma-type parameters) arrive as [1, niter, nchain].
  # The old code needed a matrix() guard to stop R dropping the dimension;
  # this is the same boundary.
  expect_matches_reference(ar1_block(0.4))
})

test_that("blockRhatESS() equals the references on short chains", {
  # The tier-1 fixtures keep 20 draws per chain, and the AR order allowed for
  # the spectral density is capped by the chain length, so short chains take
  # a different branch from long ones.
  for (niter in c(10L, 20L, 37L)) {
    expect_matches_reference(ar1_block(c(0, 0.5, 0.9, -0.6), niter = niter,
                                  nchain = 4L, seed = niter))
  }
})

test_that("blockRhatESS() equals the references when one chain never moved", {
  # A stuck chain alongside a moving one. coda gives the stuck chain no
  # effective draws. The R-hat is finite and over 1.1.
  arr <- ar1_block(c(0.2, 0.7))
  arr[1L, , 1L] <- 0.25
  expect_matches_reference(arr)
  expect_gt(block_rhat_ess(arr)$rhat[1L], 1.1)
  expect_equal(block_rhat_ess(arr)$ess[1L],
               unname(coda::effectiveSize(coda::mcmc(arr[1L, , 2L]))),
               tolerance = 1e-8)
})

test_that("blockRhatESS() equals the references when no chain moved", {
  # Every chain stuck, at different values: between-chain variance with no
  # within-chain variance. The R-hat is infinite, as coda's was, and coda
  # returns zero effective draws. computeDiagnostics() reports the Inf and
  # (because it is not finite) raises no warning, which is existing behaviour
  # this must not alter.
  arr <- ar1_block(c(0.2, 0.7))
  arr[1L, , 1L] <- 0.25
  arr[1L, , 2L] <- -0.5
  expect_matches_reference(arr)
  out <- block_rhat_ess(arr)
  expect_identical(out$rhat[1L], Inf)
  expect_identical(out$ess[1L], 0)
})

test_that("blockRhatESS() equals the references when the chains are copies of each other", {
  # Chains run from one seed are identical. The classic statistic was 0/0
  # for them, a NaN that computeDiagnostics() dropped. The rank-normalised
  # R-hat compares the two halves of every chain, which copies leave intact,
  # so it is an ordinary finite number.
  arr <- ar1_block(c(0.2, 0.7))
  arr[, , 2L] <- arr[, , 1L]
  expect_matches_reference(arr)
  expect_true(all(is.finite(block_rhat_ess(arr)$rhat)))

  arr <- ar1_block(rep(0.5, 60L), niter = 50L, nchain = 3L, offset = 0)
  arr[, , 2L] <- arr[, , 1L]
  arr[, , 3L] <- arr[, , 1L]
  expect_matches_reference(arr)
  expect_true(all(is.finite(block_rhat_ess(arr)$rhat)))
})

test_that("blockRhatESS() equals the references on chains that are a straight line", {
  # coda tests each chain for being a linear trend before fitting the AR
  # model, and calls the spectral density zero if it is (which also covers the
  # constant chain). A drifting chain is the nearest a real fit gets to it.
  arr <- ar1_block(c(0.2, 0.7), niter = 100L)
  arr[1L, , 1L] <- 0.01 * seq_len(100L)
  expect_matches_reference(arr)
})

test_that("blockRhatESS() reports the pooled variance of each parameter", {
  # computeDiagnostics() uses this to drop parameters that are fixed, so a
  # constant parameter has to come back as exactly zero, at any magnitude.
  arr <- ar1_block(c(0.2, 0.7, 0.4))
  arr[2L, , ] <- 1e6 / 3
  out <- block_rhat_ess(arr)
  expect_identical(out$var[2L], 0)
  expect_identical(out$variable, c(TRUE, FALSE, TRUE))
  expect_equal(out$var,
               apply(matrix(arr, nrow = 3L), 1L, stats::var),
               tolerance = 1e-12)
})

test_that("blockRhatESS() hands a chain its own code declines to coda", {
  # The C++ code returns NA for a chain whose autoregression it will not
  # vouch for, and that parameter is recomputed by coda::effectiveSize()
  # from the draws picked out of the block. No ordinary chain triggers this,
  # so decline one by hand: the answer must still be coda's, which also
  # checks that the right draws are picked out.
  arr <- ar1_block(c(0.2, 0.7, 0.5), nchain = 3L)
  kernel <- occJSDM:::chain_moments_ess_cpp
  testthat::local_mocked_bindings(
    chain_moments_ess_cpp = function(...) {
      out <- kernel(...)
      out$ess[2L, 3L] <- NA_real_
      out
    },
    .package = "occJSDM")
  expect_matches_reference(arr)
})

test_that("blockRhatESS() does not hand coda a parameter that is not variable", {
  # A parameter with an infinite draw has no variance, was never passed to
  # coda, and must not be now: coda stops on it, which would lose the summary
  # of every block after it.
  arr <- ar1_block(c(0.2, 0.7, 0.5))
  arr[2L, 5L, 1L] <- Inf
  out <- block_rhat_ess(arr)
  expect_identical(out$variable, c(TRUE, FALSE, TRUE))
  old <- reference_block(arr[c(1L, 3L), , ])
  expect_equal(out$rhat[out$variable], old$rhat, tolerance = 1e-8)
  expect_equal(out$ess[out$variable], old$ess, tolerance = 1e-8)
})

test_that("blockRhatESS() has no R-hat to give for a single chain", {
  arr <- ar1_block(c(0.2, 0.7), nchain = 1L)
  out <- block_rhat_ess(arr)
  expect_identical(out$rhat, rep(NA_real_, 2L))
  expect_equal(out$ess, reference_block(arr)$ess, tolerance = 1e-8)
})

# computeDiagnostics() against the implementation it replaced ----------------
#
# legacy_computeDiagnostics() is the 0.3.0 function, verbatim (see
# helper-legacy-diagnostics.R). Same input, same console output, except for
# what depends on which R-hat is reported: the R-hat line of each block and
# the convergence warnings. Those were coda's Gelman-Rubin statistic in the
# legacy function and are the rank-normalised R-hat now, so without_rhat()
# takes them out of both sides and the tests after these assert them directly.

# A results_output holding every shape and special case the reporting loop
# branches on.
synthetic_results_output <- function(nchain = 2L, niter = 60L) {
  set.seed(11L)
  n_species <- 5L
  draws <- function(...) {
    array(stats::rnorm(prod(...) * niter * nchain), dim = c(..., niter, nchain))
  }
  # A block whose chains disagree, to trip the R-hat warning.
  split <- draws(3L, n_species)
  if (nchain > 1L) split[, , , 2L] <- split[, , , 2L] + 4
  # A block with one coefficient pinned (a reference level, say).
  pinned <- draws(2L, n_species)
  pinned[1L, 2L, , ] <- 0
  # A block one of whose chains never left its starting value.
  stuck <- draws(n_species)
  stuck[3L, , 1L] <- 0.7
  # A block with a missing draw: skipped without comment.
  holed <- draws(n_species)
  holed[1L, 1L, 1L] <- NA
  # A block with an infinite draw: that parameter alone is left out.
  unbounded <- draws(n_species)
  unbounded[2L, 1L, 1L] <- Inf
  list(
    beta_theta_output = pinned,
    theta0_output = stuck,
    p_output = holed,
    q_output = array(0.05, dim = c(1L, n_species, niter, nchain)),
    z_output = draws(4L, n_species),
    jsdm_output = list(
      B0_output = draws(n_species),
      B_output = split,
      tau_output = unbounded,
      sigmah_output = draws(1L)[1L, , ]
    )
  )
}

capture_with <- function(fun, results_output) {
  warns <- character()
  msgs <- withCallingHandlers(
    testthat::capture_messages(fun(results_output)),
    warning = function(w) {
      warns <<- c(warns, conditionMessage(w))
      invokeRestart("muffleWarning")
    })
  list(messages = msgs, warnings = warns)
}

# The effect-aware check is new as well: without_effect() takes out its two
# summary lines and the coefficient blocks' ESS floor of 100, which are
# asserted in test-quantile-mcse.R.
without_effect <- function(captured) {
  list(messages = captured$messages[!grepl("^  Zero  \\||^        \\| \\[Whether",
                                           captured$messages)],
       warnings = captured$warnings[!grepl("Min ESS of a coefficient",
                                           captured$warnings)])
}

without_rhat <- function(captured) {
  captured <- without_effect(captured)
  list(messages = captured$messages[!grepl("^  R-hat \\|", captured$messages)],
       warnings = captured$warnings[!grepl("^Convergence issue", captured$warnings)])
}

test_that("computeDiagnostics() prints what the coda implementation printed", {
  results_output <- synthetic_results_output()
  new <- capture_with(computeDiagnostics, results_output)
  old <- capture_with(legacy_computeDiagnostics, results_output)
  expect_identical(without_rhat(new), without_rhat(old))
  # One R-hat line a block, as before.
  expect_identical(sum(grepl("^  R-hat \\|", new$messages)),
                   sum(grepl("^  R-hat \\|", old$messages)))

  # Guard against the comparison passing because the input exercised nothing.
  text <- paste(new$messages, collapse = "")
  expect_match(text, "Parameter Set: sigmah (Flattened N = 1)", fixed = TRUE)
  expect_match(text, "All parameters in this set are fixed/constant",
               fixed = TRUE)
  expect_false(grepl("Parameter Set: p ", text, fixed = TRUE))
  expect_true(any(grepl("Convergence issue in 'B_output'", new$warnings)))
})

test_that("computeDiagnostics() prints what the coda implementation printed for one chain", {
  results_output <- synthetic_results_output(nchain = 1L)
  new <- capture_with(computeDiagnostics, results_output)
  expect_identical(without_effect(new),
                   capture_with(legacy_computeDiagnostics, results_output))
  expect_match(paste(new$messages, collapse = ""),
               "Requires multiple chains", fixed = TRUE)
})

test_that("computeDiagnostics() prints what the coda implementation printed for chains of two and three draws", {
  # The shortest chains coda accepts. With two draws every chain is a straight
  # line, so there are no effective draws at all; with three the
  # autoregression can use every degree of freedom the chain has.
  for (niter in 2:3) {
    results_output <- synthetic_results_output(niter = niter)
    expect_identical(
      without_rhat(capture_with(computeDiagnostics, results_output)),
      without_rhat(capture_with(legacy_computeDiagnostics, results_output)),
      info = paste("niter", niter))
  }
})

test_that("computeDiagnostics() prints what the coda implementation printed for a fitted model", {
  # Real sampler output: 20 draws on 2 chains, with the latent factor and
  # spatial blocks a synthetic list does not have.
  for (fit in list(fixture_twostage(), fixture_continuous())) {
    expect_identical(
      without_rhat(capture_with(computeDiagnostics, fit$results_output)),
      without_rhat(capture_with(legacy_computeDiagnostics, fit$results_output)))
  }
})

# The R-hat computeDiagnostics() reports ------------------------------------

# A results_output with one scalar block besides B0, which computeDiagnostics()
# reads the chain dimensions from.
one_block_output <- function(m) {
  set.seed(5L)
  list(jsdm_output = list(
    B0_output = array(stats::rnorm(2L * length(m)), dim = c(2L, dim(m))),
    sigmah_output = m))
}

rhat_warnings <- function(captured) {
  captured$warnings[grepl("^Convergence issue", captured$warnings)]
}

test_that("computeDiagnostics() prints the rank-normalised R-hat of each block", {
  results_output <- synthetic_results_output()
  new <- capture_with(computeDiagnostics, results_output)
  B <- results_output$jsdm_output$B_output
  rhat <- reference_rhat_block(array(B, dim = c(15L, dim(B)[3:4])))
  expect_true(sprintf("  R-hat | Max:  %7.3f | Mean: %7.3f\n", max(rhat), mean(rhat)) %in%
                new$messages)
  expect_true(any(grepl("Convergence issue in 'B_output'", new$warnings)))
})

test_that("computeDiagnostics() does not warn about heavy-tailed chains that agree", {
  # The false warning this statistic was adopted to remove (see
  # test-rank-rhat.R): the legacy function warns, the package does not.
  set.seed(2L)
  results_output <- one_block_output(matrix(exp(3 * stats::rnorm(2000L)), ncol = 2L))
  expect_match(rhat_warnings(capture_with(legacy_computeDiagnostics, results_output)),
               "Convergence issue in 'sigmah_output'", fixed = TRUE)
  expect_identical(rhat_warnings(capture_with(computeDiagnostics, results_output)),
                   character())
})

test_that("computeDiagnostics() warns about chains that disagree in location or in scale", {
  set.seed(3L)
  shifted <- one_block_output(cbind(stats::rnorm(1000L), stats::rnorm(1000L) + 2))
  rescaled <- one_block_output(cbind(stats::rnorm(1000L), 3 * stats::rnorm(1000L)))
  for (results_output in list(shifted, rescaled)) {
    expect_match(rhat_warnings(capture_with(computeDiagnostics, results_output)),
                 "Convergence issue in 'sigmah_output'. Max R-hat > 1.05", fixed = TRUE)
  }
})

test_that("computeDiagnostics() warns over 1.05 and not under it", {
  # The threshold for the rank-normalised R-hat. It was 1.1 for the
  # Gelman-Rubin statistic, which ran further from 1 for the same
  # disagreement between chains.
  set.seed(3L)
  apart <- cbind(stats::rnorm(1000L), stats::rnorm(1000L) + 0.75)
  close <- cbind(stats::rnorm(1000L), stats::rnorm(1000L) + 0.4)
  expect_gt(reference_rhat(apart), 1.05); expect_lt(reference_rhat(apart), 1.1)
  expect_gt(reference_rhat(close), 1.01); expect_lt(reference_rhat(close), 1.05)
  expect_match(rhat_warnings(capture_with(computeDiagnostics, one_block_output(apart))),
               "Convergence issue in 'sigmah_output'. Max R-hat > 1.05", fixed = TRUE)
  expect_identical(rhat_warnings(capture_with(computeDiagnostics, one_block_output(close))),
                   character())
})

test_that("computeDiagnostics() warns about a block one of whose chains never moved", {
  # The stuck chain sits inside the range of the other, so the two have nearly
  # the same mean. The classic statistic warned about it too; this must not be
  # lost.
  set.seed(3L)
  results_output <- one_block_output(cbind(rep(0.25, 1000L), stats::rnorm(1000L)))
  expect_match(rhat_warnings(capture_with(legacy_computeDiagnostics, results_output)),
               "Convergence issue in 'sigmah_output'", fixed = TRUE)
  expect_match(rhat_warnings(capture_with(computeDiagnostics, results_output)),
               "Convergence issue in 'sigmah_output'", fixed = TRUE)
})

test_that("computeDiagnostics() says so when chains are too short for an R-hat", {
  # Half a chain needs two draws, so chains of two or three give no R-hat.
  # Printed as such, not as a maximum of -Inf.
  for (niter in 2:3) {
    new <- capture_with(computeDiagnostics, synthetic_results_output(niter = niter))
    text <- paste(new$messages, collapse = "")
    expect_match(text, "R-hat | [Requires at least 4 draws per chain to compute]",
                 fixed = TRUE, info = paste("niter", niter))
    expect_false(grepl("-Inf", text, fixed = TRUE), info = paste("niter", niter))
    expect_identical(rhat_warnings(new), character(), info = paste("niter", niter))
  }
})

test_that("computeDiagnostics() leaves the draws and the random number stream as they were", {
  # A diagnostic only: nothing it is given changes, and a fit's stored draws
  # do not depend on it.
  results_output <- synthetic_results_output()
  before <- rapply(results_output, function(a) a + 0, how = "list")
  set.seed(12L)
  seed <- .Random.seed
  capture_with(computeDiagnostics, results_output)
  expect_identical(.Random.seed, seed)
  expect_identical(results_output, before)
})

# The size of a count fit -----------------------------------------------------
#
# A count fit's size block is checked on the log scale, as `log(size_output)`
# in the summary and as the `log_size` rows of the table. It is the block
# whose false warnings led to the rank-normalised R-hat: the count model's
# checks recorded the classic statistic at 1.29 on the raw sizes and 1.124 on
# their logs, for chains whose rank-normalised R-hat was 1.015.

# Sizes of three species in two chains that agree. The log size of the first
# has a heavy tail (a t distribution with 2 degrees of freedom).
heavy_tailed_sizes <- function() {
  set.seed(5L)
  log_size <- array(0, dim = c(3L, 1000L, 2L))
  log_size[1L, , ] <- 1 + stats::rt(2000L, df = 2)
  log_size[2:3, , ] <- stats::rnorm(4000L)
  exp(log_size)
}

count_results_output <- function(size) {
  set.seed(6L)
  list(jsdm_output = list(
    B0_output = array(stats::rnorm(length(size)), dim = dim(size)),
    size_output = size))
}

test_that("the classic statistic warned falsely about heavy-tailed sizes, raw and logged", {
  # What the package reported up to 0.3.2 for these draws: over 1.1 on both
  # scales, although the chains are draws from one distribution.
  size <- heavy_tailed_sizes()
  expect_gt(classic_rhat(size[1L, , ]), 1.1)
  expect_gt(classic_rhat(log(size[1L, , ])), 1.1)
})

test_that("computeDiagnostics() does not warn about heavy-tailed sizes of a count fit", {
  size <- heavy_tailed_sizes()
  new <- capture_with(computeDiagnostics, count_results_output(size))
  expect_true(any(grepl("Parameter Set: log(size)", new$messages, fixed = TRUE)))
  expect_identical(rhat_warnings(new), character())
  rhat <- reference_rhat_block(log(size))
  expect_lt(max(rhat), 1.01)
  expect_true(sprintf("  R-hat | Max:  %7.3f | Mean: %7.3f\n", max(rhat), mean(rhat)) %in%
                new$messages)
})

test_that("computeDiagnostics() still warns about sizes whose chains disagree", {
  size <- heavy_tailed_sizes()
  size[2L, , 2L] <- size[2L, , 2L] * exp(2)
  new <- capture_with(computeDiagnostics, count_results_output(size))
  expect_match(rhat_warnings(new),
               "Convergence issue in 'log(size_output)'. Max R-hat > 1.05", fixed = TRUE)
})

test_that("returnConvergenceDiagnostics() gives the log_size rows the rank-normalised R-hat", {
  size <- heavy_tailed_sizes()
  fit <- list(results_output = count_results_output(size),
              infos = list(speciesNames = c("sp1", "sp2", "sp3")))
  diag <- returnConvergenceDiagnostics(fit)
  rows <- diag[diag$param == "log_size", ]
  expect_identical(rows$label1, c("sp1", "sp2", "sp3"))
  expect_equal(rows$rhat, reference_rhat_block(log(size)), tolerance = 1e-12)
  expect_lt(rows$rhat[1L], 1.01)
})

test_that("a fitted count model's log_size rows carry the rank-normalised R-hat", {
  # Real sampler output: 20 draws on 2 chains.
  fit <- cached_fixture("counts_for_rhat", function() {
    sim <- simulate_fixture(model = "counts", n = 40, S = 4, M = 2,
                            useSpatField = FALSE, seed = 8)
    set.seed(21L)
    fit_fixture(sim, spatial = FALSE,
                countModel = list(occupancy = FALSE, offset = "Effort"))
  })
  size <- fit$results_output$jsdm_output$size_output
  diag <- returnConvergenceDiagnostics(fit)
  rows <- diag[diag$param == "log_size", ]
  rhat <- reference_rhat_block(log(size))
  # In so short a fit a size can have a chain that never moved. The table
  # gives such a parameter no R-hat, as it always has (see the computeRhat()
  # tests); the summary counts it.
  stuck <- apply(size, 1L, function(m) any(apply(m, 2L, stats::var) == 0))
  expect_true(any(!stuck))
  expect_equal(rows$rhat[!stuck], rhat[!stuck], tolerance = 1e-12)
  expect_true(all(is.na(rows$rhat[stuck])))
  new <- capture_with(computeDiagnostics, fit$results_output)
  expect_true(sprintf("  R-hat | Max:  %7.3f | Mean: %7.3f\n", max(rhat), mean(rhat)) %in%
                new$messages)
})
