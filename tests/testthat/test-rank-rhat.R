# The R-hat the package reports: rankNormalisedRhat() in R/rank-rhat.R.
#
# Up to 0.3.2 the package reported the Gelman-Rubin statistic of coda. It is
# built on means and variances, so on draws with heavy tails it warned of
# chains that agreed, and it compared whole chains, so it could not see chains
# that drift together. The rank-normalised R-hat of Vehtari and others (2021)
# is the larger of two split-chain R-hats, one on the ranks of the draws and
# one on the ranks of their distances from the median.
#
# The oracles are in helper-rank-rhat.R: the definition written out for one
# parameter (always run), posterior::rhat() where that package is installed,
# and values posterior 1.7.0 gave for draws made by formula.

rank_rhat <- function(m) {
  occJSDM:::rankNormalisedRhat(m, 1L, nrow(m), ncol(m))
}

# Agreement with the references ---------------------------------------------

test_that("rankNormalisedRhat() is the statistic written out from its definition", {
  for (name in names(rhat_cases())) {
    m <- rhat_cases()[[name]]
    expect_equal(rank_rhat(m), reference_rhat(m), tolerance = 1e-12, info = name)
  }
})

test_that("rankNormalisedRhat() equals posterior::rhat()", {
  skip_if_not_installed("posterior")
  for (name in names(rhat_cases())) {
    m <- rhat_cases()[[name]]
    expect_equal(rank_rhat(m), posterior::rhat(m), tolerance = 1e-12, info = name)
  }
})

test_that("rankNormalisedRhat() gives the values posterior 1.7.0 gave", {
  # The same comparison for machines without posterior: the values below are
  # posterior::rhat() of these matrices, from posterior 1.7.0 under R 4.6.1.
  m <- formula_draws()
  expect_equal(rank_rhat(m), 1.046284113205601, tolerance = 1e-12)
  expect_equal(rank_rhat(m[1:100, 1:2]), 0.996047807916166, tolerance = 1e-12)
  expect_equal(rank_rhat(round(2 * m)), 1.032384420204339, tolerance = 1e-12)
  expect_equal(rank_rhat(tan(1.5 * m)), 1.030888114786929, tolerance = 1e-12)
  expect_equal(rank_rhat(m %*% diag(c(1, 4, 1))), 1.350877767635454, tolerance = 1e-12)
})

test_that("rankNormalisedRhat() gives each parameter of a block its own draws", {
  # A block is read in place as [n_params, niter, nchain], so one parameter's
  # draws are n_params apart. Parameters with different answers, so that a
  # wrong stride cannot pass.
  cases <- rhat_cases()[c("independent", "tied", "heavy_tailed", "shifted",
                          "rescaled", "one_chain_stuck", "drifting")]
  arr <- aperm(simplify2array(cases), c(3L, 1L, 2L))
  expected <- unname(vapply(cases, reference_rhat, numeric(1L)))
  expect_gt(diff(range(expected)), 0.5)
  expect_equal(occJSDM:::rankNormalisedRhat(arr, 7L, 200L, 2L), expected,
               tolerance = 1e-12)

  # The leading dimensions are flattened: a [2, 3, niter, nchain] array is a
  # block of six parameters.
  arr4 <- array(arr[1:6, , ], dim = c(2L, 3L, 200L, 2L))
  expect_equal(occJSDM:::rankNormalisedRhat(arr4, 6L, 200L, 2L), expected[1:6],
               tolerance = 1e-12)
})

# What it must and must not flag ---------------------------------------------
#
# The package warns above 1.05. It warned above 1.1 on the classic statistic,
# so that is the line the classic values are compared with here.

test_that("rankNormalisedRhat() does not flag heavy-tailed chains that agree", {
  # Both chains are independent draws from one log-normal distribution with a
  # standard deviation of 3 on the log scale. The classic statistic is over
  # 1.1, because one chain holds a draw large enough to set its variance; the
  # ranks are indifferent to how large it is.
  set.seed(2L)
  m <- matrix(exp(3 * stats::rnorm(2000L)), ncol = 2L)
  expect_gt(classic_rhat(m), 1.1)
  expect_lt(rank_rhat(m), 1.01)
})

test_that("rankNormalisedRhat() flags chains that disagree in location", {
  set.seed(3L)
  m <- cbind(stats::rnorm(1000L), stats::rnorm(1000L) + 2)
  expect_gt(rank_rhat(m), 1.1)
})

test_that("rankNormalisedRhat() flags chains that disagree only in scale", {
  # One centre, standard deviations of 1 and 3. The ranks of the draws do not
  # separate the chains; the ranks of their distances from the median do.
  set.seed(3L)
  m <- cbind(stats::rnorm(1000L), 3 * stats::rnorm(1000L))
  expect_gt(rank_rhat(m), 1.1)
})

test_that("rankNormalisedRhat() flags chains that drift together", {
  # Each chain is cut in two, so chains that have not settled disagree with
  # themselves. The classic statistic compares whole chains and reads 1.
  m <- rhat_cases()$drifting
  expect_lt(classic_rhat(m), 1.05)
  expect_gt(rank_rhat(m), 1.1)
})

test_that("rankNormalisedRhat() flags a chain that never moved beside one that did", {
  # The stuck chain sits inside the other's range, so the two have nearly the
  # same mean. Its distances from the median are all alike, which is what
  # gives it away.
  expect_gt(rank_rhat(rhat_cases()$one_chain_stuck), 1.1)
})

# Draws it cannot summarise --------------------------------------------------

test_that("rankNormalisedRhat() is NA for a parameter that never moved", {
  expect_identical(rank_rhat(matrix(3.7, nrow = 50L, ncol = 2L)), NA_real_)
  arr <- array(stats::rnorm(3L * 50L * 2L), dim = c(3L, 50L, 2L))
  arr[2L, , ] <- 1e6 / 3
  out <- occJSDM:::rankNormalisedRhat(arr, 3L, 50L, 2L)
  expect_identical(is.na(out), c(FALSE, TRUE, FALSE))
})

test_that("rankNormalisedRhat() is infinite when no chain moved and the chains differ", {
  # Between-chain variance with no within-chain variance, as the classic
  # statistic reported it.
  m <- cbind(rep(0.25, 50L), rep(-0.5, 50L))
  expect_identical(rank_rhat(m), Inf)
})

test_that("rankNormalisedRhat() is NA for chains of fewer than four draws", {
  # Half a chain needs two draws to have a variance.
  for (niter in 1:3) {
    m <- matrix(stats::rnorm(niter * 2L), ncol = 2L)
    expect_identical(rank_rhat(m), NA_real_, info = paste("niter", niter))
  }
  expect_true(is.finite(rank_rhat(matrix(stats::rnorm(8L), ncol = 2L))))
})

test_that("rankNormalisedRhat() is NA for a parameter with a missing draw", {
  arr <- array(stats::rnorm(2L * 50L * 2L), dim = c(2L, 50L, 2L))
  arr[1L, 7L, 2L] <- NA
  out <- occJSDM:::rankNormalisedRhat(arr, 2L, 50L, 2L)
  expect_identical(is.na(out), c(TRUE, FALSE))
})

test_that("rankNormalisedRhat() uses the ranks alone when the distances from the median are all alike", {
  # Draws that take two values equally often are all the same distance from
  # their median, so the second R-hat does not exist. The first one does.
  m <- cbind(rep(c(0, 1), 50L), rep(c(1, 0), 50L))
  expect_equal(rank_rhat(m), reference_rhat(m), tolerance = 1e-12)
  expect_true(is.finite(rank_rhat(m)))
})

test_that("rankNormalisedRhat() has an R-hat for every parameter and no more", {
  arr <- array(stats::rnorm(5L * 20L * 3L), dim = c(5L, 20L, 3L))
  out <- occJSDM:::rankNormalisedRhat(arr, 5L, 20L, 3L)
  expect_type(out, "double")
  expect_length(out, 5L)
  expect_error(occJSDM:::rankNormalisedRhat(arr, 4L, 20L, 3L), "n_params")
})

test_that("rankNormalisedRhat() draws no random numbers and leaves the draws alone", {
  # runOccJSDM() calls the diagnostics at the end of a fit. They must not move
  # the random number stream a later call continues from.
  set.seed(9L)
  arr <- array(stats::rnorm(4L * 30L * 2L), dim = c(4L, 30L, 2L))
  arr[2L, , ] <- round(arr[2L, , ])  # ties, which rank() could break at random
  before <- arr + 0
  seed <- .Random.seed
  occJSDM:::rankNormalisedRhat(arr, 4L, 30L, 2L)
  expect_identical(.Random.seed, seed)
  expect_identical(arr, before)
})
