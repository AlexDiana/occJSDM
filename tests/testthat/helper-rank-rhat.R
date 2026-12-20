# Reference values for the R-hat the package reports (R/rank-rhat.R).
#
# reference_rhat() is the rank-normalised R-hat of Vehtari, Gelman, Simpson,
# Carpenter and Burkner (2021, doi:10.1214/20-BA1221) written out from its
# definition, one step per line, for one parameter. It is the oracle for the
# package's own function, which does the same arithmetic for a whole block of
# parameters read in place. Do not edit it to make a test pass.
#
# m: the draws of one parameter, one row per iteration and one column per
# chain.
reference_rhat <- function(m) {
  if (anyNA(m) || nrow(m) < 4L) return(NA_real_)
  # Each chain is cut into its first and second half. An odd chain loses its
  # middle draw.
  halves <- function(m) {
    n <- nrow(m)
    h <- n %/% 2L
    cbind(m[seq_len(h), , drop = FALSE], m[(n - h + 1L):n, , drop = FALSE])
  }
  # Every draw is replaced by the normal score of its rank among all draws.
  normal_scores <- function(s) {
    array(stats::qnorm((rank(s) - 3 / 8) / (length(s) + 1 / 4)), dim(s))
  }
  # The R-hat of Gelman and others (2013) on those scores.
  split_rhat <- function(s) {
    if (max(s) == min(s)) return(NA_real_)
    z <- normal_scores(s)
    n <- nrow(z)
    between <- n * stats::var(colMeans(z))
    within <- mean(apply(z, 2L, stats::var))
    sqrt((between / within + n - 1) / n)
  }
  bulk <- split_rhat(halves(m))
  # The same on the distances from the median, which is what sees chains that
  # differ in spread and not in location.
  folded <- split_rhat(halves(abs(m - stats::median(m))))
  if (is.na(bulk) && is.na(folded)) NA_real_ else max(bulk, folded, na.rm = TRUE)
}

# reference_rhat() for every parameter of a block of shape
# [n_params, niter, nchain].
reference_rhat_block <- function(arr) {
  d <- dim(arr)
  vapply(seq_len(d[1L]), function(p) {
    reference_rhat(matrix(arr[p, , ], nrow = d[2L], ncol = d[3L]))
  }, numeric(1L))
}

# The statistic the package reported up to 0.3.2: the Gelman-Rubin potential
# scale reduction factor of coda, with its degrees-of-freedom correction, on
# whole chains.
classic_rhat <- function(m) {
  chains <- coda::mcmc.list(lapply(seq_len(ncol(m)), function(ch) coda::mcmc(m[, ch])))
  unname(coda::gelman.diag(chains, autoburnin = FALSE)$psrf[1L, 1L])
}

# Draws of one parameter with the features the statistic has to cope with.
# Each is an iteration-by-chain matrix.
rhat_cases <- function() {
  set.seed(101L)
  ar1 <- function(n, rho) as.numeric(stats::filter(stats::rnorm(n), rho, method = "recursive"))
  list(
    independent = matrix(stats::rnorm(400L), ncol = 2L),
    odd_length = matrix(stats::rnorm(303L), ncol = 3L),
    autocorrelated = vapply(c(0.3, 0.6, 0.9, 0.95), function(rho) ar1(250L, rho), numeric(250L)),
    tied = round(matrix(stats::rnorm(400L), ncol = 2L)),
    two_valued = matrix(as.numeric(stats::runif(600L) < 0.3), ncol = 3L),
    heavy_tailed = matrix(stats::rcauchy(400L), ncol = 2L),
    shifted = cbind(stats::rnorm(200L), stats::rnorm(200L) + 0.7),
    rescaled = cbind(stats::rnorm(200L), 3 * stats::rnorm(200L)),
    one_chain_stuck = cbind(rep(0.25, 200L), stats::rnorm(200L)),
    drifting = cbind(seq(0, 1, length.out = 200L), seq(0, 1, length.out = 200L)) +
      matrix(stats::rnorm(400L, sd = 0.1), ncol = 2L),
    shortest = matrix(stats::rnorm(8L), ncol = 2L),
    five_draws = matrix(stats::rnorm(15L), ncol = 3L)
  )
}

# Draws made by formula and not by a random number generator, so that the
# values posterior::rhat() gave for them can be written into a test.
formula_draws <- function() {
  i <- seq_len(101L)
  cbind(sin(0.7 * i) + 0.3 * cos(1.3 * i^2),
        sin(0.7 * i + 1) + 0.3 * cos(0.9 * i^2),
        0.2 + sin(1.1 * i) * cos(0.37 * i))
}
