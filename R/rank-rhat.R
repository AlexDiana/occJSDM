#' Rank-normalised R-hat for a block of parameters
#'
#' The R-hat the package reports: the rank-normalised split R-hat of Vehtari,
#' Gelman, Simpson, Carpenter and Burkner (2021), as `posterior::rhat()`
#' computes it. For each parameter it is the larger of two numbers.
#'
#' 1. Each chain is cut into its first and second half (an odd chain loses its
#'    middle draw), every draw is replaced by the normal score of its rank
#'    among all the draws, ties sharing their average rank, and the R-hat of
#'    Gelman and others (2013) is taken over the half chains: the square root
#'    of `(between / within + n - 1) / n`, with `n` the length of a half
#'    chain, `within` the mean of the half chains' variances and `between`
#'    `n` times the variance of their means.
#' 2. The same, on the absolute distance of each draw from the median of all
#'    the parameter's draws. This one sees chains that differ in spread and
#'    not in location.
#'
#' Ranks do not depend on how large a draw is, so a heavy tail cannot inflate
#' the statistic, and cutting the chains in two lets it see chains that drift
#' together. Up to 0.3.2 the package reported the Gelman-Rubin statistic of
#' `coda::gelman.diag()`, which is built on the means and variances of whole
#' chains.
#'
#' A parameter gets `NA` when its draws are all one value, when any is
#' missing, or when the chains have fewer than four draws, so that half a
#' chain has no variance. When no half chain moved and the chains are at
#' different values the result is `Inf`. When the distances from the median
#' are all one value (draws that take two values equally often) the second
#' number does not exist and the first is returned; `posterior::rhat()`
#' returns `NA` there. No random numbers are drawn.
#'
#' The cost is two sorts of a parameter's draws, so time grows in proportion
#' to the number of parameters, and memory beyond the result is a few vectors
#' the length of one parameter's draws.
#'
#' @param arr An array of draws whose last two dimensions are iteration and
#'   chain. The leading dimensions, flattened, index the parameters. It is not
#'   copied.
#' @param n_params,niter,nchain Number of parameters, of draws per chain and
#'   of chains; `length(arr)` must be their product.
#' @return A vector with one R-hat per parameter.
#' @references
#' Vehtari, A., Gelman, A., Simpson, D., Carpenter, B. and Burkner, P.-C.
#' (2021). Rank-normalization, folding, and localization: an improved R-hat
#' for assessing convergence of MCMC (with discussion). *Bayesian Analysis*
#' 16, 667-718. \doi{10.1214/20-BA1221}
#' @noRd
rankNormalisedRhat <- function(arr, n_params, niter, nchain) {
  if (length(arr) != as.double(n_params) * niter * nchain) {
    stop("arr does not have n_params * niter * nchain elements")
  }
  rhat <- rep(NA_real_, n_params)
  half <- niter %/% 2L
  if (half < 2L) {
    return(rhat)
  }

  # Where one parameter's draws are, as offsets from its first draw: all of
  # them, and those of the half chains in order (the first and the second half
  # of chain 1, then of chain 2, and so on).
  stride <- as.double(n_params)
  all_draws <- (seq_len(niter * nchain) - 1) * stride
  kept_iter <- c(seq_len(half), (niter - half + 1L):niter)
  kept <- as.vector(outer(kept_iter, (seq_len(nchain) - 1L) * niter, `+`))
  n_halves <- 2L * nchain
  n_kept <- half * n_halves

  # The normal score of every rank a draw can have. With ties sharing their
  # average rank, ranks are multiples of one half, so rank r is entry 2r - 1.
  scores <- stats::qnorm((seq(1, n_kept, by = 0.5) - 3 / 8) / (n_kept + 1 / 4))
  half_of <- rep(seq_len(n_halves), each = half)

  # The split R-hat of one parameter's kept draws, or NA if any is missing or
  # they are all one value. The mean of each half chain is taken in two
  # passes, as mean() takes it, so that a half chain that never moved has a
  # variance of exactly zero.
  split_rhat <- function(x) {
    if (anyNA(x) || max(x) == min(x)) {
      return(NA_real_)
    }
    z <- matrix(scores[2 * rank(x) - 1], nrow = half)
    half_mean <- colMeans(z)
    half_mean <- half_mean + colMeans(z - half_mean[half_of])
    within <- sum((z - half_mean[half_of])^2) / ((half - 1) * n_halves)
    between <- half * stats::var(half_mean)
    sqrt((between / within + half - 1) / half)
  }

  for (p in seq_len(n_params)) {
    x <- arr[p + all_draws]
    bulk <- split_rhat(x[kept])
    folded <- split_rhat(abs(x - stats::median(x))[kept])
    rhat[p] <- if (is.na(folded)) bulk else if (is.na(bulk)) folded else max(bulk, folded)
  }

  rhat
}
