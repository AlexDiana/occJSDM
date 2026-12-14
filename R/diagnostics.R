#' Pad a posterior array to 4 dimensions
#'
#' Internal helper. MCMC output arrays produced by [runOccJSDM()] vary in
#' shape depending on whether a parameter is indexed by nothing (scalar,
#' `[niter, nchain]`), one index (e.g. species-only, `[dim1, niter, nchain]`),
#' or two indices (e.g. covariate x species, `[dim1, dim2, niter, nchain]`).
#' This pads the first two cases up to the common 4-dimensional shape so
#' downstream diagnostics can treat every parameter uniformly.
#'
#' @param param_output A numeric array with 2, 3, or 4 dimensions, with the
#'   last two dimensions always being `niter` and `nchain`.
#' @return A 4-dimensional array `[dim1, dim2, niter, nchain]`.
#' @noRd
as4d <- function(param_output) {
  d <- dim(param_output)
  if (is.null(d)) {
    stop("param_output must be an array with 2, 3, or 4 dimensions")
  }

  nd <- length(d)

  if (nd == 4) {
    return(param_output)
  } else if (nd == 3) {
    dn <- dimnames(param_output)
    if (!is.null(dn)) dn <- list(dn[[1]], NULL, dn[[2]], dn[[3]])
    return(array(param_output, dim = c(d[1], 1, d[2], d[3]), dimnames = dn))
  } else if (nd == 2) {
    dn <- dimnames(param_output)
    if (!is.null(dn)) dn <- list(NULL, NULL, dn[[1]], dn[[2]])
    return(array(param_output, dim = c(1, 1, d[1], d[2]), dimnames = dn))
  } else {
    stop("param_output must be an array with 2, 3, or 4 dimensions")
  }
}

#' Compute effective sample size for an MCMC output array
#'
#' @param param_output A numeric array with 2, 3, or 4 dimensions
#'   (`[dim1, dim2, niter, nchain]`, or a 2- or 3-dimensional array missing
#'   one or both of the leading index dimensions).
#'
#' @return A `dim1` x `dim2` matrix of effective sample sizes (pooled across
#'   chains).
#' @noRd
computeESSparams <- function(param_output) {
  param_output <- as4d(param_output)

  dim1 <- dim(param_output)[1]
  dim2 <- dim(param_output)[2]
  nchain <- dim(param_output)[4]

  ESS_param <- matrix(NA_real_, dim1, dim2)
  if (dim1 > 0 & dim2 > 0) {
    for (x in 1:dim1) {
      for (y in 1:dim2) {
        chains <- lapply(1:nchain, function(i) coda::mcmc(param_output[x, y, , i]))
        mcmc_list <- coda::mcmc.list(chains)
        ESS_param[x, y] <- coda::effectiveSize(mcmc_list)
      }
    }
  }

  ESS_param
}

#' Compute Rhat for an MCMC output array
#'
#' Per-element rank-normalised R-hat (see [rankNormalisedRhat()]). Up to
#' 0.3.2 this was the Gelman-Rubin statistic of [coda::gelman.diag()].
#' Elements with fewer than two chains, or where any chain never moved (zero
#' variance), are returned as `NA`, as they always were, and so are elements
#' whose chains have fewer than four draws.
#'
#' @param param_output A numeric array with 2, 3, or 4 dimensions
#'   (`[dim1, dim2, niter, nchain]`, or a 2- or 3-dimensional array missing
#'   one or both of the leading index dimensions).
#'
#' @return A `dim1` x `dim2` matrix of Rhat values.
#' @noRd
computeRhat <- function(param_output) {
  param_output <- as4d(param_output)

  dim1 <- dim(param_output)[1]
  dim2 <- dim(param_output)[2]
  niter <- dim(param_output)[3]
  nchain <- dim(param_output)[4]

  Rhat <- matrix(NA_real_, dim1, dim2)

  if (nchain < 2) {
    return(Rhat)
  }

  for (x in seq_len(dim1)) {
    for (y in seq_len(dim2)) {
      chains <- lapply(seq_len(nchain), function(i) param_output[x, y, , i])
      variances <- vapply(chains, stats::var, numeric(1))
      if (any(variances == 0)) {
        Rhat[x, y] <- NA_real_
      } else {
        Rhat[x, y] <- rankNormalisedRhat(unlist(chains), 1L, niter, nchain)
      }
    }
  }

  Rhat
}

#' Reshape a posterior array into a long-format tibble
#'
#' Internal helper feeding [plotTraceplot()]. Produces one row per draw per
#' chain per parameter element.
#'
#' @param param_output A numeric array with 2, 3, or 4 dimensions.
#' @param param_name A label for the parameter, stored in the `param` column.
#' @param dimnames1 Optional labels for the first index dimension (e.g.
#'   covariate names). Defaults to the array's labels, or `1:dim1` if unlabelled.
#' @param dimnames2 Optional labels for the second index dimension (e.g.
#'   species names). Defaults to the array's labels, or `1:dim2` if unlabelled.
#'
#' @return A tibble with columns `param`, `label1`, `label2`, `chain`, `iter`,
#'   `value`.
#' @noRd
paramOutputToLong <- function(param_output, param_name = "parameter",
                               dimnames1 = NULL, dimnames2 = NULL) {
  param_output <- as4d(param_output)

  dim1 <- dim(param_output)[1]
  dim2 <- dim(param_output)[2]
  niter <- dim(param_output)[3]
  nchain <- dim(param_output)[4]

  label1 <- if (!is.null(dimnames1)) dimnames1 else dimnames(param_output)[[1]]
  label2 <- if (!is.null(dimnames2)) dimnames2 else dimnames(param_output)[[2]]
  if (is.null(label1)) label1 <- as.character(seq_len(dim1))
  if (is.null(label2)) label2 <- as.character(seq_len(dim2))

  purrr::map_dfr(seq_len(dim1), function(x) {
    purrr::map_dfr(seq_len(dim2), function(y) {
      purrr::map_dfr(seq_len(nchain), function(ch) {
        tibble::tibble(
          param = param_name,
          label1 = label1[x],
          label2 = label2[y],
          chain = factor(ch),
          iter = seq_len(niter),
          value = param_output[x, y, , ch]
        )
      })
    })
  })
}

#' Summarise a posterior array into a tidy diagnostics table
#'
#' Computes posterior mean, standard deviation, 95% credible interval,
#' Rhat (rank-normalised, see [computeRhat()]), and effective sample size for
#' every element of a posterior array, pooling draws across chains for the
#' summary statistics.
#'
#' @param param_output A numeric array with 2, 3, or 4 dimensions
#'   (`[dim1, dim2, niter, nchain]`, or a 2- or 3-dimensional array missing
#'   one or both of the leading index dimensions).
#' @param param_name A label for the parameter, stored in the `param` column.
#' @param dimnames1 Optional labels for the first index dimension (e.g.
#'   covariate names). Defaults to `1:dim1`.
#' @param dimnames2 Optional labels for the second index dimension (e.g.
#'   species names). Defaults to `1:dim2`.
#' @param effect_rows Which values of the first index are effects, for which
#'   being away from zero is a conclusion: a logical vector recycled to
#'   `dim1`. Those rows get a `zero_margin` (see [zeroMargin()]) and a
#'   `p_positive`; the others get `NA`.
#'
#' @return A tibble with columns `param`, `idx1`, `idx2`, `label1`, `label2`,
#'   `mean`, `sd`, `q2.5`, `q97.5`, `rhat`, `ess`, `mcse_q2.5`, `mcse_q97.5`,
#'   `zero_margin` and `p_positive`.
#' @noRd
summarisePosterior <- function(param_output, param_name = "parameter",
                                dimnames1 = NULL, dimnames2 = NULL,
                                effect_rows = FALSE) {
  param_output <- as4d(param_output)

  dim1 <- dim(param_output)[1]
  dim2 <- dim(param_output)[2]

  ess <- computeESSparams(param_output)
  rhat <- computeRhat(param_output)

  label1 <- if (!is.null(dimnames1)) dimnames1 else as.character(seq_len(dim1))
  label2 <- if (!is.null(dimnames2)) dimnames2 else as.character(seq_len(dim2))
  effect_rows <- rep_len(as.logical(effect_rows), dim1)

  purrr::map_dfr(seq_len(dim1), function(x) {
    purrr::map_dfr(seq_len(dim2), function(y) {
      draws <- as.vector(param_output[x, y, , ])
      zm <- zeroMargin(matrix(draws, nrow = dim(param_output)[3]))
      p_pos <- if (effect_rows[x]) {
        pPositive(mean(draws), stats::sd(draws), ess[x, y])
      } else {
        NA_real_
      }
      tibble::tibble(
        param = param_name,
        idx1 = x,
        idx2 = y,
        label1 = label1[x],
        label2 = label2[y],
        mean = mean(draws),
        sd = stats::sd(draws),
        q2.5 = as.numeric(stats::quantile(draws, .025)),
        q97.5 = as.numeric(stats::quantile(draws, .975)),
        rhat = rhat[x, y],
        ess = ess[x, y],
        mcse_q2.5 = zm$mcse_lower,
        mcse_q97.5 = zm$mcse_upper,
        zero_margin = if (effect_rows[x]) zm$margin else NA_real_,
        p_positive = p_pos
      )
    })
  })
}

#' Plot MCMC trace plots for a posterior array
#'
#' Faceted per-chain trace plots for every element of a posterior array.
#'
#' Chains are coloured from the colour-blind-safe Okabe-Ito palette (recycled,
#' with a warning, beyond eight chains); add \code{ggplot2::scale_colour_manual()}
#' to the returned plot to use other colours.
#'
#' @param param_output A numeric array with 2, 3, or 4 dimensions
#'   (`[dim1, dim2, niter, nchain]`, or a 2- or 3-dimensional array missing
#'   one or both of the leading index dimensions).
#' @param param_name A label for the parameter, used for the y-axis title.
#' @param dimnames1 Optional labels for the first index dimension (e.g.
#'   covariate names). Defaults to the array's labels, or `1:dim1` if unlabelled.
#' @param dimnames2 Optional labels for the second index dimension (e.g.
#'   species names). Defaults to the array's labels, or `1:dim2` if unlabelled.
#'
#' @return A `ggplot` object.
#' @export
plotTraceplot <- function(param_output, param_name = "parameter",
                           dimnames1 = NULL, dimnames2 = NULL) {
  df <- paramOutputToLong(param_output, param_name, dimnames1, dimnames2)

  facet_formula <- if (dplyr::n_distinct(df$label2) > 1) {
    ggplot2::vars(label1, label2)
  } else {
    ggplot2::vars(label1)
  }

  ggplot2::ggplot(df, ggplot2::aes(x = iter, y = value, color = chain)) +
    ggplot2::geom_line(alpha = .7) +
    ggplot2::scale_colour_manual(values = okabe_ito(nlevels(df$chain))) +
    ggplot2::facet_wrap(facet_formula, scales = "free_y") +
    ggplot2::labs(x = "Iteration", y = param_name, color = "Chain")
}

#' Assemble a tidy MCMC convergence diagnostics table for a fitted model
#'
#' Convenience wrapper around [summarisePosterior()] that assembles one
#' tidy table across the main occupancy/detection coefficients of a fitted
#' [runOccJSDM()] model: `beta0_psi`, `beta_psi`, `beta_theta`, `p`, `q`, and
#' `theta0`, and `mu_b0`, the community mean of `beta0_psi`, when the fit
#' estimated it (`listPriors$b0_prior = "community"`). A count fit (see
#' [countModel]) adds a `log_size` block, the diagnostics of the log of each
#' species' size, one row per species. Components not present
#' in `fitmodel$results_output` (e.g. `beta_theta`/`p`/`q` for a JSDM-only
#' fit) are silently skipped.
#'
#' @param fitmodel A model object returned by [runOccJSDM()].
#'
#' @return A tibble with columns `param`, `idx1`, `idx2`, `label1`, `label2`,
#'   `mean`, `sd`, `q2.5`, `q97.5`, `rhat`, `ess`, `mcse_q2.5`,
#'   `mcse_q97.5`, `zero_margin` and `p_positive`, one row per parameter
#'   element. `rhat` is the rank-normalised R-hat of Vehtari and others
#'   (2021), described in \code{\link{computeDiagnostics}}; up to occJSDM
#'   0.3.2 it was the Gelman-Rubin statistic of the `coda` package, so its
#'   values differ from those of earlier versions for the same draws. It is
#'   `NA` for a single chain, for chains of fewer than four draws and for a
#'   parameter one of whose chains never moved. `ess` is the effective sample
#'   size of the `coda` package, as before.
#'
#'   `mcse_q2.5` and `mcse_q97.5` are the Monte Carlo standard errors of the
#'   two ends of the 95% interval: how far each end would typically move if
#'   the chains were run again (Vehtari and others 2021, as
#'   `posterior::mcse_quantile()` computes them). `zero_margin` is given for
#'   the coefficients of `beta_psi` (except the embedding columns of a fit
#'   made with `embeddingVars`) and of `beta_theta` (except its intercept),
#'   and is `NA` for every other parameter. It is the distance from zero of
#'   the end of the interval nearer zero, in units of that end's standard
#'   error. Below 2, another run could put that end on the other side of
#'   zero, so whether the interval excludes zero is not settled by the chains:
#'   run them longer if the coefficient matters. It weighs the precision of
#'   the chains against the size of the effect, as `ess` alone cannot. An
#'   interval of 2.1 to 2.2 is settled with an `ess` of 100, and one of 0.001
#'   to 3 is not with an `ess` of 1,000. See \code{\link{computeDiagnostics}}.
#'
#'   `p_positive`, for the same coefficients, is the posterior probability
#'   that the effect is positive, under a normal approximation to the
#'   posterior that allows for the Monte Carlo error of its mean:
#'   `pnorm(mean / (sd * sqrt(1 + 1 / ess)))`, as Alex Diana proposed. One
#'   minus it is the probability that the effect is negative. It says how
#'   sure the posterior is of the sign. It is not a test of whether the
#'   chains are long enough: the factor `sqrt(1 + 1 / ess)` is under 1.005
#'   for any `ess` over 100, so the value barely depends on chain length,
#'   and that is the question `zero_margin` answers. The normal
#'   approximation can be poor for a skewed or heavy-tailed posterior, where
#'   the share of draws above zero is the better guide.
#' @export
returnConvergenceDiagnostics <- function(fitmodel) {
  results_output <- fitmodel$results_output

  speciesNames <- fitmodel$infos$speciesNames
  psiCovNames <- colnames(fitmodel$X_psi)
  thetaCovNames <- colnames(fitmodel$X_theta)
  primerNames <- if (!is.null(fitmodel$infos$primerNames)) {
    as.character(fitmodel$infos$primerNames)
  } else {
    NULL
  }

  # Under the grouped prior single embedding coefficients are not pinned down
  # (see returnGroupedConvergence()), so they get no zero_margin.
  embedding_columns <- FALSE
  coef_prior <- fitmodel$infos$coef_prior
  if (!is.null(coef_prior) && identical(coef_prior$type, "grouped") &&
      !is.null(coef_prior$is_emb)) {
    embedding_columns <- as.logical(coef_prior$is_emb)
  }

  pieces <- list()

  if (!is.null(results_output$jsdm_output$B0_output)) {
    pieces$beta0_psi <- summarisePosterior(
      results_output$jsdm_output$B0_output,
      param_name = "beta0_psi",
      dimnames1 = speciesNames
    )
  }

  if (!is.null(results_output$jsdm_output$mu_b0_output)) {
    pieces$mu_b0 <- summarisePosterior(
      results_output$jsdm_output$mu_b0_output,
      param_name = "mu_b0"
    )
  }

  if (!is.null(results_output$jsdm_output$B_output)) {
    pieces$beta_psi <- summarisePosterior(
      results_output$jsdm_output$B_output,
      param_name = "beta_psi",
      dimnames1 = psiCovNames,
      dimnames2 = speciesNames,
      effect_rows = !embedding_columns
    )
  }

  if (!is.null(results_output$beta_theta_output)) {
    # The first collection covariate is always the intercept (see
    # process_covariates()), and nothing is concluded from it being away
    # from zero.
    pieces$beta_theta <- summarisePosterior(
      results_output$beta_theta_output,
      param_name = "beta_theta",
      dimnames1 = thetaCovNames,
      dimnames2 = speciesNames,
      effect_rows = seq_len(dim(results_output$beta_theta_output)[1]) > 1
    )
  }

  if (!is.null(results_output$p_output)) {
    pieces$p <- summarisePosterior(
      results_output$p_output,
      param_name = "p",
      dimnames1 = primerNames,
      dimnames2 = speciesNames
    )
  }

  if (!is.null(results_output$q_output)) {
    pieces$q <- summarisePosterior(
      results_output$q_output,
      param_name = "q",
      dimnames1 = primerNames,
      dimnames2 = speciesNames
    )
  }

  if (!is.null(results_output$theta0_output)) {
    pieces$theta0 <- summarisePosterior(
      results_output$theta0_output,
      param_name = "theta0",
      dimnames1 = speciesNames
    )
  }

  if (!is.null(results_output$jsdm_output$size_output)) {
    pieces$log_size <- summarisePosterior(
      log(results_output$jsdm_output$size_output),
      param_name = "log_size",
      dimnames1 = speciesNames
    )
  }

  dplyr::bind_rows(pieces)
}

#' Mean of each row, computed the way `mean()` computes it
#'
#' `rowMeans()` makes one pass. `mean()`, and so `var()` and `cov()`, add a
#' second pass that removes the rounding error of the first, which is what
#' makes the mean of identical values exactly that value. The pooled variance
#' below has an exact zero in its degenerate case (a parameter that never
#' moved), so it needs the same mean.
#'
#' @param x A numeric matrix.
#' @return A vector of row means.
#' @noRd
rowMeansRefined <- function(x) {
  m <- rowMeans(x)
  m + rowMeans(x - m)
}

#' R-hat and effective sample size for a block of parameters
#'
#' What [computeDiagnostics()] reports for one parameter block, computed one
#' parameter at a time so that time and memory grow in proportion to the
#' number of parameters. Up to 0.3.0 the block went to `coda::gelman.diag()`
#' and `coda::effectiveSize()` whole, and `gelman.diag()` forms several
#' parameters-by-parameters matrices even with `multivariate = FALSE`, so a
#' block of a few thousand coefficients took minutes and gigabytes.
#'
#' The effective sample size is coda's. For each chain it is computed in C++
#' (`chain_moments_ess_cpp()`) by the same method as `coda::effectiveSize()`
#' and summed over chains. For the rare chain where the autoregression behind
#' it is numerically singular, the C++ code declines and that one parameter is
#' given to `coda::effectiveSize()` itself.
#'
#' The R-hat is the rank-normalised R-hat of Vehtari and others (2021), from
#' [rankNormalisedRhat()]. Up to 0.3.2 it was the Gelman-Rubin statistic of
#' `coda::gelman.diag()`, computed from each chain's mean and variance.
#'
#' A parameter is `variable` when the variance of all its draws, pooled over
#' chains, exceeds `1e-12`. The others (fixed parameters, and any with an
#' infinite draw, whose variance is not a number) were never passed to coda
#' and are not here either: [computeDiagnostics()] leaves them out of its
#' summary.
#'
#' @param arr An array of draws whose last two dimensions are iteration and
#'   chain. The leading dimensions, flattened, index the parameters. It is not
#'   copied.
#' @param n_params,niter,nchain Number of parameters, of draws per chain and
#'   of chains; `length(arr)` must be their product.
#' @param effect Optional logical vector, one entry per parameter, `TRUE` for
#'   the coefficients that get the effect-aware check (see [zeroMargin()]).
#' @return A list of four vectors with one entry per parameter: `var`, the
#'   pooled variance; `variable`, whether it exceeds the threshold; `rhat`
#'   (`NA` with fewer than two chains, or fewer than four draws in each); and
#'   `ess`. `rhat` and `ess` mean
#'   nothing where `variable` is `FALSE`. And `chain_mean`, a matrix with one
#'   row per parameter and one column per chain: each chain's mean. With
#'   `effect`, also `effect` itself and `zero_margin`, `NA` except for the
#'   variable parameters that `effect` names.
#' @noRd
blockRhatESS <- function(arr, n_params, niter, nchain, effect = NULL) {
  chains <- chain_moments_ess_cpp(arr, n_params, niter, nchain)

  # The variance of all of a parameter's draws, from the within-chain and
  # between-chain sums of squares. A chain of one draw has no variance of its
  # own and contributes nothing within.
  grand_mean <- rowMeansRefined(chains$mean)
  within_ss <- if (niter > 1) (niter - 1) * rowSums(chains$var) else 0
  pooled_var <- (within_ss +
                   niter * rowSums((chains$mean - grand_mean)^2)) /
    (niter * nchain - 1)
  variable <- !is.na(pooled_var) & pooled_var > 1e-12

  ess <- rowSums(chains$ess)
  for (p in which(variable & is.na(ess))) {
    idx <- p + (seq_len(niter) - 1) * as.double(n_params)
    ess[p] <- sum(coda::effectiveSize(coda::mcmc.list(
      lapply(seq_len(nchain), function(ch) {
        coda::mcmc(arr[idx + (ch - 1) * as.double(n_params) * niter])
      }))))
  }

  rhat <- if (nchain > 1) {
    rankNormalisedRhat(arr, n_params, niter, nchain)
  } else {
    rep(NA_real_, n_params)
  }

  out <- list(var = pooled_var, variable = variable, rhat = rhat, ess = ess,
              chain_mean = chains$mean)

  if (!is.null(effect)) {
    effect <- rep_len(as.logical(effect), n_params)
    zero_margin <- rep(NA_real_, n_params)
    all_draws <- (seq_len(niter * nchain) - 1) * as.double(n_params)
    for (p in which(effect & variable)) {
      zero_margin[p] <- zeroMargin(matrix(arr[p + all_draws], niter, nchain),
                                  both = FALSE)$margin
    }
    out$effect <- effect
    out$zero_margin <- zero_margin
  }

  out
}

#' Compute diagnostics
#'
#' @details
#' Prints MCMC convergence diagnostics (R-hat and effective sample size) to
#' the console for each block of parameters in a fitted model's
#' `results_output` (e.g. `beta0_psi`, `beta_psi`, `beta_theta`, `p`, `q`,
#' `theta0`), skipping latent-state components (`z_output`, `w_output`,
#' `theta_output`, `idx_ls_output`, `varPart_output`, and, in a count fit,
#' `zeros_output`) and any block that is
#' entirely fixed/constant. In a count fit the size block (`size_output`) is
#' checked on the log scale, as `log(size_output)`, because the raw draws have
#' extreme right tails. Emits a warning for any parameter block whose
#' max R-hat exceeds 1.05 or minimum ESS falls below 50, and for a block of
#' coefficients (`B` and `beta_theta`) whose smallest ESS among the
#' coefficients falls below 100. For those blocks it also prints how many
#' coefficients have an interval whose end nearest zero is within 2 Monte
#' Carlo standard errors of zero (see "Effects near zero"). Called
#' automatically at the end of \code{\link{runOccJSDM}}.
#'
#' For a fit made with `embeddingVars` (see
#' \link[=grouped-prior]{grouped-prior}) the latent trait blocks (`A_output`
#' and `C_output`) are skipped as well, and so is the measured-group scale
#' (`sigmab_output`) when every occupancy covariate is an embedding column,
#' because nothing informs that scale then. With `embedding_rows`, which
#' [runOccJSDM()] supplies for such a fit, the embedding rows of `B` are
#' reported without a warning and the scales of the prior on the log scale;
#' the checks that do test such a fit are in [returnGroupedConvergence()].
#'
#' @section The R-hat reported:
#' The R-hat is the rank-normalised R-hat of Vehtari and others (2021), as
#' the `posterior` package computes it. Every chain is cut into its first and
#' second half, each draw is replaced by the normal score of its rank among
#' all the draws of the parameter, and the usual R-hat is taken over the half
#' chains. The same is done on the distance of each draw from the median. The
#' larger of the two numbers is reported. A heavy tail does not inflate it,
#' and it sees chains that differ in spread, and chains that drift together,
#' as well as chains that differ in location.
#'
#' Up to occJSDM 0.3.2 the R-hat was the Gelman-Rubin statistic of the `coda`
#' package. The values printed here, and those in the `rhat` column of
#' \code{\link{returnConvergenceDiagnostics}}, therefore differ from those of
#' earlier versions for the same draws, and a block can gain or lose its
#' warning. The draws stored in a fit do not depend on the diagnostics and
#' are unchanged. The effective sample size is the same statistic as before.
#'
#' For the same disagreement between chains the rank-normalised R-hat is
#' usually the closer to 1. Two chains whose centres are one posterior
#' standard deviation apart give about 1.15, and gave about 1.5. The warning
#' is therefore raised over 1.05, where it was raised over 1.1 up to 0.3.2.
#' With two chains that is centres about 0.55 standard deviations apart; the
#' earlier statistic passed 1.1 at about 0.45. It is a coarse screen for a
#' fit that has just finished. Vehtari and others recommend 1.01 for the
#' parameters a conclusion rests on, which
#' \code{\link{returnConvergenceDiagnostics}} lets you apply to each one. No
#' R-hat is given for a single chain, or for chains of fewer than four draws.
#'
#' @section Effects near zero:
#' An effective sample size alone does not say whether the chains are long
#' enough for a coefficient, because that depends on the size of the effect.
#' An interval of 2.1 to 2.2 is settled with an ESS of 100: another run would
#' move it by much less than its distance from zero. An interval of 0.001 to
#' 3 is not settled with an ESS of 1,000: another run could put its lower end
#' below zero.
#'
#' So for each coefficient of `B` (the occupancy covariates, except the
#' embedding columns of a fit made with `embeddingVars`) and of `beta_theta`
#' (the collection covariates, except the intercept), the summary takes the
#' end of the 95% interval that is nearer zero and its Monte Carlo standard
#' error: how far that end would typically move if the chains were run again
#' (Vehtari and others 2021, section 4.3, as `posterior::mcse_quantile()`
#' computes it). The line `Zero` counts the coefficients whose end is fewer
#' than 2 of those standard errors from zero. Whether their interval excludes
#' zero is not settled by the chains, and if a conclusion rests on one of
#' them, run the chains longer. The `zero_margin` column of
#' \code{\link{returnConvergenceDiagnostics}} gives the distance for each
#' coefficient.
#'
#' The count is printed and does not raise a warning. In a fit with many
#' coefficients a few of them nearly always sit this close to zero: longer
#' chains make the window narrower, so the count falls, but slowly (it about
#' halves when the chains are four times as long) and not to zero. In
#' simulations, a coefficient that was counted had its "excludes zero" verdict
#' reversed by an independent rerun a quarter to a third of the time, and one that was
#' not counted fewer than one time in 150; the counted coefficients held about
#' 9 in 10 of the reversals.
#'
#' The standard errors need enough effective draws to be trusted, so a
#' coefficient block also warns when its smallest effective sample size is
#' below 100, where other blocks warn below 50.
#'
#' @references
#' Vehtari, A., Gelman, A., Simpson, D., Carpenter, B. and Burkner, P.-C.
#' (2021). Rank-normalization, folding, and localization: an improved R-hat
#' for assessing convergence of MCMC (with discussion). \emph{Bayesian
#' Analysis} 16, 667-718. \doi{10.1214/20-BA1221}
#'
#' @param results_output The `results_output` element of a fitted model, as
#'   returned by \code{\link{runOccJSDM}} (`fitModel$results_output`).
#' @param embedding_rows Optional. For a fit made with `embeddingVars`, a
#'   logical vector with one entry per row of `B_output` (per occupancy design
#'   column), `TRUE` for the embedding columns. With it, the measured rows of
#'   `B` are reported as `B (measured)`, with the usual warnings; the
#'   embedding rows are reported as `B (embedding)` with no warning, because
#'   single embedding coefficients are not pinned down under the grouped prior
#'   and their R-hat is not a test of convergence (see
#'   [returnGroupedConvergence()]); and the scales of the prior are reported
#'   on the log scale. [runOccJSDM()] passes it. Its length must be the
#'   number of rows of `B_output`. Left out, the report is as it has always
#'   been.
#'
#' @return `NULL`, invisibly. Called for its side effect of printing
#'   diagnostics to the console.
#' @export
computeDiagnostics <- function(results_output, embedding_rows = NULL){

  nchain <- dim(results_output$jsdm_output$B0_output)[3]
  niter <- dim(results_output$jsdm_output$B0_output)[2]

  results_output_all <- c(
    results_output[names(results_output) != "jsdm_output"],
    results_output$jsdm_output)

  # Under the grouped prior the latent trait weights are not identified one
  # by one; the scales and B are what mix and mean something.
  skip_params <- c("z_output","w_output","psi_output",
                   "theta_output","idx_ls_output","varPart_output",
                   "zeros_output")
  lambda_output <- results_output$jsdm_output$lambda_output
  if (!is.null(lambda_output)) {
    skip_params <- c(skip_params, "A_output", "C_output")
    # When every occupancy covariate is an embedding column nothing informs
    # the measured-group scale: sigmab_output is then a draw from its prior,
    # and whether those draws agree across chains says nothing about the fit.
    if (dim(lambda_output)[1] == dim(results_output$jsdm_output$B_output)[1]) {
      skip_params <- c(skip_params, "sigmab_output")
    }
  }

  # A fit with embedding columns whose rows of B are known: the measured and
  # the embedding rows of B are reported apart, and the scales on the log
  # scale (see the @details).
  split_embedding <- !is.null(embedding_rows) && !is.null(lambda_output)
  if (split_embedding) {
    n_rows <- dim(results_output$jsdm_output$B_output)[1]
    if (length(embedding_rows) != n_rows) {
      stop("embedding_rows must have one entry per row of B_output (", n_rows,
           "), not ", length(embedding_rows))
    }
  }

  # One block of parameters: R-hat and ESS for each, the two summary lines,
  # and the warnings. `param_name` is the name the R-hat warning carries and
  # `print_name` the one printed and carried by the ESS warning, as always.
  # report_summary() does the printing and warning from a block's R-hat and
  # ESS, so that one pass over an array can serve several reports.
  report_block <- function(arr, param_name,
                           print_name = gsub("_output","",param_name),
                           warn = TRUE, note = NULL, effect = NULL) {

      dims <- dim(arr)

      if (is.null(dims) || length(dims) < 2 || any(dims== 0 ) || anyNA(arr) ) {
        return(invisible(NULL))
      }

      ndim <- length(dims)

      if (ndim == 2) {
        n_params <- 1
      } else {
        n_params <- prod(dims[1:(ndim - 2)])
      }

      # R-hat and ESS for every parameter of the block, one parameter at a
      # time (see blockRhatESS()). A block whose size is not
      # n_params * niter * nchain is first recycled or truncated to that shape,
      # as it always has been.
      if (length(arr) != n_params * niter * nchain) {
        arr <- array(arr, dim = c(n_params, niter, nchain))
      }
      block <- blockRhatESS(arr, n_params, niter, nchain, effect)
      report_summary(block, n_params, param_name, print_name, warn, note)
  }

  report_summary <- function(block, n_params, param_name, print_name,
                             warn = TRUE, note = NULL) {

      # Keep only parameters with variance greater than a tiny threshold
      is_variable <- block$variable
      valid_params <- sum(is_variable)

      if (valid_params == 0) {
        message(sprintf("\nParameter Set: %s", param_name))
        message("--------------------------------------------------")
        message("  [Skipped: All parameters in this set are fixed/constant]")
        return(invisible(NULL))
      }

      # Diagnostics, without the fixed parameters
      ess <- block$ess[is_variable]
      rhat <- block$rhat[is_variable]

      # Print Summary
      param_name_to_print <- print_name
      message(sprintf("\nParameter Set: %s (Flattened N = %d)", param_name_to_print, n_params))
      message("--------------------------------------------------")

      # Use suppressWarnings for min/max to prevent warnings if all values are NA (e.g., fixed params)
      max_rhat <- suppressWarnings(max(rhat, na.rm = TRUE))
      mean_rhat <- mean(rhat, na.rm = TRUE)
      min_ess <- suppressWarnings(min(ess, na.rm = TRUE))
      mean_ess <- mean(ess, na.rm = TRUE)

      if (nchain > 1 && niter < 4) {
        message("  R-hat | [Requires at least 4 draws per chain to compute]")
      } else if (nchain > 1) {
        max_rhat <- suppressWarnings(max(rhat, na.rm = TRUE))
        mean_rhat <- mean(rhat, na.rm = TRUE)
        message(sprintf("  R-hat | Max:  %7.3f | Mean: %7.3f", max_rhat, mean_rhat))

        if (warn && is.finite(max_rhat) && max_rhat > 1.05) {
          warning(sprintf("Convergence issue in '%s'. Max R-hat > 1.05", param_name), call. = FALSE)
        }
      } else {
        message("  R-hat | [Requires multiple chains to compute]")
      }

      message(sprintf("  ESS   | Min:  %7.1f | Mean: %7.1f", min_ess, mean_ess))

      # The effect-aware check, for blocks that hold coefficients (see the
      # section "Effects near zero" of the help page).
      effect <- if (is.null(block$effect)) rep(FALSE, length(is_variable)) else
        block$effect
      effect <- effect & is_variable
      n_effect <- sum(effect)
      min_effect_ess <- suppressWarnings(min(block$ess[effect], na.rm = TRUE))
      n_near <- 0L
      if (n_effect > 0) {
        margin <- block$zero_margin[effect]
        n_near <- sum(!is.na(margin) & margin < EFFECT_LIMITS$margin)
        # A line and not a warning: some coefficient of a large fit is nearly
        # always this close to zero however long the chains (see "Effects
        # near zero" in the help page).
        message(sprintf("  Zero  | %d of %d coefficients: 95%% interval end within %g MCSE of zero",
                        n_near, n_effect, EFFECT_LIMITS$margin))
        if (n_near > 0) {
          message("        | [Whether their intervals exclude zero could change on another run: see zero_margin in returnConvergenceDiagnostics()]")
        }
      }

      if (warn && is.finite(min_ess) && min_ess < 50) {
        warning(sprintf("Low ESS in '%s'. Min ESS < 50", param_name_to_print), call. = FALSE)
      } else if (warn && is.finite(min_effect_ess) &&
                 min_effect_ess < EFFECT_LIMITS$min_ess) {
        warning(sprintf("Low ESS in '%s'. Min ESS of a coefficient < %d",
                        param_name_to_print, EFFECT_LIMITS$min_ess), call. = FALSE)
      }

      if (!is.null(note)) message(note)

      invisible(NULL)
  }

  for (param_name in names(results_output_all)) {

    if(!(param_name %in% skip_params)){

      arr <- results_output_all[[param_name]]

      if (split_embedding && param_name == "B_output" && length(dim(arr)) == 4 &&
          identical(as.numeric(dim(arr)[3:4]), as.numeric(c(niter, nchain))) &&
          !anyNA(arr)) {
        # One pass over the whole of B, which is not copied; the measured and
        # the embedding coefficients are told apart afterwards. Coefficient i
        # of species j is entry i + (j - 1) * nrow.
        emb <- rep(as.logical(embedding_rows), times = dim(arr)[2])
        block <- blockRhatESS(arr, length(emb), niter, nchain, effect = !emb)
        pick <- function(keep) lapply(block[c("var", "variable", "rhat", "ess",
                                              "effect", "zero_margin")],
                                      function(v) v[keep])
        if (any(!emb)) {
          report_summary(pick(!emb), sum(!emb), "B (measured)", "B (measured)")
        }
        report_summary(pick(emb), sum(emb), "B (embedding)", "B (embedding)",
                       warn = FALSE,
                       note = "  [Not a test of convergence under the grouped prior: see returnGroupedConvergence()]")
      } else if (split_embedding &&
                 param_name %in% c("sigmab_output", "sigmaemb_output", "lambda_output") &&
                 !anyNA(arr) && all(arr > 0)) {
        log_name <- paste("log", gsub("_output", "", param_name))
        report_block(log(arr), log_name, log_name)
      } else if (param_name == "size_output" && is.numeric(arr)) {
        # The size sampler works on log(size), and the raw draws have extreme
        # right tails, so the check runs on the log scale. Those tails inflated
        # the Gelman-Rubin R-hat reported up to 0.3.2. The rank-normalised
        # R-hat is indifferent to them, but the effective sample size is still
        # computed from means and variances.
        report_block(log(arr), "log(size_output)")
      } else if (param_name == "B_output" && is.null(lambda_output)) {
        # Without embedding_rows the rows of a fit with embedding columns
        # cannot be told apart, and single embedding coefficients are not
        # pinned down, so only a fit without them gets the check here.
        report_block(arr, param_name, effect = TRUE)
      } else if (param_name == "beta_theta_output" && length(dim(arr)) == 4) {
        # Row 1 is the intercept of the collection model (see
        # process_covariates()); the rest are effects.
        report_block(arr, param_name,
                     effect = rep(seq_len(dim(arr)[1]) > 1, times = dim(arr)[2]))
      } else {
        report_block(arr, param_name)
      }

    }

  }

  message("\n==================================================")

  invisible(NULL)

}
