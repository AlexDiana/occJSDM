# Reading and validating the count model's inputs for runOccJSDM(): the
# countModel argument, the count response and the size prior; and the
# post-fit pieces that only a count fit has
# (dev/superpowers/specs/2026-11-12-count-model-design.md).
#
# Only returnZeroCheck() is exported. read_count_model() returns NULL when
# countModel is NULL, so a fit without it takes no new path.

# The entries a countModel list may hold.
count_model_entries <- c("family", "occupancy", "offset", "zeros")

# The default standard deviation of the half-normal prior on 1 / sqrt(size).
count_size_prior_default <- 0.5

# Validate countModel against the sample table data$info. Returns NULL, or a
# list of family, occupancy, offset (a column name or NULL) and log_effort,
# one value per row of data_info.
read_count_model <- function(countModel, data_info) {
  if (is.null(countModel)) return(NULL)
  if (!is.list(countModel))
    stop("countModel must be NULL or a list; see ?countModel", call. = FALSE)
  nms <- names(countModel)
  if (length(countModel) > 0 && is.null(nms)) nms <- rep("", length(countModel))
  unknown <- unique(nms[!nms %in% count_model_entries])
  if (length(unknown) > 0)
    stop("countModel has unknown entries: ",
         paste(ifelse(unknown == "", "(unnamed)", unknown), collapse = ", "),
         call. = FALSE)
  occupancy <- countModel$occupancy
  if (!is.logical(occupancy) || length(occupancy) != 1 || is.na(occupancy))
    stop("countModel$occupancy must be TRUE or FALSE: TRUE fits the shared-predictor ",
         "model, in which the covariates act on occupancy; FALSE fits the plain count ",
         "JSDM, in which they act on the expected count", call. = FALSE)
  family <- if (is.null(countModel$family)) "negbin" else countModel$family
  if (!identical(family, "negbin"))
    stop("countModel$family must be \"negbin\"", call. = FALSE)
  offset <- countModel$offset
  if (is.null(offset)) {
    log_effort <- rep(0, nrow(data_info))
  } else {
    if (!is.character(offset) || length(offset) != 1 || is.na(offset) ||
        !offset %in% names(data_info))
      stop("countModel$offset must name one column of data$info", call. = FALSE)
    effort <- data_info[[offset]]
    if (!is.numeric(effort) || !all(is.finite(effort)) || any(effort <= 0))
      stop("The effort in data$info$", offset, " must be finite and positive",
           call. = FALSE)
    log_effort <- log(effort)
  }
  out <- list(family = "negbin", occupancy = occupancy, offset = offset, log_effort = log_effort)
  # How zeros are read in the shared-predictor model: "mixed" (the default; a
  # zero at an occupied site can come from the count distribution) or
  # "absence" (a site where every observed count is zero is an absence).
  zeros <- countModel$zeros
  if (!is.null(zeros) && !occupancy)
    stop("countModel$zeros requires occupancy = TRUE", call. = FALSE)
  if (occupancy) {
    if (is.null(zeros)) zeros <- "mixed"
    if (!is.character(zeros) || length(zeros) != 1L || is.na(zeros) ||
        !zeros %in% c("mixed", "absence"))
      stop("countModel$zeros must be \"mixed\" or \"absence\"", call. = FALSE)
    out$zeros <- zeros
  }
  out
}

# Stop unless the response is whole numbers of at least 0. A count may be
# missing (NA), but every species needs at least one that is not.
check_count_response <- function(OTU) {
  y <- as.matrix(OTU)
  seen <- y[!is.na(y)]
  if (!is.numeric(y) || any(!is.finite(seen)) || any(seen < 0) ||
      any(seen != floor(seen)))
    stop("With countModel set, data$OTU must hold whole numbers of at least 0",
         call. = FALSE)
  if (any(colSums(!is.na(y)) == 0))
    stop("With countModel set, every species in data$OTU needs at least one ",
         "count that is not missing", call. = FALSE)
  invisible(TRUE)
}

# The standard deviation of the half-normal prior on 1 / sqrt(size). `counts`
# says whether this is a count fit. NULL for a non-count fit without the setting.
read_size_prior <- function(listPriors, counts) {
  value <- listPriors$size_prior_sd
  if (!counts) {
    if (!is.null(value))
      stop("size_prior_sd requires countModel", call. = FALSE)
    return(NULL)
  }
  if (is.null(value)) return(count_size_prior_default)
  if (!is.numeric(value) || length(value) != 1 || !is.finite(value) || value <= 0)
    stop("size_prior_sd must be a finite positive number", call. = FALSE)
  value
}

# The default standard deviations of the priors on tau_0 (Normal, mean 0) and
# tau (Normal, mean 0, truncated to positive values) in the shared-predictor
# model. Alex confirmed them on 12 December 2026 (question 17).
count_tau0_sd_default <- 2
count_tau_sd_default <- 1

# TRUE when count_model asks for the shared-predictor model.
count_occupancy_on <- function(count_model) isTRUE(count_model$occupancy)

# The priors on tau_0 and tau, read from listPriors: NULL unless count_model
# is the shared-predictor model, where the entries are allowed.
read_count_tau_prior <- function(priors, count_model) {
  keys <- c("count_tau0_sd", "count_tau_sd", "count_tau0_prior")
  given <- keys[keys %in% names(priors)]
  if (!count_occupancy_on(count_model)) {
    if (length(given))
      stop(given[1], " requires countModel with occupancy = TRUE", call. = FALSE)
    return(NULL)
  }
  read_one <- function(key, default) {
    value <- priors[[key]]
    if (is.null(value)) return(default)
    if (!is.numeric(value) || length(value) != 1L || !is.finite(value) || value <= 0)
      stop(key, " must be a finite positive number", call. = FALSE)
    unname(value)
  }
  # The default is "community" (Doug, 14 December 2026), unless count_tau0_sd
  # is given, which asks for the fixed prior.
  type <- priors[["count_tau0_prior"]]
  if (is.null(type)) type <- if (is.null(priors[["count_tau0_sd"]])) "community" else "fixed"
  if (!is.character(type) || length(type) != 1L || is.na(type) || !type %in% c("fixed", "community"))
    stop("count_tau0_prior must be \"fixed\" or \"community\"", call. = FALSE)
  if (type == "community" && !is.null(priors[["count_tau0_sd"]]))
    stop("count_tau0_sd cannot be set with count_tau0_prior = \"community\"", call. = FALSE)
  out <- list(tau0_sd = read_one("count_tau0_sd", count_tau0_sd_default),
              tau_sd = read_one("count_tau_sd", count_tau_sd_default))
  # The community prior: tau_0 ~ Normal(m, s^2) for every species, with m and
  # s^2 drawn each iteration (count_tau0_community_draw()), starting at 0 and 1.
  if (type == "community") {
    out$tau0_prior <- "community"
    out$tau0_mean <- 0
    out$tau0_sd <- 1
  }
  out
}

# The hyperpriors of count_tau0_prior = "community": m ~ Normal(m_mean,
# m_sd^2), wide because tau_0 depends on the units of the effort offset, and
# s^2 ~ InvGamma(s2_shape, s2_scale), as for the community size prior.
count_tau0_community_hyper <- list(m_mean = 0, m_sd = 5, s2_shape = 2, s2_scale = 1)

# Draw m and then s^2 of the community prior on tau_0 from their conjugate
# conditionals, given the current tau_0 and s^2. Draws one normal and then
# one gamma.
count_tau0_community_draw <- function(tau0, s2, hyper = count_tau0_community_hyper) {
  S <- length(tau0)
  precision <- S / s2 + 1 / hyper$m_sd^2
  m <- (sum(tau0) / s2 + hyper$m_mean / hyper$m_sd^2) / precision + stats::rnorm(1) / sqrt(precision)
  s2 <- 1 / stats::rgamma(1, shape = hyper$s2_shape + S / 2,
                          rate = hyper$s2_scale + sum((tau0 - m)^2) / 2)
  list(m = m, s2 = s2)
}

# The extra moves of the shared-predictor model, read from MCMCparams: NULL
# unless count_model is the shared-predictor model. interweave (default TRUE)
# switches the interweaving step for tau; shift is "none", "compensated" or
# "both", and defaults to "compensated" under the community intercept prior
# and to "none" otherwise, because the shift moves need mu_b0.
read_count_moves <- function(MCMCparams, count_model, intercept_prior) {
  keys <- c("count_interweave", "count_shift", "count_centre")
  given <- keys[keys %in% names(MCMCparams)]
  if (!count_occupancy_on(count_model)) {
    if (length(given))
      stop(given[1], " requires countModel with occupancy = TRUE", call. = FALSE)
    return(NULL)
  }
  interweave <- MCMCparams[["count_interweave"]]
  if (is.null(interweave)) interweave <- TRUE
  if (!is.logical(interweave) || length(interweave) != 1L || is.na(interweave))
    stop("count_interweave must be TRUE or FALSE", call. = FALSE)
  community <- identical(intercept_prior$type, "community")
  shift <- MCMCparams[["count_shift"]]
  if (is.null(shift)) {
    shift <- if (community) "compensated" else "none"
  } else {
    if (!is.character(shift) || length(shift) != 1L || is.na(shift) ||
        !shift %in% c("none", "compensated", "both"))
      stop("count_shift must be \"none\", \"compensated\" or \"both\"", call. = FALSE)
    if (shift != "none" && !community)
      stop("count_shift requires b0_prior = 'community', which needs more than one species",
           call. = FALSE)
  }
  # The per-species centring move (R/count_moves.R), on by default: it made
  # tau_0 and tau of the commonest species converge (stage3-report.md).
  centre <- MCMCparams[["count_centre"]]
  if (is.null(centre)) centre <- TRUE
  if (!is.logical(centre) || length(centre) != 1L || is.na(centre))
    stop("count_centre must be TRUE or FALSE", call. = FALSE)
  list(interweave = interweave, shift = shift, centre = centre)
}

# The prior on the sizes, read from listPriors$size_prior: "fixed" (each size
# has the half-normal prior of size_prior_sd), "community" (each log size is
# Normal with a mean and variance estimated from all the species) or, in the
# shared-predictor model only, "auto", which resolve_size_prior() turns into
# one of the two from the number of samples per site. The default is "auto"
# in the shared-predictor model, unless size_prior_sd is given, and "fixed"
# in the plain count JSDM. NULL without countModel.
read_size_prior_type <- function(listPriors, counts, occupancy = FALSE) {
  value <- listPriors[["size_prior"]]   # [[ ]]: $ would match size_prior_sd
  if (!counts) {
    if (!is.null(value))
      stop("size_prior requires countModel", call. = FALSE)
    return(NULL)
  }
  if (is.null(value))
    return(if (occupancy && is.null(listPriors$size_prior_sd)) "auto" else "fixed")
  if (!is.character(value) || length(value) != 1L || is.na(value) ||
      !value %in% c("fixed", "community", "auto"))
    stop("size_prior must be \"fixed\", \"community\" or \"auto\"", call. = FALSE)
  if (value == "auto" && !occupancy)
    stop("size_prior = \"auto\" requires countModel with occupancy = TRUE", call. = FALSE)
  if (value != "fixed" && !is.null(listPriors$size_prior_sd))
    stop("size_prior_sd applies only to size_prior = \"fixed\"", call. = FALSE)
  value
}

# Resolve size_prior = "auto" from the number of samples per site: "fixed"
# when the median number of samples per site is 1, "community" otherwise
# (dev/count-model/stage3-report.md: at one sample per site the community
# prior raises the estimated occupancy; with more samples it costs almost
# nothing and recovers the sizes of rare species). site_index gives the site
# of each sample row. Returns the type and, for "auto", the note to print.
resolve_size_prior <- function(type, site_index) {
  if (!identical(type, "auto")) return(list(type = type, note = NULL))
  samples <- stats::median(tabulate(site_index)[unique(site_index)])
  chosen <- if (samples > 1) "community" else "fixed"
  note <- sprintf(paste0(
    "Count model: size prior \"%s\", chosen because the median number of ",
    "samples per site is %s (\"fixed\" at one sample per site, \"community\" ",
    "with more). Set listPriors$size_prior to \"fixed\" or \"community\" to ",
    "choose it yourself."), chosen, format(samples))
  list(type = chosen, note = note)
}

# The hyperpriors of the community prior on the log sizes: the mean m is
# Normal(2, 2^2) and the variance s^2 inverse-gamma with shape 2 and scale 1.
count_size_community_hyper <- list(m_mean = 2, m_sd = 2, s2_shape = 2, s2_scale = 1)

# Draw m and then s^2 of the community prior on the log sizes from their
# conjugate conditionals, given the current sizes and s^2. Draws one normal
# and then one gamma.
count_size_community_draw <- function(size, s2, hyper = count_size_community_hyper) {
  x <- log(size)
  S <- length(x)
  precision <- S / s2 + 1 / hyper$m_sd^2
  m <- (sum(x) / s2 + hyper$m_mean / hyper$m_sd^2) / precision + stats::rnorm(1) / sqrt(precision)
  s2 <- 1 / stats::rgamma(1, shape = hyper$s2_shape + S / 2,
                          rate = hyper$s2_scale + sum((x - m)^2) / 2)
  list(m = m, s2 = s2)
}

# Stop when fitModel is a count fit. `what` names the calling function. Called
# first by the functions whose output is an occupancy probability; for any
# other fit it does nothing.
stop_if_count_fit <- function(fitModel, what) {
  if (identical(fitModel$infos$jsdmModel, "counts"))
    stop(what, " is not defined for a count fit: its predictor is the log of the ",
         "expected count, not an occupancy probability", call. = FALSE)
  invisible(NULL)
}

#' Check the zero counts of a count fit
#'
#' Compare the number of zero counts of each species with the numbers in
#' replicate data drawn from the fitted count model.
#'
#' @param fitModel A count fit returned by [runOccJSDM()] with `countModel` set.
#'
#' @return A data frame with one row per species: `species`, `observed` (the
#'   zero counts in the data), `predicted_mean`, `predicted_lower` and
#'   `predicted_upper` (the mean and the 2.5% and 97.5% quantiles of the zero
#'   counts in the replicates) and `p_more_zeros`, the share of replicates with
#'   at least as many zeros as were observed.
#'
#' @md
#' @export
returnZeroCheck <- function(fitModel) {
  zeros <- fitModel$results_output$jsdm_output$zeros_output
  if (is.null(fitModel$infos$count) || is.null(zeros))
    stop("returnZeroCheck needs a count fit", call. = FALSE)
  S <- fitModel$infos$S
  # one row per species, one column per saved draw over all chains
  replicates <- matrix(zeros, nrow = S)
  observed <- fitModel$infos$count$observed_zeros
  quantiles <- apply(replicates, 1L, stats::quantile, probs = c(.025, .975), names = FALSE)
  data.frame(
    species = as.character(fitModel$infos$speciesNames),
    observed = observed,
    predicted_mean = rowMeans(replicates),
    predicted_lower = quantiles[1L, ],
    predicted_upper = quantiles[2L, ],
    p_more_zeros = rowMeans(replicates >= observed)
  )
}

# Width of the central 95% interval of the log size under the size prior.
# 1 / sqrt(size) is half-normal with standard deviation sd, so
# log(size) = -2 * log(sd * |Z|) and the width, 2 * log(q(0.975) / q(0.025))
# for the quantiles q of |Z|, does not depend on sd: about 8.54.
size_prior_log_width <- function() {
  2 * log(stats::qnorm(0.5 + 0.975 / 2) / stats::qnorm(0.5 + 0.025 / 2))
}

# For each species, the width of the central 95% posterior interval of the log
# size as a share of the prior's. size_output is species by iterations by
# chains (or species by draws).
size_prior_share <- function(size_output) {
  log_size <- matrix(log(size_output), nrow = dim(size_output)[1])
  width <- apply(log_size, 1L, function(v) diff(stats::quantile(v, c(0.025, 0.975), names = FALSE)))
  width / size_prior_log_width()
}

# Message, at the end of a count fit, how many species' sizes are set mostly by
# their prior. Silent when there are none.
message_prior_dominated_sizes <- function(size_output, threshold = 0.5) {
  share <- size_prior_share(size_output)
  n_flagged <- sum(share > threshold)
  if (n_flagged > 0L)
    message(sprintf(paste0(
      "The size of %d of %d species is set mostly by its prior: the data narrow ",
      "the prior's interval for the log size by less than half. Do not interpret ",
      "these sizes; see returnSizeSummary()."), n_flagged, length(share)))
  invisible(n_flagged)
}

#' Summarise the size of each species in a count fit, and flag the ones set by
#' the prior
#'
#' The size of the negative binomial says how much more variable a species'
#' counts are than a Poisson. Where a species has few counts above 1, the data
#' say little about it and its posterior stays close to its prior. Such sizes
#' carry no information about the species and should not be interpreted.
#'
#' A species is flagged when the central 95% posterior interval of its log
#' size is more than `threshold` times as wide as the prior's. The prior's
#' interval of the log size is about 8.5 units wide whatever
#' `listPriors$size_prior_sd`, so the share does not depend on that setting.
#' The intercepts and coefficients of a flagged species are not affected by the
#' flag and can still be read.
#'
#' In five fits of one simulated dataset (40 species, one sample per site,
#' effort 1), the flag at the default threshold caught 88 of the 89 sizes that
#' were wrong by more than a factor of 2, and flagged 14 sizes that were close
#' to the truth by chance. Most species with mean counts below about 0.5 were
#' flagged, and almost none above. Replicate samples per site add information
#' about the size and should flag fewer species.
#'
#' @param fitModel A count fit returned by [runOccJSDM()] with `countModel` set.
#' @param threshold The share of the prior's interval width above which a
#'   size is flagged. The default is 0.5.
#'
#' @return A data frame with one row per species: `species`, `median`,
#'   `lower` and `upper` (the posterior median and the 2.5% and 97.5%
#'   quantiles of the size), `prior_share` (the width of the 95% posterior
#'   interval of the log size as a share of the prior's) and `prior_dominated`
#'   (`TRUE` when `prior_share` is above `threshold`).
#'
#' @md
#' @export
returnSizeSummary <- function(fitModel, threshold = 0.5) {
  size <- fitModel$results_output$jsdm_output$size_output
  if (is.null(fitModel$infos$count) || is.null(size))
    stop("returnSizeSummary needs a count fit", call. = FALSE)
  if (identical(fitModel$infos$count[["size_prior"]], "community"))
    stop("returnSizeSummary compares each size with the fixed prior; under ",
         "size_prior = \"community\" read the sizes with returnPosteriorDraws(fit, \"size\")",
         call. = FALSE)
  if (!is.numeric(threshold) || length(threshold) != 1L || !is.finite(threshold) || threshold <= 0)
    stop("threshold must be a single positive number", call. = FALSE)
  draws <- matrix(size, nrow = dim(size)[1])
  quantiles <- apply(draws, 1L, stats::quantile, probs = c(.5, .025, .975), names = FALSE)
  share <- size_prior_share(size)
  data.frame(
    species = as.character(fitModel$infos$speciesNames),
    median = quantiles[1L, ],
    lower = quantiles[2L, ],
    upper = quantiles[3L, ],
    prior_share = share,
    prior_dominated = share > threshold
  )
}

#' Fit counts of individuals: the countModel argument
#'
#' The `countModel` argument of [runOccJSDM()] fits a negative binomial joint
#' species distribution model to counts of individuals. This page describes
#' what the list holds, the two models it fits, and what changes in the data
#' and the output.
#'
#' `countModel` is a list. It is `NULL` by default, and a count model is fitted
#' only when you supply it; it is never chosen from the data. Its entries are:
#' \describe{
#'   \item{`occupancy`}{`TRUE` or `FALSE`, with no default. `FALSE` fits the
#'   plain count JSDM. `TRUE` fits the shared-predictor model, described below.}
#'   \item{`family`}{The count distribution. `"negbin"` (the default) is the
#'   only value.}
#'   \item{`offset`}{The name of a column of `data$info` that holds the effort
#'   of each sample, such as hours of survey, on the natural scale. The effort
#'   must be finite and positive, and the model uses its log as an offset. The
#'   default is an effort of 1 for every sample.}
#'   \item{`zeros`}{Only with `occupancy = TRUE`: `"mixed"` (the default) or
#'   `"absence"`, how zeros are read; see below.}
#' }
#'
#' @section The plain count JSDM (`occupancy = FALSE`):
#' The covariates in `occCovariates` act on the log of the expected count per
#' unit of effort, despite the name of that argument. The intercepts are the
#' log expected counts per unit of effort, and each species has its own
#' negative binomial size, with a half-normal prior on `1 / sqrt(size)` whose
#' standard deviation is `listPriors$size_prior_sd` (default 0.5; an error
#' without `countModel`).
#'
#' `listPriors$size_prior = "community"`, in either count model, replaces
#' that fixed prior: each species' log size is Normal with mean `m` and
#' standard deviation `s`, where `m` has a Normal prior with mean 2 and
#' standard deviation 2 and `s^2` an inverse-gamma prior with shape 2 and
#' scale 1, so that the sizes of rare species are drawn towards the
#' community's. The draws of `m` and `s` are stored as `size_mean_output` and
#' `size_sd_output` (iterations by chains) in `results_output$jsdm_output`,
#' `infos$count$size_prior` is `"community"`, and [returnSizeSummary()] and
#' the message at the end of the fit, which compare each size with the fixed
#' prior, do not apply. In the plain count JSDM the default is `"fixed"`.
#'
#' In the shared-predictor model the default is `"auto"`: the fixed prior
#' when the median number of samples per site is 1, and the community prior
#' otherwise, with a message at the start of the fit that says which was
#' chosen. Set `listPriors$size_prior` to `"fixed"` or `"community"` to choose
#' it yourself; giving `size_prior_sd` alone also selects the fixed prior. In
#' the measurements of `dev/count-model/stage3-report.md`, at one sample per
#' site the community prior recovered the sizes of rare species but raised
#' each species' estimated number of occupied sites by about 4 to 5 (and by 11
#' on data that broke the model's assumptions); with two or more samples per
#' site it cost under one site and still recovered the sizes.
#'
#' @section The shared-predictor model (`occupancy = TRUE`):
#' Each site and species has a latent occupancy state, and one JSDM predictor
#' `eta` (intercept, covariates, latent factors and the spatial field, as in an
#' occupancy fit) does two jobs. It is the logit of the occupancy probability,
#' `psi = plogis(eta)`, and, through two parameters per species, `tau_0` and
#' `tau`, it gives the log of the expected count per unit of effort where the
#' species is present, `tau_0 + tau * eta`. A count at an unoccupied site is 0;
#' a count at an occupied site is negative binomial with mean
#' `effort * exp(tau_0 + tau * eta)` and the species' size. The covariates in
#' `occCovariates` therefore act on occupancy, on the log-odds scale, and the
#' model assumes that occupancy and abundance rise together: `tau` is positive.
#' `tau_0` is the log expected count per unit of effort where occupancy is
#' 0.5, and `tau` is how much the log expected count rises per unit of the
#' logit of occupancy.
#'
#' By default (`zeros = "mixed"`) a count at an occupied site can be zero: the
#' count part is not truncated, so a zero is either an absence or a zero of
#' the count distribution, and a zero from a long sample is stronger evidence
#' of absence than a zero from a short one. With one sample per site the split
#' of the zeros between absence and the count distribution rests on the shape
#' of the count distribution, which the size sets; replicate samples per site
#' are what separates them.
#'
#' With `zeros = "absence"` a site and species is absent when every observed
#' count there is zero, and present otherwise, and the counts of a present
#' site follow the negative binomial conditioned on at least one being
#' positive (a hurdle model applied at the site). With one sample per site
#' every zero is an absence. The size then no longer decides whether a zero is
#' an absence, but the occupancy probability becomes the probability of
#' counting the species at least once at a site sampled as the data were: it
#' depends on effort, missed species are not estimated, and effort that
#' varies between sites belongs among the occupancy covariates. The default is
#' `"mixed"` until the stage 3 measurements have compared the two settings.
#'
#' The priors are: the intercepts and coefficients as in an occupancy fit
#' (the community intercept prior is the default with more than one species);
#' `tau_0` Normal with mean 0 and standard deviation `listPriors$count_tau0_sd`
#' (default 2); `tau` half-normal with standard deviation
#' `listPriors$count_tau_sd` (default 1); the size as in the plain count JSDM.
#' Three settings of `MCMCparams` control extra moves: `count_interweave`
#' (default `TRUE`) runs one interweaving step per species and iteration,
#' which rescales `tau` against the species' coefficients and mixes the
#' scale of the predictor far better when there is one sample per site; and
#' `count_shift` (`"none"`, `"compensated"` or `"both"`; default
#' `"compensated"` under the community intercept prior, `"none"` otherwise)
#' adds moves that shift every intercept and the community mean together, the
#' compensated one with `tau_0` moved so that the expected counts where
#' present do not change; and `count_centre` (default `TRUE`) runs one move
#' per species and iteration that raises the species' intercept by `d` and
#' lowers its `tau_0` by `tau * d`, leaving its expected counts where present
#' unchanged. The counts alone cannot separate the intercept from `tau_0`
#' when a species' predictor is far from zero at every site, as it is for a
#' common species, and this move travels along that ridge; it made `tau_0` and
#' `tau` of the commonest species converge in the stage 3 measurements. These
#' entries are an error in any other fit.
#'
#' A count model cannot be fitted with the grouped coefficient prior yet
#' (`embeddingVars` or `b_prior = "grouped"`); that is an error.
#'
#' @section Data:
#' Use either model for counts of individuals: animals seen, plants counted,
#' specimens caught. Do not use them for sequence read counts, which are not
#' counts of organisms.
#'
#' Without `countModel`, counts with repeated rows per site are fitted as an
#' occupancy or two-stage model and cut to detections at `threshold`, with no
#' warning. With `countModel`, repeated rows per site are replicate samples,
#' every row is its own sample and `threshold` is not applied. The response
#' `data$OTU` must hold whole numbers of at least 0. `collCovariates` are not
#' accepted and give an error.
#'
#' A missing count (`NA`) is allowed and is left out of the likelihood. Every
#' species needs at least one count that is not missing.
#'
#' @section Output:
#' A count fit stores `size_output` (species by iterations by chains) and
#' `zeros_output` (the zero counts of replicate data) in
#' `results_output$jsdm_output`, and `infos$count`, a list of `family`, `occupancy`,
#' `offset` (the column name, or `NULL`), `y` (the counts, rows sorted by
#' site), `site_index` (each row's site), `log_effort` (the log effort of each
#' row), `size_prior_sd`, `observed_zeros` (each species' zero counts, missing
#' counts left out), `size_step` (the size move's step) and `size_acceptance`
#' (its acceptance rate, species by chains). A count fit is always sorted by
#' `Site`, with any number of rows per site, so per-site results follow
#' `infos$siteNames`. Read the size draws with
#' `returnPosteriorDraws(fit, "size")`, summarise them with
#' [returnSizeSummary()], which flags the species whose size is set mostly by
#' its prior (a count fit says how many at the end of the run), compare the
#' zero counts with [returnZeroCheck()], and score the fit with
#' [computeSiteWAIC()], which accepts non-spatial count fits.
#'
#' A plain count fit has no `psi_output`. [returnCovariateEffect()],
#' [plotCovariateEffect()] and [predictNewSites()] give the expected count per
#' unit of effort, and the functions that return occupancy probabilities,
#' such as [returnOccupancyRates()] and [computeConditionalOccupancyProbs()],
#' stop with an error.
#'
#' A shared-predictor fit also stores `count_tau0_output` and
#' `count_tau_output` (species by iterations by chains) in
#' `results_output$jsdm_output`; `z_output` and `psi_output` as an occupancy
#' fit stores them (posterior means, or draws with
#' `summarisedLatentPresences = FALSE`); and `count_present_output`, the
#' expected count where present per unit of effort, `exp(tau_0 + tau * eta)`,
#' in the same form as `psi_output`. Its replicate zeros draw a fresh
#' occupancy state, and its stored WAIC has one term per site and species with
#' the occupancy state summed out. `infos$count` adds `tau0_sd`, `tau_sd`,
#' `moves` (the two settings above), `zeros`, `interweave` (whether the step
#' ran and, when it did, each species' final step and acceptance rate, species
#' by chains) and `shift` (the mode and, for each move that ran, each chain's
#' final proposal standard deviation and acceptance rates). Read `tau_0` and
#' `tau` with `returnPosteriorDraws(fit, "count_tau0")` and
#' `returnPosteriorDraws(fit, "count_tau")`; [returnConvergenceDiagnostics()]
#' reports both. The occupancy functions, such as [returnOccupancyRates()] and
#' [computeConditionalOccupancyProbs()], work as for an occupancy fit, and
#' [returnCovariateEffect()] is on the scale of the occupancy probability.
#' [predictNewSites()] takes `quantity`: `"occupancy"` (the default),
#' `"count_present"`, `"count"` (with absences included) or `"detection"`
#' (the probability of counting at least one individual at a given `effort`).
#' The variation partitioning is on the standard deviation across sites of
#' the expected count with absences included, `psi * exp(tau * eta)`.
#'
#' @name countModel
#' @seealso [runOccJSDM()], [simulateOccJSDMData()] (with `model = "counts"`),
#'   [returnZeroCheck()], [returnSizeSummary()]
#' @md
NULL
