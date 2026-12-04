# The pass rule of the community-mean test, as pure functions of records.
#
# Every function takes two lists of records of one model type, `mean` (the
# arm with b_mean = "community") and `plain` (the default prior), and returns
# a list with its numbers and `pass`. Each also takes `reps`, the replicate
# numbers judged (1 to 50 in the study): a replicate of the set missing from
# an arm counts as an errored fit there, and a record outside the set is an
# error. The spec is
# dev/superpowers/specs/2026-12-04-b-community-mean-test-design.md, sections
# "The pass rule" and "The verdict"; the thresholds below are fixed there.
#
# A record is what run_fits.R saves for one fit. The rule reads only
# `replicate`, `error`, `avg_draws` (covariate x kept sweep x chain),
# `rhat_avg` and `species`.

BCM_TRUTH <- c(0.5, 0)        # covariate 1, covariate 2
BCM_MIXING_MIN <- 45L         # fits with both R-hats under BCM_RHAT_MAX
BCM_RHAT_MAX <- 1.1
BCM_ERROR_MAX <- 0.05         # size of the mean error, strictly under
BCM_COVER_MIN <- 44L          # intervals covering the truth
BCM_HARM_MAX <- 0.02          # pooled coverage at most this far below plain
BCM_ERRORED_MAX <- 2L         # replicates with an errored fit, at most
BCM_SHORTFALL_BELOW <- 0.45   # plain estimate of covariate 1 under this

# --- Helpers ---------------------------------------------------------------

# The records of one arm, named by replicate number.
bcm_by_replicate <- function(recs) {
  reps <- vapply(recs, function(r) as.integer(r$replicate), integer(1))
  if (anyDuplicated(reps)) stop("two records of one arm share a replicate number")
  stats::setNames(recs, as.character(reps))
}

BCM_REPS <- 1:50             # the replicates judged in the study

# Stops if any record lies outside the replicates judged.
bcm_check_reps <- function(mean, plain, reps) {
  have <- c(vapply(mean, function(r) as.integer(r$replicate), integer(1)),
            vapply(plain, function(r) as.integer(r$replicate), integer(1)))
  out <- sort(unique(have[!have %in% reps]))
  if (length(out))
    stop("records outside the replicates judged: ", paste(out, collapse = ", "))
  invisible(NULL)
}

# A record that exists and has no error. A missing record is NULL.
bcm_ok <- function(rec) !is.null(rec) && is.null(rec$error)

# Pairs of records, one per replicate judged, with NULL where an arm lacks it.
bcm_pairs <- function(mean, plain, reps) {
  bcm_check_reps(mean, plain, reps)
  m <- bcm_by_replicate(mean)
  p <- bcm_by_replicate(plain)
  lapply(as.integer(reps), function(r) {
    key <- as.character(r)
    list(replicate = r, mean = m[[key]], plain = p[[key]])
  })
}

# The point estimate of a community average: the mean over every kept sweep
# and chain.
bcm_estimate <- function(rec, covariate) mean(rec$avg_draws[covariate, , ])

# Its 95% interval: the 2.5% and 97.5% quantiles of the draws pooled over
# chains.
bcm_interval <- function(rec, covariate) {
  stats::quantile(as.vector(rec$avg_draws[covariate, , ]), c(0.025, 0.975),
                  names = FALSE)
}

bcm_covers <- function(rec, covariate, truth) {
  ci <- bcm_interval(rec, covariate)
  ci[1] <= truth && truth <= ci[2]
}

# --- The parts -------------------------------------------------------------

# Validity: how many replicates have an errored or missing fit in either arm.
bcm_valid <- function(mean, plain, reps = BCM_REPS) {
  pairs <- bcm_pairs(mean, plain, reps)
  bad <- vapply(pairs, function(x) !bcm_ok(x$mean) || !bcm_ok(x$plain), logical(1))
  reps <- vapply(pairs, function(x) x$replicate, integer(1))
  list(replicates = length(pairs), errored = sum(bad),
       errored_replicates = reps[bad], max_errored = BCM_ERRORED_MAX,
       pass = sum(bad) <= BCM_ERRORED_MAX)
}

# Mixing: mean-arm fits with no error whose two community averages both have
# a finite R-hat strictly under 1.1.
bcm_mixing <- function(mean, plain, reps = BCM_REPS) {
  pairs <- bcm_pairs(mean, plain, reps)
  mixed <- vapply(pairs, function(x) {
    rec <- x$mean
    bcm_ok(rec) && length(rec$rhat_avg) == 2L &&
      all(is.finite(rec$rhat_avg)) && all(rec$rhat_avg < BCM_RHAT_MAX)
  }, logical(1))
  list(replicates = length(pairs), count = sum(mixed), min_count = BCM_MIXING_MIN,
       pass = sum(mixed) >= BCM_MIXING_MIN)
}

# One community average (gain for covariate 1, honest at zero for covariate
# 2). The mean error is over replicates where both arms finished; the
# coverage count is over all replicates judged, an errored or missing fit
# counting as not covering. The plain arm's numbers are given beside them, and
# the per-replicate errors of both arms for the paired scatter.
bcm_average <- function(mean, plain, covariate, truth, reps = BCM_REPS) {
  pairs <- bcm_pairs(mean, plain, reps)
  both <- Filter(function(x) bcm_ok(x$mean) && bcm_ok(x$plain), pairs)
  est_mean <- vapply(both, function(x) bcm_estimate(x$mean, covariate), numeric(1))
  est_plain <- vapply(both, function(x) bcm_estimate(x$plain, covariate), numeric(1))
  covered <- function(arm) sum(vapply(pairs, function(x) {
    rec <- x[[arm]]
    bcm_ok(rec) && bcm_covers(rec, covariate, truth)
  }, logical(1)))
  mean_error <- if (length(both)) mean(est_mean - truth) else NA_real_
  error_pass <- isTRUE(abs(mean_error) < BCM_ERROR_MAX)
  n_cov <- covered("mean")
  coverage_pass <- n_cov >= BCM_COVER_MIN
  list(covariate = covariate, truth = truth, replicates = length(pairs),
       both = length(both),
       mean_estimate = if (length(both)) mean(est_mean) else NA_real_,
       mean_error = mean_error, max_error = BCM_ERROR_MAX,
       mean_error_pass = error_pass,
       covered = n_cov, min_covered = BCM_COVER_MIN, coverage_pass = coverage_pass,
       plain_estimate = if (length(both)) mean(est_plain) else NA_real_,
       plain_error = if (length(both)) mean(est_plain - truth) else NA_real_,
       plain_covered = covered("plain"),
       paired = data.frame(
         replicate = vapply(both, function(x) x$replicate, integer(1)),
         mean_error = est_mean - truth, plain_error = est_plain - truth),
       pass = error_pass && coverage_pass)
}

# No harm: the share of single-species intervals covering the truth, pooled
# over species, covariates and the replicates where both arms finished. The
# mean arm passes if its share is no more than 0.02 below the plain arm's.
bcm_no_harm <- function(mean, plain, reps = BCM_REPS) {
  pairs <- bcm_pairs(mean, plain, reps)
  both <- Filter(function(x) bcm_ok(x$mean) && bcm_ok(x$plain), pairs)
  share <- function(arm) {
    sp <- do.call(rbind, lapply(both, function(x) x[[arm]]$species))
    if (is.null(sp) || !nrow(sp)) return(list(rows = 0L, share = NA_real_))
    list(rows = nrow(sp), share = mean(sp$lower <= sp$truth & sp$truth <= sp$upper))
  }
  m <- share("mean")
  p <- share("plain")
  # The tolerance lets a share exactly 0.02 below pass despite rounding.
  pass <- isTRUE(m$share >= p$share - BCM_HARM_MAX - 1e-9)
  list(both = length(both), rows = m$rows, mean_share = m$share,
       plain_share = p$share, difference = m$share - p$share,
       max_drop = BCM_HARM_MAX, pass = pass)
}

# The stage 1 shortfall: the plain arm's mean estimate for covariate 1, over
# replicates where both arms finished. Shown if strictly under 0.45.
bcm_shortfall <- function(mean, plain, reps = BCM_REPS) {
  a <- bcm_average(mean, plain, 1L, BCM_TRUTH[1], reps)
  list(plain_estimate = a$plain_estimate, below = BCM_SHORTFALL_BELOW,
       pass = isTRUE(a$plain_estimate < BCM_SHORTFALL_BELOW))
}

# --- The verdict -----------------------------------------------------------

# For "binary" the stage 1 reading, for "occupancy" and "two_stage" the stage
# 2 verdict. Returns the verdict string, the failing parts (in the rule's
# order), whether the other parts are not to be trusted (mixing failed), and
# each part's list.
bcm_verdict <- function(model, mean, plain, reps = BCM_REPS) {
  parts <- list(
    valid   = bcm_valid(mean, plain, reps),
    mixing  = bcm_mixing(mean, plain, reps),
    gain    = bcm_average(mean, plain, 1L, BCM_TRUTH[1], reps),
    zero    = bcm_average(mean, plain, 2L, BCM_TRUTH[2], reps),
    no_harm = bcm_no_harm(mean, plain, reps))
  names_of <- c(mixing = "mixing", gain = "gain", zero = "honest at zero",
                no_harm = "no harm")
  stage1 <- identical(model, "binary")
  if (stage1) parts$shortfall <- bcm_shortfall(mean, plain, reps)
  judged <- if (stage1) c("mixing", "gain", "zero") else names(names_of)
  failing <- unname(names_of[judged[!vapply(parts[judged], `[[`, logical(1), "pass")]])
  untrusted <- !parts$mixing$pass

  verdict <- if (!parts$valid$pass) {
    "not valid as run"
  } else if (stage1) {
    if (length(failing)) "the test is not valid as run"
    else if (!parts$shortfall$pass) "no shortfall to fix in this design"
    else "control holds and shortfall shown"
  } else {
    if (length(failing)) "fails" else "passes"
  }
  list(model = model, stage = if (stage1) 1L else 2L, verdict = verdict,
       failing = failing, untrusted = untrusted, parts = parts)
}
