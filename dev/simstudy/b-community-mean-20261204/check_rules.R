# Checks the pass rule in rules.R on made-up records. No fits.
#
# Each threshold of the spec is pinned on both sides: the value that should
# pass and the nearest value that should fail.
#
# Usage: Rscript --vanilla check_rules.R

script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
source(file.path(dirname(normalizePath(script)), "rules.R"))

TRUTH <- c(0.5, 0)
NITER <- 100L
NCHAIN <- 2L

# A fixed set of 200 offsets, exactly antisymmetric, so that their mean is
# zero to rounding and their 2.5% and 97.5% quantiles are about -1.96 and 1.96.
U <- stats::qnorm(stats::ppoints(NITER * NCHAIN))
U <- (U - rev(U)) / 2

# One made-up record.
#   est:   the point estimate of each community average
#   wide:  TRUE gives an interval of about est +- 1.96, FALSE one of about
#          est +- 0.0002 (so it misses a truth 0.01 away)
#   const: TRUE makes every draw exactly est (for the exact 0.45 boundary)
#   draws: a list of covariate draws (niter x nchain) that replace the above
#   uncovered: how many rows of `species` miss their truth (of 60)
rec <- function(replicate, arm = "mean", est = TRUTH, wide = c(TRUE, TRUE),
                const = FALSE, draws = list(), rhat = c(1.01, 1.01),
                error = NULL, uncovered = 0L) {
  avg <- array(NA_real_, c(2L, NITER, NCHAIN))
  for (k in 1:2) {
    v <- if (const) rep(est[k], NITER * NCHAIN) else
      est[k] + (if (wide[k]) 1 else 1e-4) * U
    avg[k, , ] <- if (length(draws) >= k && !is.null(draws[[k]])) draws[[k]] else v
  }
  species <- data.frame(covariate = rep(1:2, each = 30L), species = rep(1:30, 2L),
                        truth = 0, post_mean = 0, lower = -1, upper = 1)
  if (uncovered > 0L) species$lower[seq_len(uncovered)] <- 0.5
  list(model = "occupancy", arm = arm, replicate = replicate, seed = 1L,
       data_md5 = "x", commit = "c", mcmc = list(), wall_seconds = 1,
       peak_kb = 1, error = error, avg_draws = avg, species = species,
       rhat_avg = rhat, rhat_species_max = 1.01,
       rhat_constant = if (arm == "mean") c(1.01, 1.01) else c(NA, NA),
       constant = NULL, psi_mae = 0.1)
}

# Fifty good replicates in each arm, then edits.
good <- function(arm, n = 50L, ...) lapply(seq_len(n), function(r) rec(r, arm, ...))
mean0 <- good("mean")
plain0 <- good("plain")
set <- function(recs, r, ...) {
  recs[[r]] <- rec(r, recs[[r]]$arm, ...)
  recs
}

# --- Mixing --------------------------------------------------------------
# 45 of 50 with both R-hats under 1.1 passes, 44 fails. Exactly 1.1, or NA,
# does not count; nor does a fit with an error.
m <- mean0
for (r in 1:5) m <- set(m, r, rhat = c(1.01, 1.2))
stopifnot(bcm_mixing(m, plain0)$count == 45, bcm_mixing(m, plain0)$pass)
m6 <- set(m, 6, rhat = c(1.1, 1.01))
stopifnot(bcm_mixing(m6, plain0)$count == 44, !bcm_mixing(m6, plain0)$pass)
m6 <- set(m, 6, rhat = c(1.01, NA))
stopifnot(bcm_mixing(m6, plain0)$count == 44, !bcm_mixing(m6, plain0)$pass)
m6 <- set(m, 6, error = "boom")
stopifnot(bcm_mixing(m6, plain0)$count == 44, !bcm_mixing(m6, plain0)$pass)
m6 <- set(m, 6, rhat = c(1.0999999, 1.01))
stopifnot(bcm_mixing(m6, plain0)$count == 45, bcm_mixing(m6, plain0)$pass)
# A replicate missing from the mean arm counts as not passing.
stopifnot(bcm_mixing(m[-6], plain0)$count == 44, !bcm_mixing(m[-6], plain0)$pass)

# --- An average: mean error ------------------------------------------------
# 0.049 in size passes, 0.051 fails, on either side of the truth and for both
# covariates.
for (k in 1:2) for (sgn in c(1, -1)) {
  e <- TRUTH; e[k] <- TRUTH[k] + sgn * 0.049
  a <- bcm_average(good("mean", est = e), plain0, k, TRUTH[k])
  stopifnot(abs(a$mean_error - sgn * 0.049) < 1e-12, a$mean_error_pass, a$pass)
  e[k] <- TRUTH[k] + sgn * 0.051
  a <- bcm_average(good("mean", est = e), plain0, k, TRUTH[k])
  stopifnot(!a$mean_error_pass, a$coverage_pass, !a$pass)
}
# The point estimate is the mean over all sweeps and both chains.
d <- matrix(c(rep(0.4, NITER), rep(0.698, NITER)), NITER, NCHAIN)
a <- bcm_average(lapply(1:50, function(r) rec(r, draws = list(d, NULL))), plain0, 1, 0.5)
stopifnot(abs(a$mean_error - 0.049) < 1e-12, a$mean_error_pass)

# The mean error uses only replicates where both arms finished: two mean-arm
# fits far off, whose plain twins failed, are left out.
m <- mean0
for (r in 1:2) m <- set(m, r, est = c(10, 10))
p <- plain0
for (r in 1:2) p <- set(p, r, error = "boom")
a <- bcm_average(m, p, 1, 0.5)
stopifnot(a$both == 48, abs(a$mean_error) < 1e-12, a$mean_error_pass)
# A missing plain record is treated the same as an errored one.
a <- bcm_average(m, plain0[-(1:2)], 1, 0.5)
stopifnot(a$both == 48, a$mean_error_pass)

# --- An average: coverage --------------------------------------------------
# 44 of 50 covering passes, 43 fails; a missed interval sits 0.01 off.
miss <- function(recs, rs, k) {
  for (r in rs) {
    e <- TRUTH; e[k] <- TRUTH[k] + 0.01
    w <- c(TRUE, TRUE); w[k] <- FALSE
    recs <- set(recs, r, est = e, wide = w)
  }
  recs
}
for (k in 1:2) {
  a <- bcm_average(miss(mean0, 1:6, k), plain0, k, TRUTH[k])
  stopifnot(a$covered == 44, a$coverage_pass, a$mean_error_pass, a$pass)
  a <- bcm_average(miss(mean0, 1:7, k), plain0, k, TRUTH[k])
  stopifnot(a$covered == 43, !a$coverage_pass, !a$pass)
}
# An errored fit counts as not covering, even with draws that would cover.
m <- set(miss(mean0, 1:6, 1), 7, error = "boom")
a <- bcm_average(m, plain0, 1, 0.5)
stopifnot(a$covered == 43, !a$coverage_pass)

# The interval is the 2.5% and 97.5% quantiles of the draws pooled over
# chains. Covariate 2 (truth 0): the bulk of the draws sit at 0.01, a few at
# -1. Four low draws, all in chain 1, are 2% of the pooled draws: not covered
# (chain 1 alone, or a 99% interval, would cover). Five low draws, all in
# chain 2, are 2.5%: covered (chain 1 alone, or a 90% interval, would not).
low <- function(nlow, chain) {
  x <- matrix(0.01 + 1e-4 * U, NITER, NCHAIN)
  x[seq_len(nlow), chain] <- -1
  x
}
m <- miss(mean0, 1:7, 2)
m <- set(m, 6, draws = list(NULL, low(4L, 1L)))
m <- set(m, 7, draws = list(NULL, low(5L, 2L)))
a <- bcm_average(m, plain0, 2, 0)
stopifnot(a$covered == 44, a$coverage_pass)

# --- No harm ---------------------------------------------------------------
# Pooled coverage exactly 0.02 below the plain arm passes, 0.021 below fails.
# 50 replicates x 60 rows = 3000 rows: plain 2850 covered (0.95), mean 2790
# (0.93) passes and 2787 (0.929) fails.
spread <- function(arm, n_uncovered) {
  per <- rep(n_uncovered %/% 50L, 50L)
  extra <- n_uncovered %% 50L
  if (extra > 0L) per[seq_len(extra)] <- per[seq_len(extra)] + 1L
  lapply(1:50, function(r) rec(r, arm, uncovered = per[r]))
}
p <- spread("plain", 150L)
h <- bcm_no_harm(spread("mean", 210L), p)
stopifnot(abs(h$plain_share - 0.95) < 1e-12, abs(h$mean_share - 0.93) < 1e-12, h$pass)
h <- bcm_no_harm(spread("mean", 213L), p)
stopifnot(abs(h$mean_share - 0.929) < 1e-12, !h$pass)
# Only replicates where both arms finished count: a mean-arm fit that misses
# every species, whose plain twin failed, is left out.
# (Over replicates 1 to 49 the shares are 0.940 and 0.950; with replicate 50
# counted the mean arm's falls to 0.921.)
m <- spread("mean", 180L)
m[[50]] <- rec(50, "mean", uncovered = 60L)
p50 <- set(p, 50, error = "boom")
h <- bcm_no_harm(m, p50)
stopifnot(h$rows == 49 * 60, h$pass)
h <- bcm_no_harm(m, p)
stopifnot(!h$pass)

# --- Validity --------------------------------------------------------------
# Two replicates with an error in either arm are judged, three are not.
m2 <- set(mean0, 1, error = "boom")
p2 <- set(plain0, 2, error = "boom")
stopifnot(bcm_valid(m2, p2)$errored == 2, bcm_valid(m2, p2)$pass)
v <- bcm_verdict("occupancy", m2, p2)
stopifnot(v$verdict == "passes")
p3 <- set(p2, 3, error = "boom")
stopifnot(bcm_valid(m2, p3)$errored == 3, !bcm_valid(m2, p3)$pass)
stopifnot(bcm_verdict("occupancy", m2, p3)$verdict == "not valid as run")
stopifnot(bcm_verdict("binary", m2, p3)$verdict == "not valid as run")
# Errors in both arms of one replicate count once.
p1 <- set(plain0, 1, error = "boom")
stopifnot(bcm_valid(m2, set(p1, 2, error = "boom"))$errored == 2)
# A replicate present in only one arm counts as errored.
stopifnot(bcm_valid(mean0[-(1:3)], plain0)$errored == 3,
          bcm_verdict("two_stage", mean0[-(1:3)], plain0)$verdict == "not valid as run")

# --- The replicates judged --------------------------------------------------
# The rule judges a fixed set of replicates, 1 to 50 unless told otherwise. A
# replicate of the set missing from an arm counts as an errored fit there.
# 40 perfect replicates judged against 1 to 50 are not valid as run.
v <- bcm_verdict("occupancy", mean0[1:40], plain0[1:40])
stopifnot(v$verdict == "not valid as run", v$parts$valid$errored == 10,
          v$parts$valid$replicates == 50, v$parts$mixing$count == 40)
stopifnot(bcm_verdict("binary", mean0[1:40], plain0[1:40])$verdict == "not valid as run")
# Judged against 1 to 40 the same records are valid, with nothing errored;
# the counts 45 and 44 stay as they are, so they fail.
v <- bcm_verdict("occupancy", mean0[1:40], plain0[1:40], reps = 1:40)
stopifnot(v$parts$valid$errored == 0, v$verdict == "fails",
          identical(v$failing, c("mixing", "gain", "honest at zero")))
# Three replicates missing from both arms: not valid as run.
stopifnot(bcm_verdict("two_stage", mean0[1:47], plain0[1:47])$verdict == "not valid as run")
# Two missing are judged, and count as not passing in the 45 and the 44:
# with 4 unmixed fits the mixing count is 44, with 5 missed intervals the
# coverage count is 43.
m <- mean0[1:48]
for (r in 1:4) m <- set(m, r, rhat = c(1.2, 1.01))
v <- bcm_verdict("occupancy", m, plain0[1:48])
stopifnot(v$parts$valid$errored == 2, v$parts$valid$pass, v$parts$mixing$count == 44,
          v$verdict == "fails", identical(v$failing, "mixing"))
a <- bcm_average(miss(mean0[1:48], 1:5, 1), plain0[1:48], 1, 0.5)
stopifnot(a$replicates == 50, a$covered == 43, !a$coverage_pass)
# A record outside the set is refused: 55 replicates with 9 unmixed would
# otherwise give 46 of 55.
m55 <- good("mean", n = 55L)
for (r in 1:9) m55 <- set(m55, r, rhat = c(1.2, 1.01))
refused <- function(expr) inherits(tryCatch(expr, error = function(e) e), "error")
stopifnot(refused(bcm_verdict("occupancy", m55, good("plain", n = 55L))),
          refused(bcm_mixing(m55, plain0)),
          refused(bcm_valid(mean0, good("plain", n = 51L))))
# Judged against 1 to 55 the same records are counted, 46 of 55.
stopifnot(bcm_mixing(m55, good("plain", n = 55L), reps = 1:55)$count == 46)
# The verdict hands the set to every part (a part left at 1 to 50 would
# refuse these records).
stopifnot(bcm_verdict("occupancy", good("mean", n = 55L), good("plain", n = 55L), reps = 1:55)$verdict == "passes",
          bcm_verdict("binary", good("mean", n = 55L), good("plain", n = 55L, est = c(0.4, 0)),
                      reps = 1:55)$verdict == "control holds and shortfall shown")

# --- Stage 1 (binary) ------------------------------------------------------
# The shortfall is shown when the plain arm's mean estimate for covariate 1 is
# 0.449, and not at 0.45.
p449 <- good("plain", est = c(0.449, 0), const = TRUE)
p450 <- good("plain", est = c(0.45, 0), const = TRUE)
s <- bcm_shortfall(mean0, p449)
stopifnot(abs(s$plain_estimate - 0.449) < 1e-12, s$pass)
s <- bcm_shortfall(mean0, p450)
stopifnot(s$plain_estimate == 0.45, !s$pass)
stopifnot(bcm_verdict("binary", mean0, p449)$verdict == "control holds and shortfall shown",
          bcm_verdict("binary", mean0, p450)$verdict == "no shortfall to fix in this design")
# The control holds only when mixing, gain and honest at zero all pass in the
# mean arm; no harm is not part of it.
m <- mean0
for (r in 1:6) m <- set(m, r, rhat = c(1.2, 1.01))
v <- bcm_verdict("binary", m, p449)
stopifnot(v$verdict == "the test is not valid as run", identical(v$failing, "mixing"))
v <- bcm_verdict("binary", good("mean", est = c(0.56, 0)), p449)
stopifnot(v$verdict == "the test is not valid as run", identical(v$failing, "gain"))
v <- bcm_verdict("binary", good("mean", est = c(0.5, 0.06)), p449)
stopifnot(v$verdict == "the test is not valid as run", identical(v$failing, "honest at zero"))
v <- bcm_verdict("binary", spread("mean", 600L), p449)
stopifnot(v$verdict == "control holds and shortfall shown")
# A control that fails comes before a missing shortfall.
v <- bcm_verdict("binary", m, p450)
stopifnot(v$verdict == "the test is not valid as run")

# --- Stage 2 ---------------------------------------------------------------
# "passes" needs all four parts; any failing part gives "fails", named.
v <- bcm_verdict("occupancy", mean0, plain0)
stopifnot(v$verdict == "passes", length(v$failing) == 0L, !v$untrusted)
v <- bcm_verdict("two_stage", m, plain0)
stopifnot(v$verdict == "fails", identical(v$failing, "mixing"), v$untrusted)
v <- bcm_verdict("occupancy", good("mean", est = c(0.56, 0)), plain0)
stopifnot(v$verdict == "fails", identical(v$failing, "gain"), !v$untrusted)
v <- bcm_verdict("occupancy", good("mean", est = c(0.5, 0.06)), plain0)
stopifnot(v$verdict == "fails", identical(v$failing, "honest at zero"))
v <- bcm_verdict("occupancy", spread("mean", 600L), plain0)
stopifnot(v$verdict == "fails", identical(v$failing, "no harm"))
# Every failing part is named, in the rule's order.
m <- spread("mean", 600L)
for (r in 1:6) m[[r]] <- rec(r, "mean", est = c(0.56, 0), rhat = c(1.2, 1.01), uncovered = 12L)
v <- bcm_verdict("two_stage", m, plain0)
stopifnot(v$verdict == "fails", identical(v$failing, c("mixing", "no harm")), v$untrusted)
m <- lapply(1:50, function(r) rec(r, "mean", est = c(0.56, 0.06), rhat = c(1.2, 1.2), uncovered = 12L))
v <- bcm_verdict("two_stage", m, plain0)
stopifnot(identical(v$failing, c("mixing", "gain", "honest at zero", "no harm")))
# Each part's numbers travel with the verdict.
stopifnot(all(c("valid", "mixing", "gain", "zero", "no_harm") %in% names(v$parts)))

cat("rules ok\n")
