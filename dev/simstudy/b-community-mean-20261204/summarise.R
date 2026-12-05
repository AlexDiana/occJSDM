# Reads the record files that run_fits.R wrote and prints the verdict of the
# community-mean test, each part's numbers, and what the spec reports without
# judging. Binary fits get the stage 1 reading, occupancy and two-stage fits
# the stage 2 verdict (rules.R).
#
# Usage: Rscript --vanilla summarise.R --dir DIR --stage 1|2 [--reps A:B]
# --reps is the set of replicates judged, 1:50 by default (the study). A
# replicate of the set missing from an arm counts as an errored fit there; a
# record outside the set stops the summary before anything is judged.
# Writes the printout to DIR/summary-stage<N>.txt and one row per fit to
# DIR/per-fit-stage<N>.csv.

args <- commandArgs(trailingOnly = TRUE)
arg <- function(name, default) {
  i <- match(paste0("--", name), args)
  if (is.na(i)) {
    if (missing(default)) stop("missing --", name)
    return(default)
  }
  args[i + 1L]
}
dir <- normalizePath(arg("dir"), mustWork = TRUE)
stage <- as.integer(arg("stage"))
if (!stage %in% 1:2) stop("--stage must be 1 or 2")
reps <- as.integer(strsplit(arg("reps", "1:50"), ":")[[1]])
if (length(reps) != 2L || anyNA(reps) || reps[1] > reps[2]) stop("--reps must be A:B")
reps <- seq(reps[1], reps[2])
script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
source(file.path(dirname(normalizePath(script)), "rules.R"))

# --- Read and check --------------------------------------------------------

# Only final record files; the temporary names end in .tmp.
pattern <- "^([a-z_]+)-(plain|mean)-r([0-9]+)\\.rds$"
files <- list.files(dir, pattern = pattern)
if (!length(files)) stop("no record files in ", dir)
recs <- lapply(file.path(dir, files), readRDS)
for (i in seq_along(files)) {
  m <- regmatches(files[i], regexec(pattern, files[i]))[[1]]
  r <- recs[[i]]
  if (!identical(r$model, m[2]) || !identical(r$arm, m[3]) || r$replicate != as.integer(m[4]))
    stop(files[i], " holds the record of ", r$model, "-", r$arm, "-", r$replicate)
}
model_of <- vapply(recs, `[[`, "", "model")
arm_of <- vapply(recs, `[[`, "", "arm")
rep_of <- vapply(recs, function(r) as.integer(r$replicate), integer(1))
models <- intersect(c("binary", "occupancy", "two_stage"), unique(model_of))
if (length(setdiff(unique(model_of), models))) stop("unknown model type in ", dir)

outside <- files[!rep_of %in% reps]
if (length(outside))
  stop("records outside the replicates judged (", min(reps), " to ", max(reps), "): ",
       paste(outside, collapse = ", "), "; give --reps to judge another set")

# Records written before the narrower truth was added carry no truth field;
# they are of the standard truth.
truth_of <- vapply(recs, function(r) r$truth %||% "standard", "")
if (length(unique(truth_of)) != 1L)
  stop("the records in ", dir, " differ in truth (", paste(sort(unique(truth_of)), collapse = ", "), ")")

for (mod in models) {
  rs <- recs[model_of == mod]
  if (length(unique(lapply(rs, `[[`, "commit"))) != 1L)
    stop("the records of ", mod, " differ in commit")
  if (length(unique(lapply(rs, `[[`, "mcmc"))) != 1L)
    stop("the records of ", mod, " differ in mcmc settings")
  for (r in unique(rep_of[model_of == mod])) {
    md5 <- vapply(recs[model_of == mod & rep_of == r], function(x) x$data_md5 %||% NA_character_, "")
    if (length(unique(md5)) > 1L)
      stop(sprintf("the two arms of %s replicate %d have different data_md5", mod, r))
  }
}

# --- Printing --------------------------------------------------------------

out <- character(0)
say <- function(fmt = "", ...) {
  line <- if (...length()) sprintf(fmt, ...) else fmt
  out <<- c(out, line)
  cat(line, "\n", sep = "")
}
yes <- function(pass) if (isTRUE(pass)) "passes" else "fails"
num <- function(x, d = 3) if (length(x) == 0L || is.na(x)) "NA" else formatC(x, format = "f", digits = d)
spread <- function(x, d = 3) {
  x <- x[is.finite(x)]
  if (!length(x)) return("none")
  sprintf("median %s, max %s (%d fits)", num(stats::median(x), d), num(max(x), d), length(x))
}
ok <- function(rs) Filter(bcm_ok, rs)

say("Community-mean test, stage %d summary", stage)
say("records:  %s", dir)
say("judged:   replicates %d to %d (%d)", min(reps), max(reps), length(reps))
say("written:  %s", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z"))

verdicts <- list()
for (mod in models) {
  rs <- recs[model_of == mod]
  mean_arm <- Filter(function(r) r$arm == "mean", rs)
  plain_arm <- Filter(function(r) r$arm == "plain", rs)
  v <- bcm_verdict(mod, mean_arm, plain_arm, reps)
  verdicts[[mod]] <- v
  p <- v$parts
  mc <- rs[[1]]$mcmc
  untrust <- if (v$untrusted) "  [not to be trusted: mixing fails]" else ""

  say()
  say("== %s (stage %d) ==", mod, v$stage)
  say("commit %s; truth %s; %d chains of %d + %d; %d mean-arm and %d plain-arm records",
      rs[[1]]$commit, truth_of[1], mc$nchain, mc$nburn, mc$niter, length(mean_arm), length(plain_arm))
  say("VERDICT: %s%s", v$verdict,
      if (length(v$failing)) paste0(" (failing: ", paste(v$failing, collapse = ", "), ")") else "")
  say()
  say("The pass rule (mean arm):")
  say("  valid:          %d of %d replicates with an errored or missing fit (at most %d): %s%s",
      p$valid$errored, p$valid$replicates, p$valid$max_errored, yes(p$valid$pass),
      if (p$valid$errored) paste0(" [replicates ", paste(p$valid$errored_replicates, collapse = ", "), "]") else "")
  say("  mixing:         %d of %d fits with both R-hats under %s (need %d): %s",
      p$mixing$count, p$mixing$replicates, BCM_RHAT_MAX, p$mixing$min_count, yes(p$mixing$pass))
  for (part in c("gain", "zero")) {
    a <- p[[part]]
    say("  %-15s covariate %d, truth %s: mean error %s over %d replicates (size under %s): %s; covered %d of %d (need %d): %s; part %s%s",
        paste0(if (part == "gain") "gain" else "honest at zero", ":"), a$covariate, num(a$truth, 1),
        num(a$mean_error), a$both, a$max_error, yes(a$mean_error_pass),
        a$covered, a$replicates, a$min_covered, yes(a$coverage_pass), yes(a$pass), untrust)
  }
  h <- p$no_harm
  say("  no harm:        pooled species coverage %s against plain %s, difference %s over %d rows (no more than %s below): %s%s",
      num(h$mean_share), num(h$plain_share), num(h$difference), h$rows, h$max_drop, yes(h$pass), untrust)
  if (v$stage == 1L)
    say("  shortfall:      plain arm's estimate of covariate 1 is %s (shown if under %s): %s",
        num(p$shortfall$plain_estimate), p$shortfall$below,
        if (p$shortfall$pass) "shown" else "not shown")
  if (v$stage == 1L)
    say("  (no harm is reported in stage 1 but is not part of the control)")

  say()
  say("Reported, not judged:")
  pm <- bcm_mixing(plain_arm, mean_arm, reps)
  say("  plain arm mixing: %d of %d fits with both R-hats under %s", pm$count, pm$replicates, BCM_RHAT_MAX)
  for (part in c("gain", "zero")) {
    a <- p[[part]]
    say("  covariate %d (truth %s): estimate mean arm %s, plain %s; mean error mean arm %s, plain %s; covered mean arm %d, plain %d of %d",
        a$covariate, num(a$truth, 1), num(a$mean_estimate), num(a$plain_estimate),
        num(a$mean_error), num(a$plain_error), a$covered, a$plain_covered, a$replicates)
  }
  say("  pooled species coverage: mean arm %s, plain %s", num(h$mean_share), num(h$plain_share))
  pr <- p$zero$paired
  if (nrow(pr) >= 2L) {
    sd_m <- stats::sd(pr$mean_error)
    sd_p <- stats::sd(pr$plain_error)
    say("  error at covariate 2, paired by replicate (%d pairs): sd mean arm %s, plain %s (ratio %s); root mean square mean arm %s, plain %s; correlation %s; mean arm further from 0 in %d",
        nrow(pr), num(sd_m), num(sd_p), num(sd_m / sd_p, 2),
        num(sqrt(mean(pr$mean_error^2))), num(sqrt(mean(pr$plain_error^2))),
        num(stats::cor(pr$mean_error, pr$plain_error), 2),
        sum(abs(pr$mean_error) > abs(pr$plain_error)))
    say("    (each pair is in per-fit-stage%d.csv: est_2 of the two arms of a replicate)", stage)
  } else {
    say("  error at covariate 2, paired by replicate: fewer than 2 pairs")
  }
  okm <- ok(mean_arm)
  okp <- ok(plain_arm)
  for (k in 1:2) {
    rc <- vapply(okm, function(r) r$rhat_constant[k], numeric(1))
    say("  R-hat of the constant, covariate %d (mean arm): %s; %d under %s",
        k, spread(rc), sum(rc < BCM_RHAT_MAX, na.rm = TRUE), BCM_RHAT_MAX)
  }
  for (arm in c("mean", "plain")) {
    rr <- vapply(if (arm == "mean") okm else okp, function(r) r$rhat_species_max, numeric(1))
    say("  largest R-hat over species' effects, %s arm: %s", arm, spread(rr))
  }
  for (arm in c("mean", "plain")) {
    pe <- vapply(if (arm == "mean") okm else okp, function(r) r$psi_mae, numeric(1))
    say("  occupancy probability error (mean absolute), %s arm: %s", arm,
        if (all(is.na(pe))) "none (binary fits return no occupancy probabilities)" else spread(pe, 4))
  }
  say()
  say("Cost:")
  for (arm in c("mean", "plain")) {
    a_rs <- Filter(function(r) r$arm == arm, rs)
    w <- vapply(a_rs, function(r) r$wall_seconds, numeric(1))
    pk <- vapply(a_rs, function(r) r$peak_kb, numeric(1)) / 1024
    say("  %s arm: wall time per fit, s: %s; total %s h", arm, spread(w, 0), num(sum(w, na.rm = TRUE) / 3600, 2))
    say("  %s arm: peak memory of the worker over its life so far, MB: %s", arm, spread(pk, 0))
  }
}

# --- The overall line ------------------------------------------------------

say()
if (stage == 1L) {
  v <- verdicts[["binary"]]
  say("STAGE 1: %s", if (is.null(v)) "no binary records" else
      paste0(v$verdict, if (length(v$failing)) paste0(" (failing: ", paste(v$failing, collapse = ", "), ")") else ""))
} else {
  st <- vapply(c("occupancy", "two_stage"), function(m) {
    v <- verdicts[[m]]
    if (is.null(v)) "missing" else
      paste0(v$verdict, if (length(v$failing)) paste0(" (", paste(v$failing, collapse = ", "), ")") else "")
  }, "")
  word <- if (all(st == "passes")) "passes" else
    if (any(startsWith(st, "fails"))) "fails" else "not judged"
  say("STAGE 2: %s%s", word,
      if (word == "passes") "" else paste0(" -- ", paste(names(st), st, sep = ": ", collapse = "; ")))
}

writeLines(out, file.path(dir, sprintf("summary-stage%d.txt", stage)))

# --- Per-fit numbers -------------------------------------------------------

row_of <- function(r) {
  good <- bcm_ok(r)
  est <- function(k) if (good) bcm_estimate(r, k) else NA_real_
  ci <- function(k) if (good) bcm_interval(r, k) else c(NA_real_, NA_real_)
  two <- function(x) if (good && length(x) == 2L) x else c(NA_real_, NA_real_)
  sp <- r$species
  data.frame(
    model = r$model, arm = r$arm, replicate = r$replicate, seed = r$seed,
    truth = r$truth %||% "standard",
    data_md5 = r$data_md5 %||% NA_character_, commit = r$commit,
    error = if (is.null(r$error)) NA_character_ else r$error,
    wall_seconds = r$wall_seconds, peak_kb = r$peak_kb,
    est_1 = est(1), lower_1 = ci(1)[1], upper_1 = ci(1)[2],
    est_2 = est(2), lower_2 = ci(2)[1], upper_2 = ci(2)[2],
    rhat_avg_1 = two(r$rhat_avg)[1], rhat_avg_2 = two(r$rhat_avg)[2],
    rhat_species_max = if (good) r$rhat_species_max else NA_real_,
    rhat_constant_1 = two(r$rhat_constant)[1], rhat_constant_2 = two(r$rhat_constant)[2],
    constant_1 = if (good && !is.null(r$constant)) r$constant$mean[1] else NA_real_,
    constant_2 = if (good && !is.null(r$constant)) r$constant$mean[2] else NA_real_,
    species_coverage = if (good) mean(sp$lower <= sp$truth & sp$truth <= sp$upper) else NA_real_,
    psi_mae = if (good) r$psi_mae else NA_real_,
    stringsAsFactors = FALSE)
}
per_fit <- do.call(rbind, lapply(recs, row_of))
per_fit <- per_fit[order(per_fit$model, per_fit$replicate, per_fit$arm), ]
utils::write.csv(per_fit, file.path(dir, sprintf("per-fit-stage%d.csv", stage)), row.names = FALSE)
cat("\nwritten: ", file.path(dir, sprintf("summary-stage%d.txt", stage)), "\n         ",
    file.path(dir, sprintf("per-fit-stage%d.csv", stage)), "\n", sep = "")
