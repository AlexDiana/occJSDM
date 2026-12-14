# Summarises one comparison of the check of separate latent traits: an arm of
# split.R (new) against an arm with shared latent traits (old) on the same
# five data sets and fit seeds. Prints, for each data set of each arm, the
# lines that dev/simstudy/sigma-b-move-20261122/lattrait_summarise.R prints
# for an arm, then per data set the ratio of the root mean squared errors, new
# over old, for the embedding's contribution and for the measured
# coefficients, and last the readings by the rules in RECORD.md.
#
# Usage:
#   Rscript --vanilla split_summarise.R --new DIR --old DIR --new-prefix P --old-prefix P
# Files are read as <DIR>/<P>-d<k>.rds, k = 1 to 5, for example
#   --new-prefix small-split --old-prefix small-gt2.

LOW <- 0.02
LONG <- 500L

args <- commandArgs(trailingOnly = TRUE)
arg <- function(name) {
  i <- match(paste0("--", name), args)
  if (is.na(i)) stop("missing --", name)
  args[i + 1L]
}
read_arm <- function(dir, prefix) {
  f <- file.path(normalizePath(dir), sprintf("%s-d%d.rds", prefix, 1:5))
  lapply(f, function(x) if (file.exists(x)) readRDS(x) else NULL)
}
arms <- list(new = read_arm(arg("new"), arg("new-prefix")),
             old = read_arm(arg("old"), arg("old-prefix")))
names(arms) <- c(paste0("new (", arg("new-prefix"), ")"), paste0("old (", arg("old-prefix"), ")"))

low_runs <- function(low) { r <- rle(low); r$lengths[r$values] }
chain_stats <- function(x) {
  sb <- x$sigma_b
  t(sapply(seq_len(ncol(sb)), function(ch) {
    runs <- low_runs(sb[, ch] < LOW)
    c(low_share = mean(sb[, ch] < LOW), longest = if (length(runs)) max(runs) else 0,
      long_runs = sum(runs >= LONG), median = stats::median(sb[, ch]))
  }))
}

# The lines of lattrait_summarise.R, with the latent traits of the fit.
for (label in names(arms)) for (x in arms[[label]]) {
  if (is.null(x)) next
  cs <- chain_stats(x)
  rh <- x$rhat
  verdict <- if (is.list(x$convergence)) x$convergence$verdict else "not available"
  lattraits <- if (is.null(x$q_emb)) sprintf("%s shared", x$n_lattrait) else
    sprintf("%d measured + %d embedding (A has %d columns)", x$q_meas, x$q_emb, x$A_dim[2])
  cat(sprintf("%s d%d: latent traits %s\n", label, x$dataset, lattraits))
  cat(sprintf("%s d%d: low share by chain %s; longest low stay %s; long stays %d; median sigma_b %s\n",
              label, x$dataset, paste(sprintf("%.3f", cs[, "low_share"]), collapse = " "),
              paste(cs[, "longest"], collapse = " "), as.integer(sum(cs[, "long_runs"])),
              paste(sprintf("%.3f", cs[, "median"]), collapse = " ")))
  cat(sprintf("%s d%d: measured R-hat max %.3f (%d over 1.1) at 5,000 kept; %.3f (%d over 1.1) at all %d; verdict %s; RMSE embedding %.4f, measured %.4f; coverage %.3f, width %.3f; median sigma_emb by chain %s; %.0f minutes\n",
              label, x$dataset, rh["first_5000", "max"], as.integer(rh["first_5000", "over_1.1"]),
              rh["all", "max"], as.integer(rh["all", "over_1.1"]), nrow(x$sigma_b), verdict,
              x$rmse_contribution, x$rmse_measured, x$coverage_measured, x$width_measured,
              paste(sprintf("%.2f", apply(x$sigma_emb, 2, stats::median)), collapse = " "),
              x$minutes))
}

done <- function(a) !any(vapply(a, is.null, logical(1)))
if (!done(arms[[1]]) || !done(arms[[2]])) {
  cat("\nNot all ten files are present, so no ratios and no readings.\n")
  quit(save = "no")
}
new <- arms[[1]]; old <- arms[[2]]

# The two arms must be fits of the same data sets.
same_truth <- vapply(1:5, function(k)
  identical(new[[k]]$B_meas_true, old[[k]]$B_meas_true) &&
    identical(new[[k]]$B_emb_true, old[[k]]$B_emb_true) &&
    identical(new[[k]]$settings$data_seed, old[[k]]$settings$data_seed) &&
    identical(new[[k]]$settings$fit_seed, old[[k]]$settings$fit_seed), logical(1))
cat(sprintf("\nSame true coefficients and seeds in both arms, by data set: %s\n",
            paste(same_truth, collapse = ", ")))
if (!all(same_truth)) stop("the two arms are not fits of the same data sets")

num <- function(a, f) vapply(a, f, numeric(1))
r_emb <- num(new, function(x) x$rmse_contribution) / num(old, function(x) x$rmse_contribution)
r_meas <- num(new, function(x) x$rmse_measured) / num(old, function(x) x$rmse_measured)
f4 <- function(x) paste(sprintf("%.4f", x), collapse = ", ")
cat("\nRatio of root mean squared errors, new over old, by data set\n")
for (k in 1:5)
  cat(sprintf("d%d: embedding's contribution %.4f; measured coefficients %.4f\n", k, r_emb[k], r_meas[k]))

long_new <- num(new, function(x) sum(chain_stats(x)[, "long_runs"]))
long_old <- num(old, function(x) sum(chain_stats(x)[, "long_runs"]))
longest_new <- num(new, function(x) max(chain_stats(x)[, "longest"]))
longest_old <- num(old, function(x) max(chain_stats(x)[, "longest"]))
share <- function(a) mean(unlist(lapply(a, function(x) x$sigma_b < LOW)))
fail_new <- num(new, function(x) x$rhat["first_5000", "over_1.1"]) > 0
fail_old <- num(old, function(x) x$rhat["first_5000", "over_1.1"]) > 0
read_ratio <- function(r) if (sum(r <= 1.10) >= 4) "no harm" else "harm"

cat("\nReadings, by the rules in RECORD.md\n")
cat(sprintf("1a. Recovery of the embedding's contribution: ratios %s; %d of 5 at most 1.10 -> %s\n",
            f4(r_emb), sum(r_emb <= 1.10), read_ratio(r_emb)))
cat(sprintf("1b. Recovery of the measured coefficients: ratios %s; %d of 5 at most 1.10 -> %s\n",
            f4(r_meas), sum(r_meas <= 1.10), read_ratio(r_meas)))
cat(sprintf("2. Stays: long stays new %d (longest by data set %s), old %d (longest %s) -> %s\n",
            as.integer(sum(long_new)), paste(longest_new, collapse = ", "),
            as.integer(sum(long_old)), paste(longest_old, collapse = ", "),
            if (sum(long_new) == 0) "stays are short" else "long stays remain"))
cat(sprintf("   Share of kept sweeps with sigma_b under 0.02: new %.3f, old %.3f (no reading)\n",
            share(new), share(old)))
cat(sprintf("3. Measured coefficients: failing fits new %d (%s), old %d (%s) -> %s\n",
            sum(fail_new), paste0("d", which(fail_new), collapse = ","),
            sum(fail_old), paste0("d", which(fail_old), collapse = ","),
            if (sum(fail_new) <= sum(fail_old)) "no worse" else "worse"))

cat("\nBeside the rules, with no reading\n")
med <- function(a) paste(vapply(a, function(x)
  paste(sprintf("%.3f", apply(x$sigma_b, 2, stats::median)), collapse = " "), character(1)), collapse = " | ")
cat(sprintf("Chain medians of sigma_b (truth %s), by data set: new %s; old %s\n",
            new[[1]]$true_sigma_b, med(new), med(old)))
cat(sprintf("Coverage of the measured coefficients' 95%% intervals: new %s; old %s\n",
            f4(num(new, function(x) x$coverage_measured)), f4(num(old, function(x) x$coverage_measured))))
cat(sprintf("Median of sigma_emb, all chains, by data set: new %s; old %s\n",
            f4(num(new, function(x) stats::median(x$sigma_emb))),
            f4(num(old, function(x) stats::median(x$sigma_emb)))))
verdicts <- function(a) paste(vapply(a, function(x)
  if (is.list(x$convergence)) x$convergence$verdict else "not available", character(1)), collapse = ", ")
cat(sprintf("The package's verdict, by data set: new %s; old %s\n", verdicts(new), verdicts(old)))
