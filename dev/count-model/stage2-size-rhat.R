# Follow-up to stage2-checks.R: why the size block warns of non-convergence.
#
# Reads the fits saved by stage2-checks.R (STAGE2_CHECKS_SAVE=<dir>) and
# compares, for each species' size, the package's R-hat (computeRhat(), the
# classic Gelman-Rubin statistic with its degrees-of-freedom correction, on
# the raw size draws) with the same statistic on log size and with the
# rank-normalised split R-hat of the posterior package on log size.
#
# Usage: Rscript dev/count-model/stage2-size-rhat.R <dir>/stage2-checks-fits.rds
# Takes a few seconds.

suppressMessages(devtools::load_all(quiet = TRUE))

fits <- readRDS(commandArgs(TRUE)[1])
nonzero <- colSums(fits$y > 0)

for (nm in c("count_default", "count_wide")) {
  s <- fits[[nm]]$fit$results$jsdm_output$size_output  # species x iter x chain
  n_species <- dim(s)[1]
  one <- function(j, f) {
    coda::gelman.diag(
      coda::mcmc.list(lapply(seq_len(dim(s)[3]), function(ch) coda::mcmc(f(s[j, , ch])))),
      autoburnin = FALSE, transform = FALSE
    )$psrf[1]
  }
  package_raw <- as.vector(computeRhat(as4d(s)))
  coda_log <- vapply(seq_len(n_species), one, numeric(1), f = log)
  rank_log <- vapply(seq_len(n_species), function(j) posterior::rhat(log(s[j, , ])), numeric(1))
  ess_log <- vapply(seq_len(n_species), function(j) posterior::ess_bulk(log(s[j, , ])), numeric(1))
  chain_max <- apply(s, c(1, 3), max)

  cat("\n====", nm, "====\n")
  cat("Package R-hat on size: max", round(max(package_raw), 3),
      "; over 1.1:", sum(package_raw > 1.1), "of", n_species, "\n")
  cat("Same statistic on log size: max", round(max(coda_log), 3),
      "; over 1.1:", sum(coda_log > 1.1), "\n")
  cat("Rank-normalised split R-hat on log size: max", round(max(rank_log), 3),
      "; over 1.01:", sum(rank_log > 1.01), "; over 1.05:", sum(rank_log > 1.05), "\n")
  cat("Bulk ESS on log size: min", round(min(ess_log)), "; median", round(stats::median(ess_log)), "\n")
  cat("Largest single size draw in any chain:", signif(max(chain_max), 3), "\n")
  o <- order(-package_raw)[1:6]
  print(data.frame(
    species = dimnames(fits$y)[[2]][o], nonzero = nonzero[o],
    package_rhat = round(package_raw[o], 3), coda_log = round(coda_log[o], 3),
    rank_rhat_log = round(rank_log[o], 3),
    max_draw_chain1 = signif(chain_max[o, 1], 3), max_draw_chain2 = signif(chain_max[o, 2], 3)
  ), row.names = FALSE)
}
