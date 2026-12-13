# Dolphin-only (Delphinidae) comparison of MOSAIC-A transects with CTD casts
# in Wisely et al. (2026), fitted with occJSDM.
#
# Two fits of the same 137 filters (101 MOSAIC-A, 36 CTD) and 387 sequenced
# PCR libraries, built by prep_dolphins.R:
#   site   -- the paper's sites (103). Occupancy ~ cruise + inshore/offshore;
#             collection ~ method. The method effect on collection is
#             estimated against an occupancy state shared by the filters of a
#             site, so only the 15 sites holding both methods separate it from
#             occupancy. Two-stage model with field and lab false positives.
#   filter -- each filter its own site, method on occupancy. This is the
#             paper's filter-level layout (capture per filter, then PCR
#             detection) without their site random intercept: occJSDM infers
#             a one-stage model, so the "occupancy" is capture on the filter.
# Comparing the two shows what the shared site occupancy changes.
#
# A fourth argument "nofp" refits both with the false-positive priors pinned
# near zero (Beta(1, 1000) on the lab and field false-positive rates), as a
# check of how much the result depends on the false-positive layer.
#
# Usage: Rscript --vanilla fit_dolphins.R <unpacked archive> <occJSDM 0.4.0 library> <output dir> [nofp]

args <- commandArgs(TRUE)
archive <- args[1]
.libPaths(c(args[2], .libPaths()))
out <- args[3]
nofp <- length(args) >= 4 && args[4] == "nofp"
priors <- if (nofp) list(a_q = 1, b_q = 1000, a_theta0 = 1, b_theta0 = 1000) else list()
suffix <- if (nofp) "_nofp" else ""
dir.create(out, showWarnings = FALSE, recursive = TRUE)
library(occJSDM)
stopifnot(packageVersion("occJSDM") == "0.4.0")
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))), "prep_dolphins.R"))

as_factors <- function(d) {
  d$info$cruise <- factor(ifelse(d$info$fall == 1, "Fall2023", "Summer2024"), levels = c("Summer2024", "Fall2023"))
  d$info$habitat <- factor(ifelse(d$info$inshore == 1, "Inshore", "Offshore"), levels = c("Offshore", "Inshore"))
  d$info$habitat_filter <- factor(ifelse(d$info$inshore_filter == 1, "Inshore", "Offshore"), levels = c("Offshore", "Inshore"))
  d$info$method <- factor(ifelse(d$info$transect == 1, "MOSAIC_A", "CTD"), levels = c("CTD", "MOSAIC_A"))
  d
}
dolphin <- as_factors(dolphin)
dolphin_filter <- as_factors(dolphin_filter)

mcmc <- list(nchain = 4, nburn = 10000, niter = 10000, nthin = 1, ncores = 4)
cat("pmset:", system("pmset -g | grep -i lowpowermode", intern = TRUE), "\n")

set.seed(20261206)
t_site <- system.time(fit_site <- runOccJSDM(
  data = dolphin,
  occCovariates = c("cruise", "habitat"),
  collCovariates = "method",
  listPriors = priors,
  MCMCparams = mcmc))
saveRDS(fit_site, file.path(out, paste0("fit_site", suffix, ".rds")))
cat("site fit seconds:", t_site[["elapsed"]], "\n")

set.seed(20261207)
t_filter <- system.time(fit_filter <- runOccJSDM(
  data = dolphin_filter,
  occCovariates = c("cruise", "habitat_filter", "method"),
  listPriors = priors,
  MCMCparams = mcmc))
saveRDS(fit_filter, file.path(out, paste0("fit_filter", suffix, ".rds")))
cat("filter fit seconds:", t_filter[["elapsed"]], "\n")
cat("DONE\n")
