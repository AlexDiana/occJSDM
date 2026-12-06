# Whole-catch JSDM of Wisely et al. (2026) with occJSDM: 55 vertebrate
# families (prep_catch.R) in the paper's 101 MOSAIC-A and 36 CTD filters, on
# the paper's 103 sites. Same model as the dolphin site layout
# (fit_dolphins.R): two-stage, occupancy ~ cruise + inshore/offshore,
# collection ~ method, field and lab false positives, default priors, plus
# 2 latent factors for residual co-occurrence (occJSDM's default is none).
# With more than one species the occupancy intercepts take the community
# prior (the 0.4.0 default). Collection slopes, including the method effect,
# have independent Normal(0, 2) priors per family, with no community mean.
#
# Chains: 4, by default 20,000 burn-in and 20,000 kept iterations thinned by
# 10 (about 7 KB per saved draw).
#
# Usage: Rscript --vanilla fit_catch.R <unpacked archive> <occJSDM 0.4.0 library> <output dir> [nburn niter nthin]

args <- commandArgs(TRUE)
archive <- args[1]
.libPaths(c(args[2], .libPaths()))
out <- args[3]
nburn <- if (length(args) >= 6) as.integer(args[4]) else 20000L
niter <- if (length(args) >= 6) as.integer(args[5]) else 20000L
nthin <- if (length(args) >= 6) as.integer(args[6]) else 10L
dir.create(out, showWarnings = FALSE, recursive = TRUE)
library(occJSDM)
stopifnot(packageVersion("occJSDM") == "0.4.0")
here <- dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))
source(file.path(here, "prep_catch.R"))

catch$info$cruise <- factor(ifelse(catch$info$fall == 1, "Fall2023", "Summer2024"), levels = c("Summer2024", "Fall2023"))
catch$info$habitat <- factor(ifelse(catch$info$inshore == 1, "Inshore", "Offshore"), levels = c("Offshore", "Inshore"))
catch$info$method <- factor(ifelse(catch$info$transect == 1, "MOSAIC_A", "CTD"), levels = c("CTD", "MOSAIC_A"))
write.csv(catch_families, file.path(out, "catch_families.csv"), row.names = FALSE)

mcmc <- list(nchain = 4, nburn = nburn, niter = niter, nthin = nthin, ncores = 4)
cat("pmset:", system("pmset -g | grep -i lowpowermode", intern = TRUE), "\n")
cat("families:", ncol(catch$OTU), " libraries:", nrow(catch$OTU), " burn/kept/thin:", nburn, niter, nthin, "\n")

set.seed(20261208)
t_catch <- system.time(fit_catch <- runOccJSDM(
  data = catch,
  occCovariates = c("cruise", "habitat"),
  collCovariates = "method",
  listParams = list(n_factors = 2),
  MCMCparams = mcmc))
saveRDS(fit_catch, file.path(out, "fit_catch.rds"))
cat("catch fit seconds:", t_catch[["elapsed"]], "\n")
cat("DONE\n")
