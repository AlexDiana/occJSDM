# Summarise the two dolphin fits from fit_dolphins.R.
# Usage: Rscript --vanilla summarise_dolphins.R <occJSDM 0.4.0 library> <results dir>

args <- commandArgs(TRUE)
.libPaths(c(args[1], .libPaths()))
res <- args[2]
library(occJSDM)

method_or <- function(fit, parameter) {
  d <- returnPosteriorDraws(fit, parameter, covariate = "methodMOSAIC_A")
  x <- as.vector(d)
  q <- quantile(x, c(0.5, 0.025, 0.975))
  sprintf("odds ratio %.1f (95%% CrI %.1f to %.1f); P(MOSAIC-A > CTD) = %.3f; %d draws",
          exp(q[1]), exp(q[2]), exp(q[3]), mean(x > 0), length(x))
}

for (nm in c("fit_site", "fit_filter", "fit_site_nofp", "fit_filter_nofp")) {
  if (!file.exists(file.path(res, paste0(nm, ".rds")))) next
  fit <- readRDS(file.path(res, paste0(nm, ".rds")))
  cat("\n==", nm, "--", fit$infos$model, "model,", nrow(fit$X_psi), "sites\n")
  tab <- as.data.frame(returnConvergenceDiagnostics(fit))
  tab <- tab[, c("param", "label1", "mean", "q2.5", "q97.5", "rhat", "ess")]
  tab[, 3:7] <- round(tab[, 3:7], 3)
  print(tab, row.names = FALSE)
  par <- if (startsWith(nm, "fit_site")) "beta_theta" else "beta_psi"
  cat("Method effect (", par, "):", method_or(fit, par), "\n")
}
