# Summarise the whole-catch JSDM from fit_catch.R.
# Usage: Rscript --vanilla summarise_catch.R <occJSDM 0.4.0 library> <results dir>

args <- commandArgs(TRUE)
.libPaths(c(args[1], .libPaths()))
res <- args[2]
library(occJSDM)
fit <- readRDS(file.path(res, "fit_catch.rds"))
fam <- read.csv(file.path(res, "catch_families.csv"))
focal <- c("Delphinidae", "Phocoenidae", "Balaenopteridae", "Otariidae", "Phocidae", "Alopiidae")

cat("Model:", fit$infos$model, "| sites:", nrow(fit$X_psi), "| families:", fit$infos$S,
    "| latent factors:", fit$infos$n_factors, "\n")
cat("MCMC:", paste(names(fit$infos$MCMCparams), unlist(fit$infos$MCMCparams), collapse = ", "), "\n\n")

# ---- Convergence, by parameter block ----
conv <- as.data.frame(returnConvergenceDiagnostics(fit))
blk <- do.call(rbind, lapply(split(conv, conv$param), function(d)
  data.frame(param = d$param[1], n = nrow(d), max_rhat = round(max(d$rhat, na.rm = TRUE), 3),
             n_rhat_over_1.05 = sum(d$rhat > 1.05, na.rm = TRUE),
             min_ess = round(min(d$ess, na.rm = TRUE)))))
cat("Convergence by parameter block (returnConvergenceDiagnostics):\n")
print(blk, row.names = FALSE)
bad <- conv[!is.na(conv$rhat) & conv$rhat > 1.05, c("param", "label1", "label2", "mean", "rhat", "ess")]
if (nrow(bad)) { cat("\nParameters with R-hat > 1.05:\n"); print(head(bad[order(-bad$rhat), ], 30), row.names = FALSE) }

# ---- Method effect per family ----
d <- returnPosteriorDraws(fit, "beta_theta", covariate = "methodMOSAIC_A")  # [1, S, iter, chain]
draws <- apply(d, 2, as.vector)                                               # draws x S
mo <- data.frame(family = colnames(draws),
                 class = fam$class[match(colnames(draws), fam$family)],
                 filters = fam$filters_detected[match(colnames(draws), fam$family)],
                 or_median = exp(apply(draws, 2, median)),
                 or_lo = exp(apply(draws, 2, quantile, 0.025)),
                 or_hi = exp(apply(draws, 2, quantile, 0.975)),
                 p_A_better = colMeans(draws > 0))
mo <- mo[order(-mo$filters), ]
fmt <- function(x) { x[, 4:6] <- signif(x[, 4:6], 3); x$p_A_better <- round(x$p_A_better, 3); x }
cat("\nMethod effect (MOSAIC-A vs CTD, collection odds ratio), focal families:\n")
print(fmt(mo[mo$family %in% focal, ]), row.names = FALSE)
cat("\nAll families, most often detected first:\n")
print(fmt(mo), row.names = FALSE)
cat(sprintf("\nFamilies with P(A better) > 0.95: %d of %d; < 0.05: %d\n",
            sum(mo$p_A_better > 0.95), nrow(mo), sum(mo$p_A_better < 0.05)))
avg <- rowMeans(draws)
cat(sprintf("Average method effect across the %d families (per draw): odds ratio %.1f (95%% CrI %.1f to %.1f), P > 0 = %.3f\n",
            ncol(draws), exp(median(avg)), exp(quantile(avg, 0.025)), exp(quantile(avg, 0.975)), mean(avg > 0)))
for (cl in unique(mo$class)) {
  a <- rowMeans(draws[, mo$family[mo$class == cl], drop = FALSE])
  cat(sprintf("  %s (%d families): odds ratio %.1f (%.1f to %.1f)\n", cl, sum(mo$class == cl),
              exp(median(a)), exp(quantile(a, 0.025)), exp(quantile(a, 0.975))))
}

# ---- False-positive and detection rates ----
for (p in c("p", "q", "theta0")) {
  x <- apply(returnPosteriorDraws(fit, p), 2, mean)
  cat(sprintf("\n%s posterior means across families: median %.3f, range %.3f to %.3f; Delphinidae %.3f",
              p, median(x), min(x), max(x), x["Delphinidae"]))
}
cat("\n")

# ---- Residual correlations of the focal families ----
rc <- returnResidualCorrelationMatrix(fit)   # [2.5%, 50%, 97.5%] x S x S
med <- rc["50%", , ]; lo <- rc["2.5%", , ]; hi <- rc["97.5%", , ]
cat("\nResidual correlations (posterior median) among the focal families:\n")
print(round(med[focal, focal], 2))
for (fm in focal) {
  others <- setdiff(colnames(med), fm)
  sig <- others[lo[fm, others] > 0 | hi[fm, others] < 0]
  top <- head(others[order(-abs(med[fm, others]))], 3)
  cat(sprintf("%s: largest %s; intervals excluding zero: %d of %d\n", fm,
              paste(sprintf("%s %.2f", top, med[fm, top]), collapse = ", "), length(sig), length(others)))
}
