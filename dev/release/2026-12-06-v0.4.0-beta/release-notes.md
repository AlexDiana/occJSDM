# occJSDM 0.4.0 beta

The seventh GitHub prerelease of occJSDM. It corrects one random draw in the sampler, and it adds two experimental features: the first stage of a model for counts of individuals, and a prior for satellite embeddings used as occupancy covariates.

## Who is affected, and what to do

-   **The correction.** In binary, occupancy and two-stage fits, one of the sampler's random draws (the Polya-Gamma draw) had half the correct variance in every cell whose linear predictor was beyond 12 in absolute value. Those are cells where the model is almost certain that a species is absent from a site (a probability below about 6 in a million) or present at it. The mean of the draw was correct. Every beta from 0.1.0 to 0.3.2 has the defect.
-   **How much it matters.** In the Quickstart example, too little to see: refitted with five seeds before the correction and five after, no posterior mean moves by more than 0.07 posterior standard deviations, which is less than two seeds differ by. Its effect has not been measured on data in which a species is nearly absent or nearly everywhere, where such cells are common. If your data are of that kind and the results matter, refit with this release.
-   **Seeds.** A fit that contains such a cell now gives different numbers from the same seed. The shipped example fits (`quickstartresults` and `sampleresults`) and the fits the lessons load were made before the correction and have not been refitted. So the Quickstart's seed no longer reproduces `quickstartresults` exactly, although the Quickstart still says that it does on the same machine and software.
-   **Not affected:** the continuous model, which makes no such draw. Apart from the correction, fits that do not use the new options below are unchanged, draw for draw.

## New

-   **Experimental: the first stage of a count model.** `runOccJSDM()` with `countModel = list(occupancy = FALSE)` fits a plain negative binomial joint species distribution model to counts of animals seen or specimens caught, with an optional effort offset and no occupancy part. It is the first step of a staged build: the model with an occupancy part, which is the aim of that work, is not built. Its checks so far are on simulated data of one size (250 sites and 40 species), not a simulation study. There, intercepts and coefficients were recovered, and the sizes of species with mean counts below about 0.5 were not; `returnSizeSummary()` flags the sizes that are set mostly by the prior. It is not for sequence read counts. See `?countModel`.
-   **Experimental: a satellite embedding as occupancy covariates.** Name the embedding columns in `listParams$embeddingVars`, and they are fitted beside the measured covariates under a new grouped prior. It is off by default and is not validated: in its simulation study so far it passed on prediction, rare species and habitat gradients and failed two other criteria, and its settings and defaults may change. See `?"grouped-prior"`.

The full list is in [NEWS.md](https://github.com/AlexDiana/occJSDM/blob/v0.4.0-beta/NEWS.md). The known limitations still apply; see the README's [Known limitations](https://github.com/AlexDiana/occJSDM#known-limitations).

These notes were edited on 6 December 2026, after publication, to say that the count model is an experimental first stage. The `NEWS.md` and README inside the tag were written before that edit and describe it more firmly.

Install this release with its vignettes:

```r
remotes::install_github("AlexDiana/occJSDM@v0.4.0-beta", build_vignettes = TRUE)
vignette("occJSDM-00-quickstart", package = "occJSDM")
```
