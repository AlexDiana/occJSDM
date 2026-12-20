# occJSDM 0.4.1

Eighth beta, released on GitHub as `v0.4.1-beta`. Fits without a spatial field run about 2.5 times faster per iteration, with the same model; a seeded non-spatial fit gives draws that differ from 0.4.0 at round-off. `listParams$splineVars` is now documented.

## Documentation

-   `?runOccJSDM` now documents `listParams$splineVars`, which fits chosen occupancy covariates as smooth curves (a cubic B-spline basis of 5 columns, with no smoothing penalty). It was supported before but not documented. The entry says which covariates can be splines, when one falls back to a straight line, and which functions read the fitted curve.
-   `?"grouped-prior"` now says that measured covariates can be splines beside an embedding: name them in `splineVars` and leave the embedding columns out. A new test fits that combination.

## Internal changes

-   Fits without a spatial field are faster: in a binary fit of 829 species at 268 sites with one latent factor, a sweep took 0.11 s in place of 0.25 s. Each species' coefficient draw now forms its weighted Gram matrix with the symmetric BLAS routine, as spatial fits have done since 0.1.1, instead of an element-by-element loop. The model is unchanged, and the matrix agrees with the old one to round-off, but a seeded non-spatial fit no longer reproduces the previous version's draws bit for bit.

# occJSDM 0.4.0

Seventh beta, released on GitHub as `v0.4.0-beta`. It corrects the Polya-Gamma draw in cells where a species is almost certainly absent or almost certainly present, and it adds two experimental features: the first stage of a model for counts of individuals, and a prior for satellite embeddings used as occupancy covariates. Because of that correction a binary, occupancy or two-stage fit can give different numbers from the same seed. The shipped example fits (`quickstartresults` and `sampleresults`) were made before the correction and have not been refitted, so the Quickstart's seed no longer reproduces `quickstartresults` exactly; in that example no estimate moves by more than two seeds differ.

## New features

-   Experimental, and the first stage of a staged build: `runOccJSDM()` can fit counts of individuals with a plain count model that has no occupancy part. Set `countModel = list(occupancy = FALSE)`. The model with an occupancy part, which is the aim of that work, is not built. The plain model's checks so far are on simulated data of one size (250 sites and 40 species), not a simulation study: intercepts and coefficients were recovered, and the sizes of species with mean counts below about 0.5 were not. The model is a negative binomial joint species distribution model with one size per species and the log of the expected count per unit of effort as its predictor; `countModel$offset` names an effort column of `data$info`. Missing counts are allowed. It is for counts of organisms, not sequence read counts. `returnPosteriorDraws()` reads the sizes, the new `returnSizeSummary()` summarises each species' size and flags the ones set mostly by the prior, the new `returnZeroCheck()` compares observed and replicate zero counts, and `computeSiteWAIC()` scores non-spatial count fits. `listPriors$size_prior_sd` sets the prior on the sizes. See `?countModel`. Fits of the binary, continuous, occupancy and two-stage models are unchanged, draw for draw.
-   Experimental, off by default and not yet validated: `runOccJSDM()` can take a satellite embedding, a block of tens of numeric columns per site, as occupancy covariates beside a few measured covariates, under a new grouped prior on the occupancy coefficients. Name the embedding columns in `listParams$embeddingVars`; that alone switches the prior on, and `listPriors$b_prior = "grouped"` switches it on without an embedding. The measured covariates and the embedding columns then get scales of their own, learned from the data, each embedding column gets an axis scale that can shrink it out of the model, and every covariate gets a community-average response. Three new entries of `listPriors` set the half-Cauchy prior scales of those scales: `sigma_b_scale`, `sigma_emb_scale` and `axis_scale`. Fits that set neither `embeddingVars` nor `b_prior` are unchanged. The prior has not been through its validation study, and its settings and defaults may change. Its scales are hard for the sampler: `binary` fits take extra steps for them and need at least 5,000 burn-in iterations for one of those steps, and `runOccJSDM()` prints a note when a fit has fewer; the other model types do not have the steps yet. See `?"grouped-prior"`.
-   Four new functions summarise a fit made with the grouped prior: `returnCovariateScales()` (the learned scales), `returnCommunityResponse()` (the community-average response to each covariate), `returnEmbeddingBlends()` (the combinations of embedding columns that species respond to, with a score for each site) and `returnEmbeddingShare()` (for each species, the share of the covariates' contribution that comes from the embedding). They are experimental with the prior.
-   `returnGroupedConvergence()` checks the convergence of a fit made with `embeddingVars`, and `runOccJSDM()` prints its result at the end of such a fit. R-hat on single embedding coefficients misleads under the grouped prior, so the checks ask instead which state each chain is in, whether the measured coefficients and the two scales shared by all columns have converged, whether the chains found the same set of gradients, and how far apart their fitted effects of the embedding are. The R-hat of the axis scales is reported and does not decide the verdict. A flagged fit is marked for review. If the checks cannot be computed the fit is still returned, with a warning. In the same report the embedding coefficients are listed without a warning, and `computeDiagnostics()` gains the argument `embedding_rows` for that. Experimental with the prior.
-   Two new functions read a fit made with `embeddingVars` after it is fitted. `returnEmbeddingGradients()` returns the leading gradients of the species' whole response to the embedding: a score for every site, a loading for every species, weights on the embedding columns, the share of the response each gradient holds, and how well the chains agree on them. It works from the whole response, where `returnEmbeddingBlends()` works from the shared part only, which a fit can leave nearly empty at weak signal. `compareEmbeddingGradients()` compares those gradients, as a set, with covariates known for the same sites: how well the gradients predict each covariate, how much of the gradients the covariates account for together, alone and uniquely, and the unmeasured gradients that the covariates leave unexplained, with site scores that can be mapped. Sites are matched by name. Experimental with the prior.
-   `simulateOccJSDMData()` can add an embedding block to the simulated occupancy covariates: set `embedding` in `list_jsdmParams`, giving either the number of columns to simulate or your own matrix of columns. Calls that do not set it return what they returned before.
-   Under the grouped prior, a `binary` fit with an embedding takes one more sampling step, for `sigma_b`, the scale of the measured covariates' species leftovers. Without it a chain could stay for thousands of iterations with that scale near zero. The model is unchanged. A seeded fit of this kind gives different numbers from the previous development version; every other fit is unchanged. A grouped fit without an embedding does not take this step, and `runOccJSDM()` prints a note saying so.

## Behaviour changes

-   The R-hat that the package reports is now the rank-normalised R-hat of Vehtari, Gelman, Simpson, Carpenter and Burkner (2021, doi:10.1214/20-BA1221), as `posterior::rhat()` computes it. Every chain is cut into its first and second half, each draw is replaced by the normal score of its rank, and the usual R-hat is taken over the half chains; the same is done on the distance of each draw from the median; and the larger of the two numbers is reported. It replaces the Gelman-Rubin statistic of the `coda` package, which warned about chains that agreed when a parameter's draws had a heavy tail. For two chains of 1,000 independent draws from one log-normal distribution with a standard deviation of 3 on the log scale, the old statistic was over 1.1 in 61% of 200 simulated datasets and the new one in none. The new one also sees chains that drift together, which the old one could not. The change reaches every R-hat the package reports: the summary and the convergence warnings that `runOccJSDM()` prints at the end of a fit (`computeDiagnostics()`), the `rhat` column of `returnConvergenceDiagnostics()`, and the three R-hat rows of `returnGroupedConvergence()` with its verdict. **R-hat values differ from those of earlier versions for the same draws, and a fit can gain or lose a convergence warning.** For the same disagreement between chains the new statistic is usually the closer to 1: two chains whose centres are one posterior standard deviation apart give about 1.15 where they gave about 1.5. The warnings are therefore raised over 1.05, where they were raised over 1.1: `computeDiagnostics()` warns about a block whose largest R-hat is over 1.05, and `returnGroupedConvergence()` flags its R-hat rows over 1.05. With two chains that is centres about 0.55 standard deviations apart, and the old statistic passed 1.1 at about 0.45, so the screen is about as strict as it was. Vehtari and others recommend 1.01 for the parameters a conclusion rests on, which the `rhat` column of `returnConvergenceDiagnostics()` lets you apply. The draws stored in a fit do not depend on the diagnostics and are unchanged, and so are the effective sample size, its warning threshold of 50 and the names of everything returned. A single chain still gets no R-hat. Chains of fewer than four draws now get none either, and the summary says so. The statistic is computed by the package, and `posterior` is not needed. See `?computeDiagnostics`.

## Bug fixes

-   The Polya-Gamma draws that `runOccJSDM()` makes in binary, occupancy and two-stage fits had half the correct variance in every cell whose linear predictor was beyond 12 in absolute value, which is a fitted probability below about 6 in a million or above about 0.999994. Their mean was correct. Such cells are species that the model is almost certain are absent from a site, or present at it. In the Quickstart fit they are 0.05% of the occupancy cells drawn, with at least one in 44% of iterations, and 15 of the 37 million collection cells drawn. The draw in those cells is now an inverse Gaussian, which is what the Polya-Gamma distribution tends to for a large predictor, in place of a normal with half the variance. Every beta from `v0.1.0-beta` to `v0.3.2-beta` has the defect. In the Quickstart example its effect is too small to see: refitted with five seeds before the fix and five after, no posterior mean moves by more than 0.07 posterior standard deviations, which is less than two seeds differ by. Its effect has not been measured on data in which a species is nearly absent or nearly everywhere. A fit that contains such a cell now gives different numbers from the same seed, from the first such cell onwards; a fit with none is unchanged, draw for draw. The continuous model makes no Polya-Gamma draws and is unaffected.

## Documentation

-   New help page `?"grouped-prior"`, also reached as `?embeddingVars` and `?b_prior`: what the grouped prior is for, how to switch it on, its settings, what the fit holds, how to read a management covariate fitted beside an embedding, and its experimental status.
-   The help page `?"grouped-prior"` has a new section, "Interpreting the gradients": why the gradients are read as a set and never one by one, how to compare them with covariates measured afterwards or with the hidden environmental covariates of `n_factors`, and the cautions that apply.

# occJSDM 0.3.2

Sixth beta, released on GitHub as `v0.3.2-beta`. It removes a cost at the end of a fit that grew with the square of the number of coefficients, which made fits with many covariates or many species slow to finish and could exhaust memory. Estimates are unchanged from 0.3.1.

## Bug fixes

-   The convergence summary that `runOccJSDM()` prints when a fit with two or more chains finishes (`computeDiagnostics()`) now takes time and memory in proportion to the number of parameters. It used to grow with the square of the size of the largest parameter block, so a fit with a few thousand occupancy coefficients (many covariates, many species, or both) spent minutes and several gigabytes after the sampler had finished, and a larger one could exhaust memory and lose the fit. The R-hat and effective sample size it reports are the same statistics as before, and the printed summary and its warnings are unchanged. `returnConvergenceDiagnostics()` is unaffected.

# occJSDM 0.3.1

Fifth beta, released on GitHub as `v0.3.1-beta`. It fixes a defect that made fits with one row per site wrong whenever the `Site` column was not in sorted order. Every earlier beta has the defect.

## Bug fixes

-   `runOccJSDM()` attached the occupancy covariates and the site coordinates to the wrong sites in a fit with one row per site (the binary and continuous models) whenever `data$info$Site` was not already in sorted order, without an error or a warning. The covariates were sorted by `Site` while the response kept its input order. Site names in file order such as `FHT1`, `FHT2`, ..., `FHT10` are not in sorted order, and with them a planted slope of 1.5 was estimated as about 0. Fits were correct when `data$info` had no `Site` column, or when `Site` was already sorted (for example `1:n`, or zero-padded names such as `S001` in file order), and those fits' estimates are unchanged, draw for draw. Occupancy and two-stage fits, which have repeated rows per site, were never affected. **Refit any one-row-per-site model whose `Site` column was not in sorted order:** its covariate effects, spatial field, hidden environmental covariates, predictions and site WAIC were all computed with covariates on the wrong rows. To check an existing fit, compare `fit$X_psi` with your standardised covariates row by row.

## Behaviour changes

-   A fit with one row per site now stores its site names in `infos$siteNames`, as occupancy and two-stage fits already did, so `returnOrdinationScores()` and `plotOrdinationScores()` label its sites by name. It used to store the row numbers `1:n` whatever the `Site` column held. With no `Site` column it still stores `1:n`. No estimate changes; code that used `infos$siteNames` of such a fit as a row index should use `seq_len(fit$infos$n)`.

## Documentation

-   `?runOccJSDM` has a new section, *Row order of the results*. With one row per site, every per-site result is in the row order of `data$info`. With repeated rows per site, the sites are in sorted order by `Site` and named in `infos$siteNames`.

# occJSDM 0.3.0

Fourth beta, released on GitHub as `v0.3.0-beta`. The community-mean prior on the occupancy intercepts is now the default for multi-species data, so fits that leave `b0_prior` unset give different numbers from 0.2.0.

## Behaviour changes

-   `runOccJSDM()` now centres the prior on each species' occupancy intercept on an estimated community mean by default (`listPriors$b0_prior = "community"`, added in 0.2.0) for binary, occupancy and two-stage data with more than one species. Simulation studies showed that it removes most of the overestimation of rare species' occupancy at little cost in ordinary communities. Continuous data and single-species fits keep the old prior, `b0_prior = "fixed"`, and asking for `"community"` with one species is now an error. Fits that leave `b0_prior` unset therefore give different numbers from 0.2.0, and their output gains `mu_b0_output`; set `listPriors = list(b0_prior = "fixed")` to reproduce them. The shipped `sampleresults` and `quickstartresults` have been refitted at the new default, with their previous seeds and settings, so their numbers differ from 0.2.0 too.
-   `runOccJSDM()` now rejects a read `threshold` below 1. Values between 0 and 1 used to be accepted; for integer read counts they gave the same detections as the default of 1.
-   `simulateOccJSDMData()` now names the rows of `jsdmParams_true$eta` and `z_true` by site and of `w_true` by sample, matching the `Site` and `Sample` columns of `info`, and names their columns by species, matching `OTU`. Truth can be joined to observations by identifier without labelling the matrices first. Only names are added; the simulated values are unchanged.

## Bug fixes

-   `computeSiteWAIC()`'s default `quadrature` now continues to orders 101 and 161 after 65. A draw with a large residual standard deviation could fail to converge by 65 and stop the whole calculation, as happened for the one-factor fit in Lesson 4 after the change of default prior. Draws that converge earlier are unaffected.
-   `runOccJSDM()` now decides between the one- and two-stage models by looking for repeated (`Site`, `Sample`) pairs, not repeated `Sample` values. A one-stage survey whose sample IDs restart at each site (1, 2, 3 at every site) used to be fitted as two-stage. Sample IDs may restart at each site in either design.
-   The error for `NA` observations outside the two-stage model no longer ends in a stray "FALSE", and now suggests deleting a row that is wholly missing.

## Documentation

-   The quickstart vignette now tours every main result: occupancy at each site, environmental and trait-by-environment effects, collection, detection and false-positive rates, residual associations and ordination, variation partitioning, expected species richness, prediction at new sites and the value of extra samples or PCRs, each also saved as a table. It no longer explains the model; the lessons do.
-   New example data for it: `quickstartdata`, a simulated river eDNA survey modelled on Ji et al. (2025), with a categorical occupancy covariate, and `quickstartresults`, its fit without a spatial field. `sampledata` and `sampleresults` are unchanged.

# occJSDM 0.2.0

Third beta, released on GitHub as `v0.2.0-beta`. It adds parallel chains and a faster spatial sampler. Seeded fits give different numbers from 0.1.1.

## New features

-   `runOccJSDM()` can run its chains on separate cores: set `ncores` in `MCMCparams`. `ncores` is the total core budget, so `ncores = 4` runs four chains on four single-threaded workers and `ncores = 8` on four workers of two RcppParallel threads each. A parallel fit prints the `tail -f` command for its progress file. The returned `infos` records the sampling settings, the seeds of every chain and how the fit was run.

-   Experimental, off by default: `listPriors = list(b0_prior = "community")` centres the prior on each species' occupancy intercept on an estimated community mean, `mu_b0`, instead of on 0, with a normal prior on that mean whose standard deviation, `mu_b0_sd`, defaults to 2. Its draws are returned in `jsdm_output$mu_b0_output` and reported by `returnConvergenceDiagnostics()`, and the prior is recorded in `infos$intercept_prior`. In occupancy and two-stage fits the sampler also proposes, each iteration, a common shift of every species' occupancy intercept and `mu_b0`, accepted with the latent occupancy states integrated out, so that the community mean mixes at a realistic number of species; `b0_shift`, `b0_shift_sd` and `b0_shift_proposals` in `MCMCparams` control it and `infos$b0_shift` records its acceptance rates. Default fits are unchanged. The option is under review and is not yet a recommended setting; see `?runOccJSDM`.

## Behaviour changes

-   Every chain is now seeded on its own, so a fit is identical whatever `ncores` says and no chain continues another's random stream. Because of this, a fit under a given `set.seed()` value gives different numbers from version 0.1.1; the shipped `sampleresults` was refitted under the new seeding with the same seed and settings. Identity across `ncores` is stated for a single-threaded BLAS; see `?runOccJSDM`.
-   The spatial range step and the spatial coefficient draw now form their weighted Gram matrices with the symmetric BLAS routine (the rows of the design scaled by the square root of the weights, then multiplied by their own transpose), which halves that arithmetic. The result is the same quantity to rounding error, not bit for bit, so a seeded spatial fit no longer reproduces the draws of the previous build exactly; the shipped `sampleresults` is a spatial fit made before this change, so refitting it with the same seed now gives draws that differ at rounding level; measured on a 900-site binary spatial fit, an iteration is 1.25 to 1.45 times faster depending on the BLAS.
-   A partial `MCMCparams` list in `runOccJSDM()` now fills a missing `nburn` or `niter` with 5,000, as the help page documents, instead of 1,000. For example, `list(nchain = 1)` used to run 1,000 burn-in and 1,000 kept iterations and now runs 5,000 of each, so it takes about five times as long. Fits that give both `nburn` and `niter`, or leave `MCMCparams` out, are unchanged. To keep the old length, give `nburn = 1000` and `niter = 1000`.

## Deprecations

-   `returnVariancePartitioning()` and `plotVariancePartitioning()` are renamed `returnVariationPartitioning()` and `plotVariationPartitioning()`, to match the documentation. The old names still work but give a deprecation warning and will be removed in a future release.

# occJSDM 0.1.1

Second beta, released on GitHub as `v0.1.1-beta`. The model code, priors and shipped example data are unchanged from 0.1.0.

## New features

-   `returnPosteriorDraws()` returns the posterior draws of one parameter as a labelled array with chains kept separate: occupancy intercepts and slopes, collection coefficients, PCR true- and false-positive rates, or field-contamination rates. Use it for your own convergence checks and plots.
-   `plotTraceplot()` now labels its panels with the array's own covariate and species names by default, so it works directly on the output of `returnPosteriorDraws()`.

## Bug fixes

-   Single-species occupancy and two-stage fits now run. A one-column state matrix lost its matrix shape when expanded from sites to field samples, which broke the field false-positive sampler.
-   `plotVariancePartitioning()` no longer changes your active ggplot2 theme. ggtern is now loaded only when the function is called, and with ggtern 4.0.0 the function corrects two invalid tick-length defaults that otherwise made ordinary ggplot2 themes fail after a ternary plot.

## Documentation

-   `?runOccJSDM` now gives the actual default of `n_lattrait` and the values `threshold` accepts.
-   The quickstart explains the field-contamination prior and what is known about its interval coverage.
-   Help pages and lessons now say "variation partitioning". The function names are unchanged.

## Internal changes

-   Removed unused internal R and C++ helpers. No exported function changed; the removed code is kept under `deprecated/` in the repository, outside the package.

# occJSDM 0.1.0

First public beta, released on GitHub as `v0.1.0-beta` on 7 October 2026. It combines joint species distribution modelling with the two-stage eDNA occupancy model of Ji et al. (2025), and ships a quickstart and a simulator guide. See the [release notes](https://github.com/AlexDiana/occJSDM/releases/tag/v0.1.0-beta) for its features and known limitations.
