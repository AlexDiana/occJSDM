# Count model stage 2: recovery, mixing and cost of the plain count JSDM

Run 28 November 2026, 20:14 to 20:39 GMT, by `dev/count-model/stage2-checks.R` (one process, `ncores` 1, R 4.6.1, Accelerate BLAS). A follow-up on the saved fits, `dev/count-model/stage2-size-rhat.R`, explains the size block's convergence warnings. Two more follow-ups, `dev/count-model/stage2-size-prior.R` and `dev/count-model/stage2-no-factor.R` (29 November 2026), refit the same data with a wider size prior and fit data with no latent-factor term; see the last sections, which also describe the flag for prior-dominated sizes that the package now gives. All four scripts are in this folder; the logs were kept in the session scratchpad only.

## Summary

- Intercepts and coefficients are recovered in every rarity band, and their chains converge.
- The sizes of rare species are not recovered: this fails. Below 150 non-zero counts out of 250, the posterior of the log size sits on average 0.8 to 2.0 above the truth, with intervals 2 to 8 units wide on the log scale. The number of non-zero counts is a poor guide to which species fail, though: the follow-up at the end of this report shows that every species with a mean count of 0.5 or more (17 of 40, including 12 with fewer than 150 non-zero counts) has its size recovered, and that every failure is among the 23 species with mean counts below 0.5. A wider size prior removes part of the error for those species but does not recover their sizes. Data with no latent-factor term, fitted with the true model, fail for the same species in the same way, so the factor term is not the main cause; it adds error mainly for species with mean counts of 0.5 to 1.5. The package now flags sizes set mostly by their prior (`returnSizeSummary()`, and a message at the end of a count fit); the flag catches 88 of the 89 sizes in these fits that were wrong by more than a factor of 2.
- `sigma_b0 = 1` costs nothing here. The default gives smaller errors than `sigma_b0 = 2` in the rarest band. The realised spread of the true intercepts was 1.63, not 2, so this is a weaker test than the plan asked for.
- The package's own convergence check fails for the size: it warns, with R-hat above 1.1 for 21 of 40 species. The follow-up shows that the chains agree on the log scale (rank-normalised R-hat at most 1.02), and that the warning comes from computing the classic R-hat on raw size draws with an extremely heavy right tail. The latent-factor scale `sigmah` also fails its effective-sample-size check (ESS below 50) in both count fits; this was not investigated.
- The zero check flags no species.
- A count fit costs 9.3 times a binary fit of the same data per iteration.

## Setup

- Power: AC power, battery charged, Low Power Mode off. No other R process was running; the whole test suite had finished at 20:14, before the run started.
- Data: 250 sites by 40 species, one sample per site, effort 1 at every site, two standardised covariates, two latent factors, no spatial field. Sizes alternate 0.8 and 3 (20 species each).
- The predictor was rebuilt from the simulator's site scores instead of the simulator's own coefficients, whose scale gave counts up to about 10 million. Intercepts are drawn from a normal with mean -0.5 and sd 2, coefficients from a normal with sd 0.5, and each species' factor term has an sd across sites drawn uniformly from 0.5 to 1. The covariate term's sd across sites is 0.16 to 1.19 per species.
- Realised true intercepts: mean -1.157, sd 1.628.
- Counts: 66.4% are zero; percentiles 50th 0, 90th 3, 99th 48, 99.9th 390, maximum 2,184.
- Rarity bands by the number of non-zero counts out of 250: under 10 (4 species), 10 to 49 (11), 50 to 149 (20), 150 and over (5).
- Fits: a count fit with the default intercept prior (community, `sigma_b0 = 1`), the same with `sigma_b0 = 2`, and a binary fit of the same data cut to presence and absence. Each fit has 2 chains of 3,000 burn-in and 3,000 kept iterations, with `n_factors = 2` and `offset = "Effort"` for the count fits.

## Recovery by rarity (default intercept prior)

Errors are posterior mean minus truth; coverage is of the central 95% interval.

- Intercepts, all 40 species: mean error -0.024, RMSE 0.223, coverage 0.975, median interval width 0.585.
  - Under 10: mean error 0.025, RMSE 0.455, coverage 1.000 (4 of 4), width 1.587.
  - 10 to 49: mean error -0.176, RMSE 0.284, coverage 0.909 (10 of 11), width 0.918. The one miss is OTU_21 (truth -2.45, interval -3.70 to -2.53).
  - 50 to 149: mean error 0.032, RMSE 0.109, coverage 1.000, width 0.493.
  - 150 and over: mean error 0.047, RMSE 0.078, coverage 1.000, width 0.313.
- Coefficients (2 per species, 80 in all): mean error -0.016, RMSE 0.145, coverage 0.938.
  - Under 10: RMSE 0.263, coverage 1.000 (8 of 8).
  - 10 to 49: RMSE 0.137, coverage 1.000 (22 of 22).
  - 50 to 149: RMSE 0.131, coverage 0.875 (35 of 40). That is about 2.3 Monte Carlo standard errors below 0.95, from one dataset.
  - 150 and over: RMSE 0.058, coverage 1.000 (10 of 10).
- Log size, all 40 species: mean error +0.899, RMSE 1.308, coverage 0.925, median interval width 3.105.
  - Under 10: mean error +2.021, coverage 1.000, width 8.18.
  - 10 to 49: mean error +1.120, coverage 0.909, width 6.36.
  - 50 to 149: mean error +0.766, coverage 0.900, width 2.00.
  - 150 and over: mean error +0.047, RMSE 0.205, coverage 1.000, width 0.81.
  - True size 0.8 only: mean error +2.16, +1.06, +0.47 and +0.13 across the four bands.
  - True size 3 only: mean error +1.60, +1.29, +0.93 and -0.01 across the four bands.
  - All three intervals that miss lie above the truth: OTU_5 (35 non-zero, true 0.8, median 5.3, interval 1.07 to 1,330), OTU_7 (67 non-zero, true 0.8, median 5.0, interval 1.22 to 1,640) and OTU_20 (61 non-zero, true 3, median 34.5, interval 3.19 to 17,800).
  - For true size 3, 7 of the 13 species with 50 to 149 non-zero counts have upper limits in the hundreds or thousands, that is, close to Poisson. For true size 0.8, 6 of the 7 species in that band have upper limits below 3, but 4 of the 8 with 10 to 49 non-zero counts reach 200 or more.

## The intercept prior's spread

- `mu_b0`: mean -1.172 (interval -1.479 to -0.861) with `sigma_b0 = 1`; mean -1.211 (interval -1.821 to -0.611) with `sigma_b0 = 2`. The true mean of the 40 intercepts is -1.157.
- Spread of the posterior means of the intercepts: 1.652 with `sigma_b0 = 1`, 1.763 with `sigma_b0 = 2`, against 1.628 true.
- Intercepts with `sigma_b0 = 2`, by band:
  - Under 10: mean error -0.442, RMSE 0.586, coverage 0.750, against 0.025, 0.455 and 1.000 with the default.
  - 10 to 49: mean error -0.266, RMSE 0.369, coverage 0.909, against -0.176, 0.284 and 0.909.
  - 50 to 149 and 150 and over: no material change (RMSE 0.106 and 0.088).
  - All: RMSE 0.280, coverage 0.950, against 0.223 and 0.975.
- The log size is the same under both priors (all species: mean error +0.899, RMSE 1.307).

## Mixing

From `returnConvergenceDiagnostics()` (R-hat is the package's classic Gelman-Rubin statistic, with its degrees-of-freedom correction) and `infos$count$size_acceptance`.

- Default fit:
  - Intercepts: minimum ESS 142, median 493, maximum R-hat 1.028.
  - Coefficients: minimum ESS 217, median 606, maximum R-hat 1.018.
  - `mu_b0`: ESS 3,965, R-hat 1.000.
  - Size: minimum ESS 388, median 1,103, median R-hat 1.110, maximum R-hat 1.296; 24 species over 1.05 and 21 over 1.1. The band with 150 and over non-zero counts reaches only 1.053.
- `sigma_b0 = 2` fit:
  - Intercepts: minimum ESS 107, maximum R-hat 1.046.
  - Coefficients: minimum ESS 180, maximum R-hat 1.095.
  - `mu_b0`: ESS 5,779.
  - Size: maximum R-hat 1.292; 19 species over 1.1.
- Both count fits warned "Low ESS in 'sigmah'. Min ESS \< 50" and "Convergence issue in 'size_output'. Max R-hat \> 1.1". The binary fit gave no warnings.
- Size acceptance rates (one per species and chain): 0.377 to 0.532, median 0.442 in the default fit; 0.372 to 0.498, median 0.444 with `sigma_b0 = 2`. The rates do not differ by band.
- Follow-up on the size R-hat (`stage2-size-rhat.R`, on the same draws):
  - The package's value reproduces exactly as coda's `gelman.diag()` on the raw size.
  - On log size, the same statistic is at most 1.132, with 2 of 40 species over 1.1 (default fit); in the `sigma_b0 = 2` fit it is at most 1.068, with none over 1.1.
  - The rank-normalised split R-hat of the posterior package on log size is at most 1.010 (default) and 1.021 (`sigma_b0 = 2`), and none is over 1.05. Bulk ESS on log size is at least 221 and 179.
  - The raw draws have single values up to 985,000. In the classic statistic, a few such values make the chain means differ and inflate the degrees-of-freedom correction, which together give R-hats near 1.29 for species whose chains agree.
  - So the size chains mix. The warning is false, and every count fit in which a size is weakly identified will give it as the package stands.
- After this run, the package's size diagnostics were moved to the log scale (fix wave commit); the numbers above are from the raw scale.

## Zero check

- Default fit: no species has `p_more_zeros` below 0.025 or above 0.975. Quantiles (0, 25, 50, 75, 100%): 0.149, 0.346, 0.446, 0.518, 0.734.
- `sigma_b0 = 2` fit: none either. Quantiles: 0.234, 0.399, 0.488, 0.552, 0.713.

## Cost

- Count fit, default prior: 719.2 s for the whole `runOccJSDM()` call, 718.3 s in the chains, 59.9 s per 1,000 iterations of both chains together.
- Count fit, `sigma_b0 = 2`: 699.5 s, 698.6 s in the chains, 58.2 s per 1,000.
- Binary fit: 77.8 s, 77.1 s in the chains, 6.4 s per 1,000.
- Count over binary: 9.25 times for the whole call, 9.32 times in the chains.
- The whole run took 1,505 s, with a peak memory footprint of 812 MB.

## What the run does not show

- One dataset from one seed. Each band's coverage rests on 4 to 20 species (8 to 40 coefficients), so a coverage of 0.875 or 0.75 is within the reach of chance.
- One sample per site and effort 1 everywhere: replicate samples and the effort offset are not exercised. With one sample per site the negative-binomial extra variation and the latent-factor term are both site-by-species noise. That may be why the size is weakly identified; the last section tests it. The glm.nb agreement test in `test-count-recovery.R`, which has no factors, recovers the size.
- The realised spread of the true intercepts was 1.63, not the plan's 2. The cost of `sigma_b0 = 1` at a true spread of 2 or more is not measured.
- Only two true sizes, 0.8 and 3. No spatial field, no missing counts, no community-level structure on the size.
- The cost is for two chains run in sequence in one process on this laptop. Parallel chains and other machines are not timed.
- Why `sigmah` mixes poorly in the count fits (ESS below 50) was not looked into.

## Follow-up: how much of the size error comes from the prior

- Run 29 November 2026, 09:53 to 10:04 GMT, by `dev/count-model/stage2-size-prior.R`. It rebuilds the same data (it checks that the counts are identical), refits the default count fit with the same seed and settings but `size_prior_sd = 1`, the stage 1 prior, instead of the default 0.5, and compares the two. AC power, Low Power Mode off, no other R process. The fit took 654 s, with a peak memory footprint of 805 MB.
- The two priors on the size: with sd 0.5 the median is 8.8 (95% interval 0.80 to 4,070); with sd 1 it is 2.2 (0.20 to 1,020).
- Mean count, as used here: a species' total count over the 250 sites, zeros included, divided by 250. Every site has one sample with effort 1, so it is the average count per sample. Bands: under 0.1 (7 species), 0.1 to 0.5 (16), 0.5 to 1.5 (7), 1.5 and over (10). No species falls between 0.42 and 0.77.

### Which species fail

- Every species with a mean count of 0.5 or more has its size recovered with the default prior: log-size mean error +0.08 (0.5 to 1.5) and +0.09 (1.5 and over), coverage 1.000 in both.
- In the band with 50 to 149 non-zero counts, the 12 species with mean counts of 0.77 or more have posterior medians of 0.83 to 1.04 (true 0.8) and 2.2 to 4.1 (true 3). The 8 with mean counts of 0.30 to 0.42 carry the band's error: medians 5.0 (OTU_7, true 0.8), and 3.1, 4.0, 6.7, 10.5, 12.1, 24.5 and 34.5 (true 3).
- Among species below a mean count of 0.5, those with a true size of 0.8 are recovered more often than those with a true size of 3 (for example OTU_9, OTU_15, OTU_19 and OTU_39, at mean counts of 0.21 to 0.42, have medians of 0.88 to 1.28), because stronger overdispersion is easier to detect at a given mean.
- Spearman correlation of the absolute log-size error with mean count is -0.76, with the number of non-zero counts -0.69. Mean count sorts the species only slightly better.
- A third index was tried, the excess variance over a Poisson as a share of the Poisson variance, from the true expected counts: the sum over sites of mu² / size, divided by the sum of mu. It needs the truth, so it exists only in simulations. Its correlation is -0.65, weaker than either, so it is not a sharper guide.

### What the wider prior changes

- Log-size mean error, sd 0.5 against sd 1, by mean count:
  - Under 0.1: +1.79 against +0.27.
  - 0.1 to 0.5: +1.37 against +0.92; coverage 0.81 against 0.94.
  - 0.5 to 1.5: +0.08 against +0.01.
  - 1.5 and over: +0.09 against +0.07.
- Under a mean count of 0.1 the prior decides in both fits. The posterior medians move from near the sd 0.5 prior's median to near the sd 1 prior's (0.29 to 2.9 with sd 1), and the intervals stay wide (median width 8.0 units on the log scale with sd 0.5, 7.1 with sd 1). The smaller error comes from the sd 1 prior's median, 2.2, lying between the two true sizes, not from the data. On the scale of 1/size the error changes sign, from -0.53 (too little overdispersion) to +0.82 (too much).
- Between 0.1 and 0.5 the wider prior removes about a third of the error and the rest stays. With sd 1 the species with a true size of 3 still sit +1.13 above the truth on the log scale, with medians of 24.7 (OTU_20), 18.1 (OTU_4), 7.6 (OTU_22) and 7.4 (OTU_24), far above the new prior's median. So the data themselves pull these species towards the Poisson. For true size 0.8 the error falls from +1.13 to +0.65; OTU_7 still misses (median 3.8).
- Why the data pull these species towards the Poisson is not known. Two candidates: the latent-factor term absorbs the extra variation (with one sample per site both are site-by-species noise), or chance, in data that carry very little information about the size. The next section tests the first.
- Intercepts and coefficients do not change: intercept RMSE 0.223 against 0.215, coefficient RMSE 0.145 against 0.150.
- Mixing with sd 1: the package warned "Convergence issue in 'log(size_output)'. Max R-hat \> 1.1", now on the log scale. The largest classic R-hat is 1.124, for OTU_28, a species whose size is recovered (median 3.27, true 3). The rank-normalised R-hat is at most 1.015 and the bulk ESS at least 195. So with two chains the classic statistic can still flag a size on the log scale. The `sigmah` ESS warning did not appear in this fit.
- Neither fixed prior recovers the sizes of species with mean counts below 0.5. The wider prior only moves where they land.

## Follow-up: does the latent-factor term pull the sizes towards the Poisson

- Run 29 November 2026, 10:27 to 10:40 GMT, by `dev/count-model/stage2-no-factor.R`. The data are the stage 2 data with the latent-factor term left out of the true predictor: the same seed, intercepts, coefficients and sizes, so the only variation beyond the covariates is the negative binomial's own. They are fitted twice with the default size prior (sd 0.5) and the stage 2 settings otherwise: with no latent factors, which is the true model, and with 2, as in stage 2. The two fits ran at the same time, one process each, on AC power with Low Power Mode off; 759 s and 815 s, peak footprints 537 MB and 649 MB.
- Without the factor term the counts are a little smaller (67.7% zero, maximum 1,202). Bands by mean count: under 0.1 (7 species), 0.1 to 0.5 (16), 0.5 to 1.5 (12), 1.5 and over (5).
- Log-size mean error, no factors against 2 factors, by mean count:
  - Under 0.1: +2.31 against +2.30.
  - 0.1 to 0.5: +1.68 against +1.91; coverage 0.81 in both.
  - 0.5 to 1.5: +0.10 against +0.45; coverage 0.92 against 0.83.
  - 1.5 and over: +0.03 against +0.07.
- So the factor term is not the main cause of the failure. With the true model and no factor term in the data, the species with mean counts below 0.5 still sit 1.7 to 2.3 above the truth on the log scale, with some medians at or above the prior's median of 8.8 (OTU_4 38.2, OTU_24 27.7, OTU_12 15.5, OTU_20 15.1, all true 3; OTU_21 11.7 and OTU_15 9.2, true 0.8). The remaining causes are the prior and how little the data say. With so few counts above 1, a sample can look as variable as a Poisson by chance, and the likelihood then stays flat all the way to the Poisson. This last step is an explanation that fits the numbers, not a measurement.
- The factor term does add error where the data say something about the size. With 2 factors, species with mean counts of 0.5 to 1.5 drift towards the Poisson: OTU_18 (true 3) has a median of 7.1 with no factors and 23.0 with 2, and its interval misses. The fitted factor term takes variation that is not there: its sd across sites is 0.15 to 0.44 per species (median 0.27 below a mean count of 0.5, 0.24 from 0.5 to 1.5, 0.19 at 1.5 and over), against a truth of 0. Its Spearman correlation with the log-size error is 0.31.
- Intercepts and coefficients do not change: intercept RMSE 0.210 against 0.200, coefficient RMSE 0.155 against 0.153.
- Mixing: with no factors the size mixes well (minimum ESS 348, classic R-hat at most 1.042, rank-normalised at most 1.008) and the fit gave no warnings. With 2 factors the minimum ESS falls to 53 and the package warned "Convergence issue in 'log(size_output)'. Max R-hat \> 1.1" (classic R-hat at most 1.117, rank-normalised at most 1.014). The factor term slows the size's mixing as well as biasing it.
- What this means for a fix:
  - Below a mean count of 0.5 (here at one sample per site) the data cannot set the size, whatever the factor term does. A prior has to, and a fixed prior leaves these species near its own median or further towards the Poisson. A community prior on log size would put them where the well-informed species are. It cannot tell a size of 0.8 from 3 among them.
  - Between 0.5 and 1.5 the factor term costs accuracy. Replicate samples per site, which separate a site's shared deviation from sample-level noise, are the natural remedy; stage 3 measures fits at 1, 3 and 5 samples per site.
- One dataset from one seed, as for the rest of this report. Several bands rest on 5 to 16 species.

## A flag for sizes set by the prior

- Decided 29 November 2026 (Doug): keep the count model for every species, and flag the species whose size the data barely move from the prior, so that nobody reads meaning into those sizes.
- Four measures of how far the data move the size were compared on the five fits above (the two stage 2 count fits, the `size_prior_sd = 1` fit and the two no-factor fits; 200 species sizes in all). A size counts as wrong when its posterior mean of the log size is more than log(2) from the truth, that is, wrong by more than a factor of 2; 89 of the 200 are. The measures, each as a share of the same quantity under the prior: the width of the central 95% interval of the log size, its interquartile range, its standard deviation, and the overlap of the posterior and prior densities. The first three sort wrong from right equally well (area under the ROC curve 0.974 to 0.977); the overlap does worse (0.956).
- The interval width was chosen because it is the simplest to explain. The prior's 95% interval of the log size is 8.54 units wide whatever `size_prior_sd`, because the prior is half-normal on 1 / sqrt(size) and its scale only shifts the log size. So the share does not depend on that setting.
- At a threshold of 0.5 (the data narrow the prior's interval by less than half), the flag:
  - catches 88 of the 89 wrong sizes. The one it misses is OTU_37 in the `size_prior_sd = 1` fit (share 0.46, wrong by a factor of 2.3);
  - flags 14 sizes within a factor of 2 of the truth, 12 of them at mean counts below 0.5. Those are right by chance, and flagging them is correct;
  - flags 17 to 25 of 40 species per fit: 19 in both stage 2 count fits, 17 with `size_prior_sd = 1`, 22 in the no-factor data fitted with no factors and 25 with 2 factors;
  - by mean count: 33 of 35 sizes below 0.1, 65 of 80 from 0.1 to 0.5, 4 of 45 from 0.5 to 1.5, none of 40 at 1.5 and over;
  - leaves 98 sizes unflagged, with 95% interval coverage 0.96 and the largest error a factor of 2.3. The 102 flagged sizes have a mean log error of +1.74 and coverage 0.82.
  - Thresholds of 0.4 to 0.6 give almost the same result (100 to 105 flagged; 88 or 89 of the 89 wrong sizes caught).
- In the package (this branch):
  - `returnSizeSummary(fit, threshold = 0.5)` returns, per species, the posterior median and 95% interval of the size, `prior_share` and `prior_dominated`.
  - A count fit ends with a message when any size is flagged, for example "The size of 19 of 40 species is set mostly by its prior: the data narrow the prior's interval for the log size by less than half. Do not interpret these sizes; see returnSizeSummary()."
  - The flag does not change the fit. Fits without `countModel` are still identical draw for draw.
  - On the saved default stage 2 fit, `returnSizeSummary()` flags 19 of 40 species and the message reads as above. Test suite after the change: FAIL 0, WARN 0, SKIP 7, PASS 2456, run in the background; the seventh skip is the interrupt test, which cannot run in a background process and passes when `test-parallel-chains.R` is run in the foreground (FAIL 0, SKIP 4, the four reference-BLAS skips).
- Replicate samples per site should flag fewer species, because each species then has more counts to inform its size, and because replicates separate a site's shared deviation from sample-level noise, which the factor section shows matters for mean counts of 0.5 to 1.5. Splitting a fixed effort into more samples adds less than adding samples of the same effort. This is untested; stage 3 fits at 1, 3 and 5 samples per site, and its report can give the share of flagged species at each.
- The threshold was chosen on the same five fits it is judged on: one dataset, two true sizes, one sample per site. Its error rates may differ elsewhere.
