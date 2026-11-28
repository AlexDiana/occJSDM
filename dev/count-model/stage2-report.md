# Count model stage 2: recovery, mixing and cost of the plain count JSDM

Run 28 November 2026, 20:14 to 20:39 GMT, by `dev/count-model/stage2-checks.R` (one process, `ncores` 1, R 4.6.1, Accelerate BLAS). A follow-up on the saved fits, `dev/count-model/stage2-size-rhat.R`, explains the size block's convergence warnings. Both scripts are in this folder; the logs were kept in the session scratchpad only.

## Summary

- Intercepts and coefficients are recovered in every rarity band, and their chains converge.
- The sizes of rare species are not recovered: this fails. Below 150 non-zero counts out of 250, the posterior of the log size sits on average 0.8 to 2.0 above the truth, with intervals 2 to 8 units wide on the log scale. Only the five commonest species have their size recovered.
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
- One sample per site and effort 1 everywhere: replicate samples and the effort offset are not exercised. With one sample per site the negative-binomial extra variation and the latent-factor term are both site-by-species noise. That may be why the size is weakly identified, but it was not tested. The glm.nb agreement test in `test-count-recovery.R`, which has no factors, recovers the size.
- The realised spread of the true intercepts was 1.63, not the plan's 2. The cost of `sigma_b0 = 1` at a true spread of 2 or more is not measured.
- Only two true sizes, 0.8 and 3. No spatial field, no missing counts, no community-level structure on the size.
- The cost is for two chains run in sequence in one process on this laptop. Parallel chains and other machines are not timed.
- Why `sigmah` mixes poorly in the count fits (ESS below 50) was not looked into.
