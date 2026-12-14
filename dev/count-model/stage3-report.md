# Count model stage 3: the shared-predictor model at 1, 3 and 5 samples per site

First run 13 December 2026, 09:48 to 12:48 UTC; rerun with the centring move on, 13 December 22:00 to 14 December 01:50 UTC, by `dev/count-model/stage3-checks.R` and `dev/count-model/stage3-hard.R`. Every number below is from the rerun unless it says otherwise. Each arm's log and summary, and the report logs, are in the project files folder `stage3-checks/`; the first run's are kept beside them in `stage3-checks/no-centre/`. They are not in the repository.

## Summary

- The interweaving step is needed and it works. With it, `tau`, the intercepts and the coefficients converge at 1, 3 and 5 samples per site (largest R-hat of `tau` 1.03, 1.01 and 1.01); without it they do not at 3 and 5 samples (1.76 and 3.21), and at 1 sample one value of `tau` reaches 1.19. The step costs 1 to 2% of the run time and its acceptance rate sits at the 0.44 target in every arm.
- The centring move, now on by default, removes the slow mixing of `tau_0` and `tau` of the commonest species that the first run showed. With it, no value of `tau_0` or `tau` has an R-hat above 1.1 in any arm with the interweaving step, and the smallest effective sample size of `tau_0` per arm is 151 to 345, against 9 to 79 in the first run.
- The scale of the predictor is identified at one sample per site (question 18): the 95% interval of `tau` is 0.38 to 0.64 of the prior's width outside the rarest band, and `tau` covers its truth for 38 of 40 species.
- The three shift settings give the same `mu_b0` at one sample per site (posterior means -0.888 to -0.891, R-hat 1.00 to 1.01, effective sample size 1,016 to 1,251). "both" costs 26% more time than "none". The default stays "compensated" (question 19).
- Occupancy indeterminacy falls steeply from 1 to 3 samples per site and little after: the mean absolute error of the occupancy probability over cells is 0.082, 0.048 and 0.042, and the RMSE of each species' number of occupied sites is 17.5, 6.5 and 4.7 sites. There is no overall bias at any setting. The 4 rarest species (under 10 sites with a count) are overestimated at every setting, by 32, 14 and 11 occupied sites, because their intercepts are pulled up towards the community's.
- The expected number of species missed per plot is far closer to the truth than Chao1: at one sample per site the truth is 3.30, the model's error +0.56 and Chao1's -2.19.
- `zeros = "absence"` estimates the probability that a species is present and counted at least once, not occupancy. On data where occupied sites often give only zeros (dataset A), it undercounts each species' occupied sites by 21, 5 and 2 at 1, 3 and 5 samples, with zero-width intervals, and fails coverage in every arm. On dataset B, where every present species is counted, it is exact and "mixed" fails. The recommendation is still to keep "mixed" as the default; the choice is Doug's and Alex's.
- The size prior: the community prior on the log size recovers the sizes of the rarest species, which the fixed prior does not: for species with a mean count under 0.1 the mean error of the log size is +1.4 to +1.9 under the fixed prior and -0.25 to -0.08 under the community prior, at every number of samples. At one sample per site it makes the occupancy of rare species worse (error +18.0 sites against +10.8 in the two rarest bands); at 2 or more samples the two priors give the same occupancy within one site. This supports the new default, `size_prior = "auto"`.
- Verdicts: `m3`, `m5`, all three community-prior arms, both shift variants, `m1_no_interweave`, `m3_no_interweave`, `b1_absence` and `b3_absence` pass every rule. `m1`, `m2` and `m2_size_community` fail only on intercept coverage (0.82), from the rarest band. `m5_no_interweave` fails on R-hat of `tau`. The "absence" arms on dataset A, and the "mixed" arms on dataset B, fail on the coverage of occupied sites, as the comparison expects. `m3_no_interweave` passes the rule (2 values of `tau` above 1.1) but its largest R-hat is 1.76.
- The zero check flags no species in any shared-predictor arm; it flags 2 in the plain count JSDM fitted to the same 1-sample data.
- A last follow-up finds why the rarest species' occupancy is overestimated. The intercept prior (sd 1) is narrower than the community's spread of intercepts, so it pulls the rarest species up, and the wide prior on `tau_0` lets the count part go along by lowering their count scale. Setting `sigma_b0 = 2` removes the bias at 3 samples and halves it at 1; the occupancy model without counts does not show it. Estimating `sigma_b0` from the data is recommended for count fits.
- Estimating `sigma_b0` learns a spread below the truth and removes only part of the bias; a fixed 2 does better on all five datasets at 1 and 3 samples, and is now the shared model's default (last section).
- What changed with the centring move: mixing, as above, and with it three verdicts (`m5_size_community`, `m1_no_interweave` and `m3_no_interweave` now pass). Where an arm's model is the same in both runs, no estimate moved by more than its Monte Carlo noise, and no conclusion about occupancy, `zeros`, the shift moves or the size prior changed. On the hard dataset the community prior at one sample per site no longer leaves the intercepts unconverged (largest R-hat 1.08, was 1.42), though it still raises occupancy by 11 sites per species.

## Setup

- Machine: a cloud container with 4 cores, R 4.3.3, the reference BLAS. There is no power state to record (no `pmset`). Up to 4 arms ran at once, one per core, and at times up to 6. Times are comparable with each other but not with the stage 2 report's laptop times.
- Data as the plan describes, built from seed 20261205: 250 sites, 40 species, 5 samples per site, effort uniform on 0.5 to 2 per sample, two standardised covariates, two latent factors, no spatial field. The 1- and 3-sample data are each site's first sample and first three. Dataset B is built from seed 20261213, separately for 1 and 3 samples per site.
- The intercept mean of -1 was kept: the rarity bands have 4, 16, 16 and 4 species at the full settings, so no change was needed.
- 33.7% of cells are truly occupied. The share of site and species pairs with a positive count that also have a zero sample is 0.42 in the 3-sample data, 0.54 in the 5-sample data and 0.45 in dataset B's 3-sample data.
- Each arm: 2 chains of 3,000 burn-in and 3,000 further iterations, every third kept, `n_factors = 2`, `ncores = 1`, seed 20261205 plus the arm's position.
- Defaults that changed between the two runs: the centring move (`count_centre = TRUE`) and `size_prior = "auto"`, which gives the fixed size prior at a median of 1 sample per site and the community prior otherwise. So in the rerun the arms at 2, 3 and 5 samples per site without a size setting (`m2`, `m3`, `m5`, `m3_absence`, `m5_absence`, `b3`, `b3_absence`, `h3`, `h3_absence`) use the community prior, and are the same model as their `_size_community` twins. Four arms were added for the fixed prior there: `m2_size_fixed`, `m3_size_fixed` and `m5_size_fixed` in `stage3-checks.R`, `h3_size_fixed` in `stage3-hard.R`.
- R-hat throughout is the classic statistic that `returnConvergenceDiagnostics()` gives on this branch; pull request 55 (rank-normalised) has not merged.

## Recovery and coverage by rarity band

Errors are posterior mean minus truth; coverage is of the central 95% interval; width is its median width. `m1` uses the fixed size prior, `m3` and `m5` the community prior.

- Intercepts, all 40 species: RMSE 0.72, 0.47 and 0.40 at 1, 3 and 5 samples; coverage 0.82, 0.88 and 0.85.
  - Under 10: error +1.64, +1.02 and +0.93; coverage 0.25, 0.50 and 0.75. These are the misses that fail `m1`.
  - 10 to 49: error +0.17, +0.09 and +0.02; coverage 0.94, 1.00 and 1.00.
  - 50 to 149: error -0.12, -0.05 and -0.04; coverage 0.81, 0.81 and 0.75.
  - 150 and over: error -0.27, -0.23 and -0.22; coverage 1.00, 1.00 and 0.75.
- Coefficients, 80 in all: RMSE 0.22, 0.16 and 0.14; coverage 0.89, 0.95 and 0.95; no band below 0.81.
- `tau_0`: RMSE 0.89, 0.68 and 0.49; coverage 0.90, 0.93 and 0.95. The rarest band is pulled down (error -1.90, -1.40 and -1.11) but covered.
- `tau`: RMSE 0.30, 0.22 and 0.21; coverage 0.95, 0.95 and 0.97. The error is positive in every band (+0.17, +0.12 and +0.11 over all species).
- Log size: RMSE 1.25, 0.27 and 0.22; coverage 0.88, 0.95 and 0.97.
  - Under 10: error +2.10 (fixed prior, intervals about 8.6 units wide), -0.08 and -0.11 (community prior, about 2.6 wide).
  - 10 to 49: error +1.11, +0.05 and +0.04.
  - 150 and over: error within 0.06; coverage 0.75 of 4 species in all three, with intervals 0.2 to 0.6 wide.

## Occupancy

- Occupancy probability over all cells: mean error +0.009, +0.003 and -0.000; mean absolute error 0.082, 0.048 and 0.042; coverage 0.88, 0.92 and 0.92.
- Number of occupied sites per species, all species: error +3.5, +2.1 and +1.2; RMSE 17.5, 6.5 and 4.7; coverage 0.90, 0.95 and 1.00; median width 39.5, 10.5 and 5.5 sites.
  - Under 10: error +32.2, +13.8 and +11.0; coverage 0.25, 0.75 and 1.00.
  - 10 to 49: error +5.4, +2.4 and +0.2.
  - 50 to 149: error -4.1, -0.5 and +0.0.
  - 150 and over: error -2.1, +0.0 and +0.1.

## The all-zero cells

Posterior probability of presence at cells with no positive count, in bins; the share truly occupied should match the mean probability.

- `m1`, 7,457 cells: 0 to 0.1, 3,428 cells, mean 0.054, truly occupied 0.060; 0.1 to 0.25, 3,223 cells, mean 0.162, truly 0.130; 0.25 to 0.5, 791 cells, mean 0.313, truly 0.245; 0.5 to 0.75, 15 cells, mean 0.551, truly 0.467; none above 0.75.
- `m3`, 6,842 cells: 6,024 cells at mean 0.028 (truly 0.021); 766 at 0.148 (truly 0.099); 52 at 0.284 (truly 0.135).
- `m5`, 6,726 cells: 6,465 at 0.016 (truly 0.011); 252 at 0.135 (truly 0.095); 9 at 0.265 (none occupied).
- The probabilities are well ordered and slightly high above 0.1, which matches the overestimated occupancy of the rarest species.

## How far the data move `tau` and `tau_0`

Median interval width as a share of the prior's, by band (under 10, 10 to 49, 50 to 149, 150 and over).

- `m1`: `tau` 0.90, 0.64, 0.44 and 0.38; `tau_0` 0.63, 0.34, 0.15 and 0.14.
- `m3`: `tau` 0.95, 0.41, 0.30 and 0.39; `tau_0` 0.65, 0.15, 0.08 and 0.14.
- `m5`: `tau` 0.83, 0.33, 0.26 and 0.39; `tau_0` 0.56, 0.11, 0.07 and 0.13.
- For the rarest species `tau` is set by its prior at every number of samples.

## Sizes set by the prior

- `returnSizeSummary()` flags 21 of 40 species in `m1` and 20 in every other 1-sample arm of dataset A; 12 and 14 in `b1` and `b1_absence`; 5 in the plain count JSDM `m1_plain`. Under the fixed prior at 2, 3 and 5 samples (`m2_size_fixed`, `m3_size_fixed` and `m5_size_fixed`) it flags 6, 4 and 3. The flag is off under the community prior, which is now the default at 2 or more samples per site.

## Missed species per plot

- `m1`: true mean 3.30; the model's error +0.56, RMSE 1.78, correlation with the truth 0.53; Chao1's error -2.19, RMSE 3.46, correlation 0.10.
- `m2`: true mean 1.49; model +0.52, RMSE 1.25, correlation 0.31; Chao1 -1.03, RMSE 1.91, correlation 0.04.
- `m3`: true mean 0.84; model +0.34, RMSE 0.93, correlation 0.31; Chao1 -0.65, RMSE 1.23, correlation -0.01.
- `m5`: true mean 0.38; model +0.19, RMSE 0.61, correlation 0.21; Chao1 -0.30, RMSE 0.73, correlation 0.01.

## The interweaving step

Minimum and median effective sample size, and the largest R-hat.

- `m1`: `tau` 270, 692, 1.03; intercepts 197, 571, 1.02; coefficients 198, 823, 1.04; acceptance median 0.44 (0.40 to 0.49).
- `m1_no_interweave`: `tau` 13, 294, 1.19; intercepts 122, 422, 1.05; coefficients 17, 438, 1.10.
- `m3`: `tau` 303, 838, 1.01; intercepts 606, 1,211, 1.01; coefficients 63, 699, 1.02; acceptance median 0.44 (0.38 to 0.50).
- `m3_no_interweave`: `tau` 11, 307, 1.76; intercepts 135, 829, 1.10; coefficients 14, 441, 1.75.
- `m5`: `tau` 242, 893, 1.01; intercepts 386, 1,141, 1.02; coefficients 37, 547, 1.04; acceptance median 0.44 (0.37 to 0.50).
- `m5_no_interweave`: `tau` 8, 261, 3.21; intercepts 233, 881, 1.60; coefficients 15, 289, 3.22.
- Cost with and without the step: 175.7 and 171.9 s per 1,000 iterations at 1 sample, 375.8 and 371.3 at 3, 585.8 and 581.9 at 5.
- With the centring move on, the failures without the step are smaller than in the first run (largest R-hat of `tau` 1.19, 1.76 and 3.21, against 1.32, 5.29 and 7.44), but they still grow with the number of samples, and the step costs little, so it stays on by default.
- In the first run, even with the step, the slowest-mixing parameters were `tau_0` and `tau` of the commonest species (largest R-hat 1.92, `tau_0` of one species in `m5_absence`). That is what the centring move fixes; see its section at the end.

## The shift moves (1 sample per site)

- "none": `mu_b0` effective sample size 1,251, R-hat 1.000, mean -0.888, interval -1.231 to -0.550; 160.0 s per 1,000 iterations.
- "compensated" (`m1`): 1,045, R-hat 1.007, mean -0.888, interval -1.243 to -0.537; acceptance of the kept iterations 0.44 and 0.46 in the two chains; 175.7 s.
- "both": 1,016, R-hat 1.004, mean -0.891, interval -1.237 to -0.550; compensated acceptance 0.43 and 0.42, recompute 0.45 and 0.43; 201.1 s.

## The zero check

- No species has `p_more_zeros` below 0.025 or above 0.975 in any of the shared-predictor arms. The plain count JSDM on the 1-sample data flags 2, as expected: it has no occupancy part to produce the extra zeros of unoccupied sites.

## Zeros as absences

For each fit: the occupancy probability against the true occupancy and against the truth's probability of counting the species at least once at the data's effort; the number of occupied sites per species against the truly occupied and against the sites with a count; the mixing of the intercepts and `tau`; the missed species per plot.

- Dataset A, 1 sample per site.
  - "mixed" (`m1`): occupancy error +0.009, coverage 0.88 against the truth; +0.091, coverage 0.63 against the probability of counting; median width 0.34. Occupied sites: error +3.5, coverage 0.90 against the truth; +24.1, coverage 0.07 against the sites with a count. Missed species error +0.56.
  - "absence" (`m1_absence`): occupancy error -0.087, coverage 0.70 against the truth; -0.005, coverage 0.84 against the probability of counting; width 0.22. Occupied sites: error -20.6, coverage 0.00 against the truth (every band); exact against the sites with a count, with width 0. Missed species error -3.30, since it predicts none. Intercepts: effective sample size minimum 823, median 1,339, R-hat at most 1.003.
- Dataset A, 3 samples per site.
  - "mixed" (`m3`): occupancy +0.003, coverage 0.92 against the truth; +0.025, 0.78 against counting. Occupied sites +2.1, coverage 0.95 against the truth; +7.4, 0.55 against the sites with a count.
  - "absence" (`m3_absence`): occupancy -0.026, coverage 0.90 against the truth; -0.004, 0.88 against counting. Occupied sites -5.3, coverage 0.17 against the truth (-4.5, -6.7, -5.3 and -0.3 by band). Missed species error -0.84.
- Dataset A, 5 samples per site.
  - "mixed" (`m5`): occupancy -0.000, coverage 0.92; +0.009, 0.82 against counting. Occupied sites +1.2, coverage 1.00; +3.6, 0.80 against the sites with a count.
  - "absence" (`m5_absence`): occupancy -0.014, coverage 0.92; -0.005, 0.89 against counting. Occupied sites -2.4, coverage 0.45 against the truth. Missed species error -0.38.
- Dataset B, where every present species is counted, so the two targets coincide.
  - `b1`, "mixed": occupancy +0.135, coverage 0.58; occupied sites +35.0, coverage 0.07 (+57, +42, +30 and +6 by band); missed species +5.6 against a truth of 0; intercept R-hat at most 1.04 (1.18 in the first run).
  - `b1_absence`: occupancy -0.005, coverage 0.94; occupied sites exact; intercept R-hat at most 1.01.
  - `b3`, "mixed": occupancy +0.041, coverage 0.77; occupied sites +11.6, coverage 0.47; missed species +1.9.
  - `b3_absence`: occupancy -0.005, coverage 0.94; occupied sites exact.
  - Dataset B's counts at occupied sites are zero-truncated by construction, so "mixed", which expects negative binomial zeros at occupied sites, is misspecified there in the opposite direction to "absence" on dataset A.
- Cost: "absence" costs -1 to 7% more than "mixed" (174.6 against 175.7 s at 1 sample, 399.3 against 375.8 at 3, 629.6 against 585.8 at 5).

## The size prior

Log size error and coverage by mean-count band (under 0.1, 0.1 to 0.5, 0.5 to 1.5, 1.5 and over), then the error and coverage of the number of occupied sites for species in the two rarest bands. "Fixed" is the half-normal prior on each species' size; "community" the shared normal prior on the log sizes.

- 1 sample, fixed (`m1`, the default there): +1.92 (0.67), +1.37 (0.92), +1.33 (0.86), +0.07 (0.88); occupied sites +10.8, coverage 0.85.
- 1 sample, community (`m1_size_community`): -0.25 (1.00), +0.03 (1.00), +0.17 (1.00), -0.04 (0.94); occupied sites +18.0, coverage 0.80.
- 2 samples, fixed (`m2_size_fixed`): +1.83 (0.67), +0.47 (0.93), +0.28 (0.86), +0.02 (0.88); occupied sites +5.8, coverage 0.85.
- 2 samples, community (`m2`, the default there): -0.21 (1.00), +0.02 (0.93), +0.16 (1.00), -0.01 (0.81); occupied sites +6.9, coverage 0.80.
- 3 samples, fixed (`m3_size_fixed`): +1.61 (0.75), +0.23 (0.92), +0.25 (0.86), +0.00 (0.94); occupied sites +4.1, coverage 0.90.
- 3 samples, community (`m3`): -0.08 (1.00), +0.05 (1.00), +0.18 (1.00), -0.02 (0.88); occupied sites +4.7, coverage 0.90.
- 5 samples, fixed (`m5_size_fixed`): +1.40 (1.00), +0.17 (0.92), +0.17 (1.00), -0.02 (0.94); occupied sites +2.4, coverage 1.00.
- 5 samples, community (`m5`): -0.11 (1.00), +0.05 (1.00), +0.12 (1.00), -0.03 (0.94); occupied sites +2.4, coverage 1.00.
- The `_size_community` arms at 2, 3 and 5 samples are the same model as `m2`, `m3` and `m5` with another seed, and agree with them within 0.3 sites.
- The community prior serves the sizes of rare species better at every number of samples. It does not serve their occupancy better: at one sample it adds about 7 occupied sites to an already positive error in the two rarest bands, and at 2, 3 and 5 samples the difference is 1.1, 0.6 and 0.0 sites. Over all species, the community prior adds 4.9, 0.6, 0.3 and 0.0 occupied sites per species at 1, 2, 3 and 5 samples. This answers Alex's point of 12 December 2026 on pull request 54 for this dataset: at one sample per site, the occupancy of rare species moves with the prior on the size, by about 7 of 250 sites; at 2 or more samples it barely moves. The first run gave the same numbers within a site.

## Cost

Seconds per 1,000 iterations of both chains, one core each, four to six arms at a time.

- 1 sample: `m1` 175.7, `m1_no_interweave` 171.9, `m1_shift_none` 160.0, `m1_shift_both` 201.1, `m1_absence` 174.6, `m1_size_community` 165.7, `b1` 208.7, `b1_absence` 204.5, and the plain count JSDM `m1_plain` 225.8 (first run; it has no count moves).
- 2 samples: `m2` 269.2, `m2_size_community` 268.9, `m2_size_fixed` 310.1.
- 3 samples: `m3` 375.8, `m3_no_interweave` 371.3, `m3_absence` 399.3, `m3_size_community` 374.6, `b3` 392.0, `b3_absence` 413.3, `m3_size_fixed` 439.7.
- 5 samples: `m5` 585.8, `m5_no_interweave` 581.9, `m5_absence` 629.6, `m5_size_community` 586.3, `m5_size_fixed` 711.2. The three `_size_fixed` arms ran with five or six fits sharing the 4 cores, which explains most of their extra time.
- The centring move costs nothing measurable: `m1`, `m3` and `m5` took 175.7, 375.8 and 585.8 s against 170.4, 376.9 and 588.4 in the first run.
- The shared model is cheaper than the plain count JSDM on the same data because it draws the count weights only at occupied cells (see the deviations below). Cost grows about linearly with the number of samples.

## Verdicts

The rules fixed on 5 December 2026: "fails" for a block whose 95% coverage over the 40 species is below 0.85, a mean occupancy error beyond 0.05, or an R-hat above 1.1 for `mu_b0` or for more than 2 of the 40 values of `tau`. Where the first run's verdict differs, it is given in brackets.

- `m1`: fails: intercepts coverage 0.82.
- `m2`: fails: intercepts coverage 0.82 (first run, under the fixed prior: passed; it now gets the community prior).
- `m3`: passes.
- `m5`: passes.
- `m1_no_interweave`: passes (first run: failed on intercepts coverage 0.82 and 3 values of `tau` with R-hat above 1.1).
- `m3_no_interweave`: passes, with 2 values of `tau` above 1.1 and the largest 1.76 (first run: failed with 7).
- `m5_no_interweave`: fails: 3 values of `tau` with R-hat above 1.1 (first run: 7).
- `m1_shift_none`: passes.
- `m1_shift_both`: passes.
- `m1_absence`: fails: intercepts coverage 0.33; `tau_0` coverage 0.70; log size coverage 0.82; occupied sites coverage 0.00; mean occupancy error -0.087.
- `m3_absence`: fails: intercepts coverage 0.80; occupied sites coverage 0.17.
- `m5_absence`: fails: intercepts coverage 0.82; occupied sites coverage 0.45.
- `b1`: fails: intercepts coverage 0.38; occupied sites coverage 0.07; mean occupancy error +0.135.
- `b3`: fails: intercepts coverage 0.68; occupied sites coverage 0.47.
- `b1_absence`: passes.
- `b3_absence`: passes.
- `m1_size_community`: passes.
- `m2_size_community`: fails: intercepts coverage 0.82.
- `m3_size_community`: passes.
- `m5_size_community`: passes (first run: failed on intercepts coverage 0.82).
- `m2_size_fixed`: passes.
- `m3_size_fixed`: passes.
- `m5_size_fixed`: passes.
- `m1_plain` has no verdict; it is there for cost, and was not rerun.

An intercept coverage of 0.82 against 0.85 is one species of 40, so the intercept changes between the runs in `m1_no_interweave` and `m5_size_community` are Monte Carlo noise around the threshold, and `m2` changed because it now gets the community prior. The changes in R-hat of the no-interweave arms are the centring move.

## What the run does not show

- One dataset from one seed for each of A and B, so every coverage is of 40 species or 80 coefficients from a single draw; a coverage of 0.82 against 0.85 is one species.
- No spatial field.
- Two true sizes only, 0.8 and 3.
- The truth's occupancy and abundance rise together exactly as the model assumes (`tau` positive, the same predictor). The hard dataset below tests the model where they do not.
- Dataset B's counts are zero-truncated at occupied sites by construction, which favours "absence" as much as dataset A favours "mixed". Neither shows how the two behave when the count distribution itself is wrong.
- The machine was a cloud container, not the laptop of the earlier reports, so the times are not comparable with theirs.

## Answers

- **Is the scale of the predictor identified at one sample per site with the interweaving step (question 18)?** Yes, on this data. `tau` converges (largest R-hat 1.03), covers its truth for 38 of 40 species, and its interval is 0.38 to 0.64 of the prior's width outside the rarest band. Without the step it mixes badly at 3 and 5 samples even with the centring move, and the step is cheap, so it should stay on by default.
- **Which shift setting should be the default (question 19)?** "compensated", unchanged. The three settings give the same `mu_b0` here, and "none" mixes as well on this gentle data, but the compensated move costs about 10% and guards against the slow mixing of `mu_b0` that the shift moves were built for in the binary model. "both" costs more and adds nothing. The default in `read_count_moves()` is therefore not changed.
- **How much occupancy indeterminacy is there at 1, 3 and 5 samples per site?** At one sample, each species' number of occupied sites is uncertain by a median interval of 40 sites out of 250, and cell probabilities are off by 0.08 on average; the four rarest species are overestimated by about 32 sites. At three samples this falls to 11 sites and 0.05; at five, to 6 sites and 0.04. Most of the gain comes from the second and third samples.
- **Which setting of `zeros` should be the default?** "mixed", for Doug and Alex to decide. Each setting is exact when its own assumption holds and fails when it does not, so the question is which failure is worse. When present species often go uncounted, "absence" estimates the probability of being counted rather than occupancy; its error depends on effort and the number of samples, so estimates from different surveys are not comparable, and its zero-width intervals give no warning. When every present species is counted, "mixed" overestimates occupancy, but with wide intervals that show the uncertainty. The share of positive pairs with a zero sample (0.42 to 0.54 here) is a check users can run on their own data: when it is well above zero, "absence" is unlikely to suit it.

## Deviations from the plan

- The runs used a cloud container, 4 at a time, not the laptop with 5 at a time; there is no power state.
- The count weights of the shared model are drawn only at occupied cells with observed counts, in one call (commit "Draw count weights only at occupied cells"). At unoccupied cells they do not enter any conditional, so the chain is the same in law. It cut the time per iteration by more than half; without it, the 5-sample arms would have taken over two hours each.
- `read_size_prior()` was left as it was and a new reader, `read_size_prior_type()`, reads `listPriors$size_prior`, because `read_size_prior()` already returns the half-normal's scale and is used by stage 2.
- `count_occupancy_working_response()` gained an argument `m` for the geometric copies of the "absence" setting, so that one function serves both settings.
- The new trailing argument of `computeNewOutputs()` in C++ is `Rcpp::Nullable` with default `R_NilValue`, named `count`, because `compileAttributes()` cannot parse a default of `Rcpp::List::create()`.
- Test changes: the variation-partitioning test of Task 5 sums the Environmental, Spatial and Biotic columns, since the output also has a Total column; a dimension check uses `expect_equal` since one side is integer and the other double; the shared-predictor site WAIC test integrates on the log scale over -12 to 12, since the plan's integral overflowed.
- Two moves and one default not in the plan were added after the first run, at Doug's request: the centring move and `size_prior = "auto"` (both described below).

## Follow-up: the size prior on more seeds and at 2 samples per site

First run 13 December 2026, 13:25 to 15:05 UTC, after Doug proposed the community prior by default except at 1 sample per site; the seed fits were rerun with the centring move. `stage3-checks.R` gained `STAGE3_CHECKS_DATA_SEED`, which replaces the seed of dataset A, and the arms `m2` and `m2_size_community` (and, in the rerun, `m2_size_fixed`). The seed runs used data seeds 20261301, 20261302 and 20261303; the 2-sample arms used the original data.

- At 1 sample per site the community prior raises each species' estimated number of occupied sites on every dataset: by 4.9, 3.5, 4.8 and 4.8 sites on the four seeds (fixed +3.5, +7.5, +4.2 and +1.2; community +8.4, +11.0, +9.0 and +6.0). The mean occupancy error rises by 0.014 to 0.019 and the mean absolute error by 0.005 to 0.007. For the species in the two rarest bands the rise is 6.2 to 8.3 sites. Intercept coverage shows no consistent difference (0.80 to 0.93 under both). The first run gave the same picture (a rise of 4.1 to 4.7 sites).
- The size gains hold on every seed: for species with mean counts under 0.5, the mean error of the log size is +1.2 to +1.9 under the fixed prior and within 0.39 of zero under the community prior.
- With the centring move the largest R-hat of the intercepts in these 1-sample fits is 1.01 to 1.07, against 1.08 to 1.18 in the first run.
- By samples per site on the original data, the rise in each species' occupied sites from the community prior is +4.9 at 1, +0.6 at 2, +0.3 at 3 and +0.0 at 5 (first run +4.7, +0.8, +0.4 and +0.2). At 2 samples the mean occupancy error rises by 0.003 and the mean absolute error is unchanged.
- More samples per site, with the default size prior (fixed at 1 sample, community otherwise): the RMSE of each species' number of occupied sites is 17.5, 11.8, 6.5 and 4.7 at 1, 2, 3 and 5 samples; the mean absolute error of the occupancy probability is 0.082, 0.061, 0.048 and 0.042. Under the fixed prior throughout, the log-size error for species with mean counts of 0.1 to 0.5 is +1.37, +0.47, +0.23 and +0.17. Each extra sample also adds effort, so this measures more sampling, not replication at a fixed total effort.

## Follow-up: a harder dataset that breaks the model's assumptions

First run 13 December 2026, 13:53 to 15:39 UTC, by `dev/count-model/stage3-hard.R`, at Doug's request; rerun with the centring move. The script is `stage3-checks.R` with a different truth and nine arms, at 1 and 3 samples per site, crossing the two size priors with the two settings of `zeros`.

- The truth, from seed 20261214: 250 sites, 60 species, 3 samples per site, intercept mean -1.5 (bands of 5, 25, 25 and 5 species). Sizes drawn log-uniformly from 0.3 to 10 (realised 0.41 to 9.31). Abundance has its own coefficients on the two covariates (sd 0.5), an unobserved covariate (coefficients with sd 0.4) and `tau` uniform from 0 to 1.2, on top of the shared predictor. Occupancy has a smooth spatial field (range 0.3, species loadings with sd 0.7) that the model does not fit; the two latent factors can absorb part of it. So `tau` and `tau_0` have no true values here.
- 31.9% of cells are occupied; in the 3-sample data, 0.38 of the positive site and species pairs also have a zero sample.
- "mixed" still recovers each species' number of occupied sites: error +1.0 (RMSE 11.4, coverage 0.97) at 1 sample (`h1`, fixed prior) and -0.4 (RMSE 5.0, coverage 0.92) at 3 (`h3`, community prior), against +3.5 and +2.1 on the gentle data. The mean occupancy error is +0.003 and -0.003. The all-zero cells stay calibrated (at 1 sample: 0.046 predicted and 0.044 occupied, 0.151 and 0.130, 0.347 and 0.389, 0.564 and 0.516 in the four bins).
- "absence" fails harder than on the gentle data: the occupied sites are 19.1 too few per species at 1 sample (coverage 0.02) and 6.2 too few at 3 (coverage 0.23); the mean occupancy error is -0.077 at 1 sample. As on the gentle data, it is exact against the sites with a count. Under "absence" the size prior leaves occupancy unchanged (the same occupied sites and mean occupancy error), which is Alex's point: occupancy does not depend on the size.
- The community prior is harmful at 1 sample per site here. It pulls every log size down (mean error -1.37, -1.44, -0.72 and -0.57 by mean-count band, against +1.42, +0.19, -0.09 and -0.37 under the fixed prior), so it raises the occupied sites by 10.9 per species (+11.9 against +1.0) and the mean occupancy error to +0.046. A likely reason: the unobserved covariate makes the common species' counts more overdispersed than the truth's sizes say, and the community mean follows them down. In the first run it also left the intercepts unconverged (largest R-hat 1.42); with the centring move they converge (1.08). At 3 samples the two priors give the same occupancy (-0.9 sites under the fixed prior in `h3_size_fixed`, -0.4 under the community prior in `h3`, coverage 0.92 under both), and the community prior gets the rarest band's size right (-0.10 against +1.92) but the next band's worse (-0.64 against -0.30).
- The occupancy coefficients absorb the abundance's own effects. Their coverage is 0.49 to 0.68 in every arm, and the error of each occupancy coefficient rises with the abundance-only coefficient on the same covariate (estimated from the truth's abundance terms): slope 0.57 at 1 sample and 0.58 at 3, correlation 0.65 and 0.64. `tau` is overestimated (posterior mean 0.93 and 0.96 against a true mean of 0.61). The cell-level coverage of the occupancy probability is 0.69 and 0.57. The shared predictor has nowhere else to put a covariate effect on abundance alone, so it puts part of it in occupancy. The number of occupied sites survives, but covariate effects on occupancy are not to be trusted when abundance has its own drivers. The centring move changed none of this.
- The log size is underestimated in the common bands (about -0.4 above a mean count of 1.5), as the unobserved covariate's extra variance goes into the size.
- Mixing with the interweaving and centring steps: at 1 sample the largest R-hat of `tau` is 1.05, of the coefficients 1.04 (first run 1.04 and 1.14). At 3 samples under the community prior, one species in the 10 to 49 band has `tau` and `tau_0` at R-hat 1.35 with effective sample sizes over 800: each chain mixes well but the two settle in different places, which a longer run would not fix. The same species shows it in the first run's community-prior arm (1.33). The largest R-hat of the coefficients at 3 samples is 1.12 (first run 1.25). Acceptance median 0.44.
- Missed species per plot: at 1 sample the truth is 4.59; the model's error +0.23 (correlation 0.64), Chao1's -3.13.
- Cost: 235 to 241 s per 1,000 iterations at 1 sample and 527 to 567 at 3 (646 for `h3_size_fixed`, which ran with more fits sharing the cores).

## Answers after the follow-ups

- **Size prior.** Doug's rule, the fixed prior at 1 sample per site and the community prior otherwise, is supported, and is now the default (`size_prior = "auto"`). At 1 sample the community prior costs occupancy on all four gentle datasets and badly on the hard one. At 2 or more samples it costs at most one occupied site per species on the gentle data and nothing on the hard one, and it recovers the sizes of the rarest species. Sites with different numbers of samples are handled by the median per site.
- **`zeros`.** The hard dataset strengthens the case for "mixed" as the default: when the model is wrong in other ways, "mixed" still recovers the number of occupied sites, and "absence" undercounts it by more than on the gentle data.
- **A new limitation.** When abundance has drivers of its own, the shared-predictor model puts about 0.6 of each such effect into the occupancy coefficient. Giving the count part its own covariates would address this; it is not in the stage 3 plan.

## Follow-up: the centring move

Run 13 December 2026, 18:00 to 19:05 UTC, at Doug's request, after the first run showed `tau_0` and `tau` of the commonest species mixing slowly. For a species whose predictor is far from zero at every site, the counts fix `tau_0 + tau * eta` but hardly separate the intercept from `tau_0`, which leaves a long ridge between them. Centring the count part on the intercept (`tau_0' = tau_0 + tau * b0`) would remove it, but needs a different coefficient update. The same effect comes from a move along the ridge: for each species, raise the intercept and the predictor by `d` and lower `tau_0` by `tau * d`, which leaves the expected counts where present unchanged (`count_centre_step()` in `R/count_moves.R`). It is exact, with the occupancy state summed out, and changes neither the model nor its priors. Its log ratio is tested against the joint density.

Four arms of the first run were refitted with the move: `m3_centre`, `m5_centre`, `m5_absence_centre` and `b3_absence_centre` in `stage3-checks.R`. For each, without and then with the move:

- `m3`: for the 4 commonest species, largest R-hat of `tau_0` 1.23 and 1.02, of `tau` 1.18 and 1.02; smallest effective sample size of `tau_0` 15 and 339, of `tau` 32 and 307, of the intercept 219 and 761. Over all 40 species, the median effective sample size of `tau_0` 375 and 955, of the intercepts 597 and 1,076.
- `m5`: R-hat of `tau_0` 1.11 and 1.01, of `tau` 1.04 and 1.01; effective sample size of `tau_0` 12 and 294, of `tau` 27 and 311, of the intercept 196 and 604.
- `m5_absence`: R-hat of `tau_0` 1.92 and 1.01, of `tau` 1.51 and 1.01; effective sample size of `tau_0` 21 and 245, of `tau` 64 and 238.
- `b3_absence`: R-hat of `tau_0` 1.26 and 1.02, of `tau` 1.19 and 1.03; effective sample size of `tau_0` 21 and 297, of `tau` 69 and 281.
- With the move, no value of `tau_0` or `tau` in any of the four arms has an R-hat above 1.1. The acceptance rate is 0.43 to 0.44, and the time per iteration is unchanged (within 0.3%). The coverage of the intercepts is the same in three arms (0.88, 0.88 and 0.82) and 0.90 against 0.93 in `b3_absence`, one species.
- The move is now on by default (`MCMCparams$count_centre = TRUE`); `FALSE` switches it off. The whole report was then rerun with it. Over every arm of dataset A and B with the interweaving step, the number of `tau_0` values with R-hat above 1.1 fell from up to 5 per arm (18 in all) to none, and the smallest effective sample size of `tau_0` per arm rose from 9 to 79 to 151 to 345.

## Follow-up: why the rarest species' occupancy is overestimated

Run 14 December 2026, 00:27 to 01:50 UTC, at Doug's request, with the centring move on. Seven arms were added to `stage3-checks.R`, all on dataset A: `m1_sb2` and `m3_sb2` set the prior sd of the occupancy intercepts, `sigma_b0`, to 2 instead of 1; `m3_occ`, `m5_occ` and `m3_occ_sb2` fit the occupancy model without the count part, to the same samples cut to detections (`occ_only`); `m1_t0sd1` and `m3_t0sd1` set the prior sd of `tau_0` to 1 instead of 2. Their summaries are in the project files folder `stage3-checks/rare/`.

The four species of the rarest band have true intercepts of -4.31, -4.02, -3.30 and -3.17, and are truly occupied at 3, 9, 11 and 17 sites. Results for them (intercept error, coverage, error in occupied sites) and for all 40 species (RMSE of the occupied sites):

- 1 sample, default (`m1`): intercepts +1.64, coverage 0.25; occupied sites +32.2; all species RMSE 17.5.
- 1 sample, `sigma_b0 = 2` (`m1_sb2`): +0.77, coverage 1.00; +19.5; RMSE 15.8.
- 1 sample, `tau_0` sd 1 (`m1_t0sd1`): +1.18, coverage 0.25; +16.3; RMSE 13.5.
- 3 samples, default (`m3`): +1.02, coverage 0.50; +13.8; RMSE 6.5.
- 3 samples, `sigma_b0 = 2` (`m3_sb2`): +0.10, coverage 1.00; +3.1; RMSE 2.9. Intercepts over all species: RMSE 0.22 against 0.46, coverage 0.93 against 0.88.
- 3 samples, `tau_0` sd 1 (`m3_t0sd1`): +0.74, coverage 0.75; +6.7; RMSE 3.9.
- 3 samples, occupancy model without counts (`m3_occ`): -0.09, coverage 1.00; -1.1; RMSE 12.8, because it undercounts the other species (-9.0 sites in the 10 to 49 band, intercept coverage 0.65).
- 3 samples, occupancy model, `sigma_b0 = 2` (`m3_occ_sb2`): -1.10; -4.0; RMSE 13.1.
- 5 samples, default (`m5`): +0.93, coverage 0.75; +11.0; RMSE 4.7.
- 5 samples, occupancy model (`m5_occ`): -0.01, coverage 1.00; -0.6; RMSE 9.1, again undercounting the others (-7.1 sites in the 10 to 49 band).

Mixing stayed good in every new arm (largest R-hat of the intercepts 1.01 to 1.03, of `tau_0` 1.01 to 1.03).

- **The mechanism.** A species seen at a handful of sites can be explained either as rare and easily counted, or as commoner but seldom counted where present. The counts alone hardly separate the two (it is the ridge the centring move walks along). The intercept prior, Normal(`mu_b0`, 1), pulls the rarest species towards the community's mean (estimated -0.9 to -1.0), and the `tau_0` prior, `Normal(0, 2^2)`, lets their count scale fall far enough to make up for it: their `tau_0` is estimated at -1.6 to -3.5 against a truth of 0.1 to 1.2 in `m3`. Both priors are pulling the same way along the ridge.
- **Question 1: the simulation or real data?** Not the simulation as such. The true intercepts have a standard deviation of 1.56 around -1.05, so the rarest species sit 2 to 3.3 prior standard deviations below the community mean, where a prior sd of 1 shrinks them. Any community whose intercepts spread more widely than the prior (95% of baseline occupancies outside about 12% to 88%) will show it, and long-tailed metabarcoding communities usually do. The hard dataset, with a spread of 1.44, shows it too but more mildly: the rarest band's intercepts are +0.99 and +0.44 too high at 1 and 3 samples, and their occupied sites +13.1 and +1.5. One feature of the simulation may make it worse than real data: `tau_0` is drawn independently of the intercept, so the rarest species have the same count scale as the rest, and the fit has to move theirs a long way down to reach the prior's preferred occupancy.
- **Question 2: a wider intercept prior?** Yes, it is the strongest lever. `sigma_b0 = 2` removes the bias at 3 samples and halves the all-species occupancy error, and at 1 sample it halves the intercept bias and lifts intercept coverage from 0.82 to 0.93. With the centring move on it mixes about as well (smallest effective sample size of the intercepts 516 against 606 at 3 samples). A heavier-tailed prior was not tried; a wider normal already does it here.
- **Question 3: does the count part add to the pull?** Yes. The occupancy model without counts, with the same intercept prior, does not overestimate the rarest species (intercept error -0.09 at 3 samples, -0.01 at 5), because its detection intercept has a Normal(0, 1) prior that keeps detection from falling very low. The count model's `tau_0` prior is twice as wide, and narrowing it to sd 1 halves the rarest species' error in occupied sites at 3 samples (+13.8 to +6.7) and gives the best all-species occupancy at 1 sample. But the occupancy model without counts is not better overall: it ignores effort and abundance in detection, and undercounts the occupied sites of every other band, so its all-species RMSE is twice the count model's.
- **Recommendation.** For the shared count model, estimate `sigma_b0` from the data instead of fixing it at 1: an inverse-gamma prior on `sigma_b0^2`, drawn from its conjugate conditional like `mu_b0`, so that a widely spread community gets a wide prior and a narrow one keeps a narrow one. Until then, `sigma_b0 = 2` is the better default for count fits on this evidence. A community prior on `tau_0` (a shared mean and sd across species, like the community size prior) is the second change; it would stop a rare species' count scale from drifting where the data cannot place it. Neither should change the binary, occupancy or two-stage defaults: there a wider intercept prior overshoots (`m3_occ_sb2` puts the rarest species 1.1 too low) or, in two-stage fits, mixes worse (see `?runOccJSDM`). Both changes should be checked on the four seeds and the hard dataset before they become defaults.

## Follow-up: estimating `sigma_b0`

Run 14 December 2026, 06:00 to 09:22 UTC, at Doug's choice of the recommendation above. `listPriors$sigma_b0 = "estimate"` learns the spread of the occupancy intercepts: `sigma_b0^2` has an inverse-gamma prior (shape `sigma_b0_a` and rate `sigma_b0_b`, both 2), is drawn each iteration from its conjugate conditional given the intercepts and `mu_b0`, starts at 1, and every step that reads the intercept prior (the coefficient update, the shift moves and the centring move) reads the current value. It needs `b0_prior = "community"`, was the default of the shared count model from commit ccf0de5 while this comparison ran, and is stored in `sigma_b0_output`. Other models keep 1, and the six reference fits are unchanged.

The comparison: 1 and 3 samples per site on the four gentle datasets (seeds 20261205, 20261301, 20261302 and 20261303) and the hard dataset, each with `sigma_b0` estimated, fixed at 1 and fixed at 2; 30 fits, of which 23 are new (the arms without a `sigma_b0` setting estimated it at the time, and `m1_sb1`, `m3_sb1`, `h1_sb1`, `h3_sb1`, `h1_sb2` and `h3_sb2` were added; the others are from the rare-species follow-up). Summaries are in the project files folder `stage3-checks/sigma-b0/`, with the table `sigma-b0-comparison.txt`.

Means over the four gentle datasets, for fixed 1, estimated and fixed 2 in that order:

- 1 sample: intercept error of the rarest band +1.63, +1.27 and +0.72; intercept RMSE over all species 0.68, 0.59 and 0.46; intercept coverage 0.86, 0.94 and 0.97; occupied sites of the rarest band +33.4, +25.6 and +16.9; RMSE of occupied sites over all species 15.9, 14.0 and 12.1; mean absolute error of the occupancy probability 0.077, 0.073 and 0.069.
- 3 samples: rarest band +1.13, +0.73 and +0.32; intercept RMSE 0.48, 0.37 and 0.27; coverage 0.89, 0.96 and 0.96; occupied sites of the rarest band +18.6, +11.8 and +7.0; RMSE of occupied sites 8.5, 6.4 and 5.0; mean absolute error 0.049, 0.046 and 0.044.
- Hard dataset: rarest band +1.00, +0.72 and +0.36 at 1 sample and +0.45, +0.29 and +0.09 at 3; RMSE of occupied sites 11.3, 10.8 and 11.5 at 1 sample and 5.0, 4.7 and 4.5 at 3.

- **The estimate falls short of the truth.** Its posterior mean is 1.05 to 1.66 against a true spread of 1.41 to 1.72 in every fit, with the truth inside its 95% interval in 9 of 10. The data barely place the rarest species, so their draws stay near the community mean and the spread learned from them is narrow. On seed 20261302 at 1 sample it came out at 1.05 and helped hardly at all (rarest band +1.78 against +1.80 under 1). Its own mixing is good (R-hat at most 1.006, effective sample size 740 to 2,000).
- **A fixed 2 is better on every dataset at both settings**, on the rarest band and on the all-species intercept RMSE. It did not overshoot in any count fit: the rarest band's intercept error stays positive (+0.09 to +0.98) and coverage is 0.90 to 1.00. It costs a little mixing at 1 sample: on seed 20261303 the largest R-hat of the intercepts is 1.105 and of `tau_0` and `tau` 1.10, against 1.03 estimated; elsewhere at most 1.05 for the intercepts.
- **What 2 does not fix.** At 1 sample the rarest band is still too high by about 17 occupied sites on average, and the all-species RMSE improves by only a fifth. The narrower `tau_0` prior of the rare-species follow-up helped more there on the original data (RMSE 13.5), so the two changes may be worth combining.
- **Decision.** Doug chose (14 December 2026) `sigma_b0 = 2` as the default of the shared count model, with `"estimate"` kept as an option. Other models keep 1.

## Follow-up: `sigma_b0 = 2` with a narrower `tau_0` prior

Run 14 December 2026, 14:00 to 15:20 UTC, at Doug's request. Ten fits, `sigma_b0 = 2` with `count_tau0_sd = 1` (`m1_sb2_t0sd1`, `m3_sb2_t0sd1`, `h1_sb2_t0sd1` and `h3_sb2_t0sd1`), at 1 and 3 samples per site on the same five datasets, compared with `sigma_b0 = 2` alone from the previous section. Summaries and the table `combined-comparison.txt` are in the project files folder `stage3-checks/sigma-b0-tau0/`.

Means over the four gentle datasets, `sigma_b0 = 2` alone and then combined:

- 1 sample: intercept error of the rarest band +0.72 and +0.33; intercept RMSE 0.46 and 0.39; coverage 0.97 and 0.96; occupied sites of the rarest band +16.9 and +7.1; RMSE of occupied sites 12.1 and 10.1; mean absolute error of the occupancy probability 0.069 and 0.065; largest R-hat of the intercepts 1.05 and 1.03.
- 3 samples: rarest band +0.32 and +0.08; intercept RMSE 0.27 and 0.24; coverage 0.96 in both; occupied sites of the rarest band +7.0 and +2.8; RMSE of occupied sites 5.0 and 3.5; mean absolute error 0.044 and 0.042.
- Hard dataset: rarest band +0.36 and +0.31 at 1 sample, +0.09 and +0.05 at 3; RMSE of occupied sites 11.5 and 10.7 at 1 sample, 4.5 and 4.4 at 3; intercept coverage at 3 samples 0.92 and 0.87.

- The combination is better than `sigma_b0 = 2` alone on every gentle dataset at both settings, and at least as good on the hard one. It also recovers `tau_0` better: its RMSE falls from 0.30 to 0.81 to 0.25 to 0.54, mostly in the rarest band, while the species with the largest true `tau_0` (above 1.8, up to 2.97) move by at most 0.17 more than under sd 2.
- **The catch.** `tau_0` is the log expected count per unit of effort at a predictor of zero, so its scale depends on the units of the effort offset and on how abundant the organisms are. A fixed prior Normal(0, 1) suits these simulations, where the true `tau_0` has mean 1 and sd 0.75, but would squeeze `tau_0` on data whose count scale sits far from zero, for example effort in different units or very abundant organisms. A community prior on `tau_0`, with its mean and sd learned from all species like the community size prior, would give the same help to rare species without fixing the scale.

## Follow-up: a community prior on `tau_0`

Run 14 December 2026, 20:55 to 22:15 UTC, at Doug's choice. `listPriors$count_tau0_prior = "community"` (commit 588ced7, off by default) gives every species' `tau_0` the prior Normal(m, s^2), with m (hyperprior Normal(0, 5^2)) and s^2 (inverse-gamma with shape 2 and scale 1, as for the community size prior) drawn each iteration from their conjugate conditionals; the tau draw, the centring move and the compensated shift read the current values. Ten fits with `sigma_b0 = 2` (`m1_sb2_t0c`, `m3_sb2_t0c`, `h1_sb2_t0c` and `h3_sb2_t0c`) on the same five datasets. Summaries and the table `community-comparison.txt` are in the project files folder `stage3-checks/tau0-community/`.

Means over the four gentle datasets, for `tau_0` fixed with sd 2 (the default), fixed with sd 1, and community, all with `sigma_b0 = 2`:

- 1 sample: intercept error of the rarest band +0.72, +0.33 and +0.03; intercept RMSE 0.46, 0.39 and 0.38; intercept coverage 0.97, 0.96 and 0.93; occupied sites of the rarest band +16.9, +7.1 and +2.1; occupied sites over all species +2.0, +1.0 and -2.5; RMSE of occupied sites 12.1, 10.1 and 10.4; mean absolute error of the occupancy probability 0.069, 0.065 and 0.064; `tau_0` RMSE 0.66, 0.47 and 0.43; largest R-hat of the intercepts 1.05, 1.03 and 1.02.
- 3 samples: rarest band +0.32, +0.08 and -0.04; intercept RMSE 0.27, 0.24 and 0.24; coverage 0.96 in all three; occupied sites of the rarest band +7.0, +2.8 and +1.4; over all species +1.6, +1.0 and +0.5; RMSE of occupied sites 5.0, 3.5 and 2.9; mean absolute error 0.044, 0.042 and 0.042; `tau_0` RMSE 0.52, 0.34 and 0.26.
- Hard dataset: rarest band +0.36, +0.31 and +0.04 at 1 sample, +0.09, +0.05 and +0.02 at 3; RMSE of occupied sites 11.5, 10.7 and 10.9 at 1 sample, 4.5, 4.4 and 4.5 at 3; occupied sites over all species +1.0, +1.6 and -2.6 at 1 sample; largest R-hat of `tau_0` and `tau` at 3 samples 1.28, 1.03 and 1.11.

- At 3 samples the community prior is the best of the three on every measure that differs, and it learns the count scale from the data instead of fixing it in the units of the effort offset.
- At 1 sample it removes the rarest species' bias entirely, but tips the other species slightly the other way: over all species the occupied sites are 2.5 too few on average (the 10 to 49 band 2.0 too few), against 1.0 too many under sd 1, and intercept coverage is 0.93. Its RMSE of occupied sites is close to sd 1's (10.4 against 10.1) and better than the default's (12.1).
- **Decision.** Doug chose (14 December 2026) `count_tau0_prior = "community"` as the default of the shared count model: it is as good as the fixed sd 1 prior at 1 sample and better at 3, and does not depend on the effort units. `count_tau0_prior = "fixed"`, or a value of `count_tau0_sd`, gives the fixed prior.
