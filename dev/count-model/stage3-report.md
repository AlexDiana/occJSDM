# Count model stage 3: the shared-predictor model at 1, 3 and 5 samples per site

Run 13 December 2026, 09:48 to 12:48 UTC, by `dev/count-model/stage3-checks.R`, 19 arms (the 16 of Task 14 and the 3 of Task 15). Each arm's log and summary, and the report log, were kept in the session scratchpad and copied to the project files folder `stage3-checks/`; they are not in the repository.

## Summary

- The interweaving step is needed and it works. With it, `tau`, the intercepts and the coefficients converge at 1, 3 and 5 samples per site (largest R-hat of `tau` 1.05, 1.18 and 1.05); without it they do not (1.32, 5.29 and 7.44), and the failure grows with the number of samples. The step costs about 2% of the run time and its acceptance rate sits at the 0.44 target in every arm.
- The scale of the predictor is identified at one sample per site with the interweaving step (question 18): the 95% interval of `tau` is 0.39 to 0.66 of the prior's width outside the rarest band, and `tau` covers its truth for 39 of 40 species.
- The three shift settings give the same `mu_b0` at one sample per site (posterior means -0.88 to -0.90, R-hat 1.00 to 1.02, effective sample size 958 to 1,310). "both" costs 27% more time than "none". The default stays "compensated" (question 19); see the answer below.
- Occupancy indeterminacy falls steeply from 1 to 3 samples per site and little after: the mean absolute error of the occupancy probability over cells is 0.082, 0.048 and 0.042, and the RMSE of each species' number of occupied sites is 17.6, 6.3 and 4.8 sites. There is no overall bias at any setting. The 4 rarest species (under 10 sites with a count) are overestimated at every setting, by 33, 13 and 11 occupied sites, because their intercepts are pulled up towards the community's.
- The expected number of species missed per plot is far closer to the truth than Chao1: at one sample per site the truth is 3.30, the model's error +0.57 and Chao1's -2.19.
- `zeros = "absence"` estimates the probability that a species is present and counted at least once, not occupancy. On data where occupied sites often give only zeros (dataset A), it undercounts each species' occupied sites by 21, 5 and 2 at 1, 3 and 5 samples, with zero-width intervals, and fails coverage in every arm. On dataset B, where every present species is counted, it is exact and "mixed" fails. The recommendation below is to keep "mixed" as the default; the choice is Doug's and Alex's.
- The community prior on the log size recovers the sizes of the rarest species, which the fixed prior does not: for species with a mean count under 0.1 the mean error of the log size falls from between +1.4 and +2.0 to between -0.22 and -0.08, at every number of samples. It does not improve the number of occupied sites of rare species, and at one sample per site it makes it worse (error +17.9 sites against +10.6).
- Verdicts: `m3`, `m5`, both shift variants, `b1_absence`, `b3_absence`, `m1_size_community` and `m3_size_community` pass every rule. `m1` and `m5_size_community` fail only on intercept coverage (0.82), from the rarest band. The no-interweave arms fail on R-hat of `tau`. The "absence" arms on dataset A, and the "mixed" arms on dataset B, fail on the coverage of occupied sites, as the comparison expects.
- The zero check flags no species in any shared-predictor arm; it flags 2 in the plain count JSDM fitted to the same 1-sample data.
- Two follow-ups at the end of this report (three more seeds and a 2-sample pair, then a harder dataset that breaks the model's assumptions) support the fixed size prior at 1 sample per site and the community prior otherwise, strengthen the case for `zeros = "mixed"`, and find that occupancy coefficients absorb part of any covariate effect on abundance alone. A third follow-up adds a centring move, now on by default, which makes `tau_0` and `tau` of the commonest species converge at no cost.

## Setup

- Machine: a cloud container with 4 cores, R 4.3.3, the reference BLAS. There is no power state to record (no `pmset`). Up to 4 arms ran at once, one per core, and nothing else was running except, in the last hour, the test suite of Task 16 and the report on partial results. Times are therefore comparable with each other but not with the stage 2 report's laptop times.
- Data as the plan describes, built from seed 20261205: 250 sites, 40 species, 5 samples per site, effort uniform on 0.5 to 2 per sample, two standardised covariates, two latent factors, no spatial field. The 1- and 3-sample data are each site's first sample and first three. Dataset B is built from seed 20261213, separately for 1 and 3 samples per site.
- The intercept mean of -1 was kept: the rarity bands have 4, 16, 16 and 4 species at the full settings, so no change was needed.
- 33.7% of cells are truly occupied. The share of site and species pairs with a positive count that also have a zero sample is 0.42 in the 3-sample data, 0.54 in the 5-sample data and 0.45 in dataset B's 3-sample data.
- Each arm: 2 chains of 3,000 burn-in and 3,000 further iterations, every third kept, `n_factors = 2`, `ncores = 1`, seed 20261205 plus the arm's position.
- R-hat throughout is the classic statistic that `returnConvergenceDiagnostics()` gives on this branch; pull request 55 (rank-normalised) has not merged.

## Recovery and coverage by rarity band

Errors are posterior mean minus truth; coverage is of the central 95% interval; width is its median width.

- Intercepts, all 40 species: RMSE 0.72, 0.46 and 0.41 at 1, 3 and 5 samples; coverage 0.82, 0.88 and 0.88.
  - Under 10: error +1.67, +0.97 and +0.94; coverage 0.25, 0.50 and 0.75. These are the misses that fail `m1`.
  - 10 to 49: error +0.17, +0.09 and +0.01; coverage 0.94, 1.00 and 1.00.
  - 50 to 149: error -0.12, -0.05 and -0.04; coverage 0.81, 0.81 and 0.75.
  - 150 and over: error -0.27, -0.23 and -0.22; coverage 1.00 in all three.
- Coefficients, 80 in all: RMSE 0.22, 0.16 and 0.14; coverage 0.90, 0.94 and 0.95; no band below 0.84.
- `tau_0`: RMSE 0.88, 0.65 and 0.50; coverage 0.90, 0.93 and 0.95. The rarest band is pulled down (error -1.86, -1.30 and -1.10) but covered.
- `tau`: RMSE 0.31, 0.21 and 0.22; coverage 0.97, 0.95 and 0.97. The error is positive in every band (+0.18, +0.12 and +0.12 over all species).
- Log size: RMSE 1.27, 0.61 and 0.53; coverage 0.88, 0.95 and 0.93.
  - Under 10: error +2.11, +1.55 and +1.39, with intervals about 8 units wide.
  - 10 to 49: error +1.16, +0.22 and +0.15. Three samples per site recover sizes that one sample does not.
  - 150 and over: error within 0.05; coverage 0.75, 0.75 and 0.50 of 4 species, with intervals 0.2 to 0.6 wide.

## Occupancy

- Occupancy probability over all cells: mean error +0.009, +0.002 and -0.001; mean absolute error 0.082, 0.048 and 0.042; coverage 0.88, 0.92 and 0.91.
- Number of occupied sites per species, all species: error +3.6, +1.9 and +1.1; RMSE 17.6, 6.3 and 4.8; coverage 0.90, 0.95 and 1.00; median width 36.5, 11 and 5 sites.
  - Under 10: error +32.6, +12.6 and +10.8; coverage 0.25, 0.75 and 1.00.
  - 10 to 49: error +5.1, +2.1 and +0.1.
  - 50 to 149: error -3.9, -0.6 and +0.0.
  - 150 and over: error -2.2, +0.0 and +0.1.

## The all-zero cells

Posterior probability of presence at cells with no positive count, in bins; the share truly occupied should match the mean probability.

- `m1`, 7,457 cells: 0 to 0.1, 3,432 cells, mean 0.054, truly occupied 0.061; 0.1 to 0.25, 3,217 cells, mean 0.162, truly 0.130; 0.25 to 0.5, 792 cells, mean 0.316, truly 0.237; 0.5 to 0.75, 16 cells, mean 0.558, truly 0.438; none above 0.75.
- `m3`, 6,842 cells: 6,048 cells at mean 0.027 (truly 0.021); 756 at 0.146 (truly 0.097); 38 at 0.275 (truly 0.184).
- `m5`, 6,726 cells: 6,444 at 0.016 (truly 0.011); 281 at 0.134 (truly 0.071); 1 at 0.284.
- The probabilities are well ordered and slightly high above 0.1, which matches the overestimated occupancy of the rarest species.

## How far the data move `tau` and `tau_0`

Median interval width as a share of the prior's, by band (under 10, 10 to 49, 50 to 149, 150 and over).

- `m1`: `tau` 0.96, 0.66, 0.44 and 0.39; `tau_0` 0.59, 0.33, 0.15 and 0.14.
- `m3`: `tau` 0.90, 0.38, 0.29 and 0.38; `tau_0` 0.61, 0.15, 0.08 and 0.12.
- `m5`: `tau` 0.83, 0.30, 0.27 and 0.38; `tau_0` 0.51, 0.12, 0.07 and 0.12.
- For the rarest species `tau` is set by its prior at every number of samples.

## Sizes set by the prior

- `returnSizeSummary()` flags 20, 4 and 4 of 40 species at 1, 3 and 5 samples per site (default settings); 18 to 20 in every 1-sample arm of dataset A; 11 and 13 in `b1` and `b1_absence`; 3 in `b3` and `b3_absence`; 5 in the plain count JSDM `m1_plain`. The flag is off under the community prior.

## Missed species per plot

- `m1`: true mean 3.30; the model's error +0.57, RMSE 1.79, correlation with the truth 0.53; Chao1's error -2.19, RMSE 3.46, correlation 0.10.
- `m3`: true mean 0.84; model +0.30, RMSE 0.91, correlation 0.31; Chao1 -0.65, RMSE 1.23, correlation -0.01.
- `m5`: true mean 0.38; model +0.18, RMSE 0.61, correlation 0.22; Chao1 -0.30, RMSE 0.73, correlation 0.01.

## The interweaving step

Minimum and median effective sample size, and the largest R-hat.

- `m1`: `tau` 117, 648, 1.05; intercepts 63, 335, 1.05; coefficients 127, 778, 1.02; acceptance median 0.44 (0.38 to 0.48).
- `m1_no_interweave`: `tau` 21, 289, 1.32; intercepts 43, 181, 1.21; coefficients 17, 401, 1.30.
- `m3`: `tau` 32, 759, 1.18; intercepts 118, 597, 1.04; coefficients 38, 553, 1.20; acceptance median 0.44 (0.38 to 0.50).
- `m3_no_interweave`: `tau` 10, 265, 5.29; intercepts 14, 376, 2.80; coefficients 15, 280, 5.90.
- `m5`: `tau` 27, 622, 1.05; intercepts 123, 622, 1.03; coefficients 27, 391, 1.09; acceptance median 0.44 (0.40 to 0.51).
- `m5_no_interweave`: `tau` 10, 210, 7.44; intercepts 19, 372, 2.47; coefficients 14, 252, 6.44.
- Cost with and without the step: 170.4 and 166.7 s per 1,000 iterations at 1 sample, 376.9 and 371.4 at 3, 588.4 and 584.0 at 5.
- Even with the step, the slowest-mixing parameters are `tau_0` and `tau` of the commonest species. In every arm with an R-hat of `tau_0` or `tau` above 1.1, all such values but 3 (in `b1`) belong to species in the 150-and-over band, with the largest 1.92 (`tau_0`, one species in `m5_absence`). For a species present almost everywhere, the predictor varies little and far from 0, so `tau_0` and `tau` are strongly correlated. Centring the predictor in the count part would likely remove this; it was not tried.

## The shift moves (1 sample per site)

- "none": `mu_b0` effective sample size 1,182, R-hat 1.015, mean -0.880, interval -1.211 to -0.549; 154.5 s per 1,000 iterations.
- "compensated" (`m1`): 958, R-hat 1.001, mean -0.890, interval -1.222 to -0.541; acceptance of the kept iterations 0.47 and 0.43 in the two chains; 170.4 s.
- "both": 1,310, R-hat 1.013, mean -0.902, interval -1.235 to -0.547; compensated acceptance 0.43 and 0.45, recompute 0.42 and 0.45; 196.3 s.

## The zero check

- No species has `p_more_zeros` below 0.025 or above 0.975 in any of the 18 shared-predictor arms. The plain count JSDM on the 1-sample data flags 2, as expected: it has no occupancy part to produce the extra zeros of unoccupied sites.

## Zeros as absences

For each fit: the occupancy probability against the true occupancy and against the truth's probability of counting the species at least once at the data's effort; the number of occupied sites per species against the truly occupied and against the sites with a count; the mixing of the intercepts and `tau`; the missed species per plot.

- Dataset A, 1 sample per site.
  - "mixed" (`m1`): occupancy error +0.009, coverage 0.88 against the truth; +0.091, coverage 0.62 against the probability of counting; median width 0.34. Occupied sites: error +3.6, coverage 0.90 against the truth; +24.2, coverage 0.05 against the sites with a count. Missed species error +0.57.
  - "absence" (`m1_absence`): occupancy error -0.087, coverage 0.69 against the truth; -0.005, coverage 0.84 against the probability of counting; width 0.22. Occupied sites: error -20.6, coverage 0.00 against the truth (every band); exact against the sites with a count, with width 0. Missed species error -3.30, since it predicts none. Intercepts: effective sample size minimum 345, median 1,165, R-hat at most 1.01.
- Dataset A, 3 samples per site.
  - "mixed" (`m3`): occupancy +0.002, coverage 0.92 against the truth; +0.024, 0.78 against counting. Occupied sites +1.9, coverage 0.95 against the truth; +7.1, 0.55 against the sites with a count.
  - "absence" (`m3_absence`): occupancy -0.026, coverage 0.90 against the truth; -0.004, 0.88 against counting. Occupied sites -5.3, coverage 0.17 against the truth (-4.5, -6.7, -5.3 and -0.3 by band). Missed species error -0.84.
- Dataset A, 5 samples per site.
  - "mixed" (`m5`): occupancy -0.001, coverage 0.91; +0.009, 0.82 against counting. Occupied sites +1.1, coverage 1.00; +3.5, 0.80 against the sites with a count.
  - "absence" (`m5_absence`): occupancy -0.015, coverage 0.92; -0.005, 0.89 against counting. Occupied sites -2.4, coverage 0.45 against the truth. Missed species error -0.38. One `tau_0` of a common species has R-hat 1.92.
- Dataset B, where every present species is counted, so the two targets coincide.
  - `b1`, "mixed": occupancy +0.134, coverage 0.58; occupied sites +35.0, coverage 0.05 (+57, +42, +29 and +6 by band); missed species +5.6 against a truth of 0; intercept R-hat up to 1.18.
  - `b1_absence`: occupancy -0.005, coverage 0.94; occupied sites exact; intercept R-hat at most 1.01.
  - `b3`, "mixed": occupancy +0.038, coverage 0.78; occupied sites +10.9, coverage 0.47; missed species +1.7.
  - `b3_absence`: occupancy -0.005, coverage 0.94; occupied sites exact.
  - Dataset B's counts at occupied sites are zero-truncated by construction, so "mixed", which expects negative binomial zeros at occupied sites, is misspecified there in the opposite direction to "absence" on dataset A.
- Cost: "absence" costs 0 to 7% more than "mixed" (170.7 against 170.4 s at 1 sample, 397.1 against 376.9 at 3, 631.7 against 588.4 at 5).

## A community prior on the log size

Log size error and coverage by mean-count band (under 0.1, 0.1 to 0.5, 0.5 to 1.5, 1.5 and over), then the error and coverage of the number of occupied sites for species in the two rarest bands.

- 1 sample, fixed prior (`m1`): +1.96 (0.67), +1.43 (1.00), +1.32 (0.86), +0.07 (0.82); occupied sites +10.6, coverage 0.85.
- 1 sample, community prior: -0.22 (1.00), +0.04 (1.00), +0.18 (1.00), -0.03 (0.88); occupied sites +17.9, coverage 0.80.
- 3 samples, fixed: +1.55 (1.00), +0.24 (0.92), +0.25 (1.00), +0.00 (0.94); occupied sites +4.2, coverage 0.90.
- 3 samples, community: -0.08 (1.00), +0.05 (1.00), +0.17 (1.00), -0.01 (0.88); occupied sites +5.0, coverage 0.90.
- 5 samples, fixed: +1.39 (1.00), +0.18 (0.92), +0.17 (1.00), -0.02 (0.88); occupied sites +2.2, coverage 1.00.
- 5 samples, community: -0.10 (1.00), +0.06 (1.00), +0.12 (1.00), -0.03 (0.94); occupied sites +2.6, coverage 1.00.
- The community prior serves the sizes of rare species better at every number of samples. It does not serve their occupancy better: at one sample it adds about 7 occupied sites to an already positive error, and at 3 and 5 samples the difference is under one site. This answers Alex's point of 12 December 2026 on pull request 54 for this dataset: at one sample per site, the occupancy of rare species moves with the prior on the size, by about 7 of 250 sites; at 3 or more samples it barely moves.

## Cost

Seconds per 1,000 iterations of both chains, one core each, four arms at a time.

- 1 sample: `m1` 170.4, `m1_no_interweave` 166.7, `m1_shift_none` 154.5, `m1_shift_both` 196.3, `m1_absence` 170.7, `m1_size_community` 162.4, `b1` 204.5, `b1_absence` 201.0, and the plain count JSDM `m1_plain` 225.8.
- 3 samples: `m3` 376.9, `m3_no_interweave` 371.4, `m3_absence` 397.1, `m3_size_community` 370.6, `b3` 395.6, `b3_absence` 411.2.
- 5 samples: `m5` 588.4, `m5_no_interweave` 584.0, `m5_absence` 631.7, `m5_size_community` 581.7.
- The shared model is cheaper than the plain count JSDM on the same data because it draws the count weights only at occupied cells (see the deviations below). Cost grows about linearly with the number of samples.

## Verdicts

The rules fixed on 5 December 2026: "fails" for a block whose 95% coverage over the 40 species is below 0.85, a mean occupancy error beyond 0.05, or an R-hat above 1.1 for `mu_b0` or for more than 2 of the 40 values of `tau`.

- `m1`: fails: intercepts coverage 0.82.
- `m3`: passes.
- `m5`: passes.
- `m1_no_interweave`: fails: intercepts coverage 0.82; 3 values of `tau` with R-hat above 1.1.
- `m3_no_interweave`: fails: 7 values of `tau` with R-hat above 1.1.
- `m5_no_interweave`: fails: 7 values of `tau` with R-hat above 1.1.
- `m1_shift_none`: passes.
- `m1_shift_both`: passes.
- `m1_absence`: fails: intercepts coverage 0.33; `tau_0` coverage 0.65; log size coverage 0.82; occupied sites coverage 0.00; mean occupancy error -0.087.
- `m3_absence`: fails: intercepts coverage 0.80; occupied sites coverage 0.17.
- `m5_absence`: fails: intercepts coverage 0.82; occupied sites coverage 0.45.
- `b1`: fails: intercepts coverage 0.40; occupied sites coverage 0.05; mean occupancy error +0.134.
- `b3`: fails: intercepts coverage 0.70; occupied sites coverage 0.47.
- `b1_absence`: passes.
- `b3_absence`: passes.
- `m1_size_community`: passes.
- `m3_size_community`: passes.
- `m5_size_community`: fails: intercepts coverage 0.82.
- `m1_plain` has no verdict; it is there for cost.

## What the run does not show

- One dataset from one seed for each of A and B, so every coverage is of 40 species or 80 coefficients from a single draw; a coverage of 0.82 against 0.85 is one species.
- No spatial field.
- Two true sizes only, 0.8 and 3.
- The truth's occupancy and abundance rise together exactly as the model assumes (`tau` positive, the same predictor). Real data where they do not would test the model harder.
- Dataset B's counts are zero-truncated at occupied sites by construction, which favours "absence" as much as dataset A favours "mixed". Neither shows how the two behave when the count distribution itself is wrong.
- The machine was a cloud container, not the laptop of the earlier reports, so the times are not comparable with theirs.

## Answers

- **Is the scale of the predictor identified at one sample per site with the interweaving step (question 18)?** Yes, on this data. `tau` converges (largest R-hat 1.05), covers its truth for 39 of 40 species, and its interval is 0.39 to 0.66 of the prior's width outside the rarest band. Without the step it does not converge, and the step is cheap, so it should stay on by default.
- **Which shift setting should be the default (question 19)?** "compensated", unchanged. The three settings give the same `mu_b0` here, and "none" mixes as well on this gentle data, but the compensated move costs about 10% and guards against the slow mixing of `mu_b0` that the shift moves were built for in the binary model. "both" costs more and adds nothing. The default in `read_count_moves()` is therefore not changed.
- **How much occupancy indeterminacy is there at 1, 3 and 5 samples per site?** At one sample, each species' number of occupied sites is uncertain by a median interval of 36 sites out of 250, and cell probabilities are off by 0.08 on average; the four rarest species are overestimated by about 33 sites. At three samples this falls to 11 sites and 0.05; at five, to 5 sites and 0.04. Most of the gain comes from the second and third samples.
- **Which setting of `zeros` should be the default?** "mixed", for Doug and Alex to decide. Each setting is exact when its own assumption holds and fails when it does not, so the question is which failure is worse. When present species often go uncounted, "absence" estimates the probability of being counted rather than occupancy; its error depends on effort and the number of samples, so estimates from different surveys are not comparable, and its zero-width intervals give no warning. When every present species is counted, "mixed" overestimates occupancy, but with wide intervals that show the uncertainty. The share of positive pairs with a zero sample (0.42 to 0.54 here) is a check users can run on their own data: when it is well above zero, "absence" is unlikely to suit it.

## Deviations from the plan

- The runs used a cloud container, 4 at a time, not the laptop with 5 at a time; there is no power state.
- The count weights of the shared model are drawn only at occupied cells with observed counts, in one call (commit "Draw count weights only at occupied cells"). At unoccupied cells they do not enter any conditional, so the chain is the same in law. It cut the time per iteration by more than half; without it, the 5-sample arms would have taken over two hours each.
- `read_size_prior()` was left as it was and a new reader, `read_size_prior_type()`, reads `listPriors$size_prior`, because `read_size_prior()` already returns the half-normal's scale and is used by stage 2.
- `count_occupancy_working_response()` gained an argument `m` for the geometric copies of the "absence" setting, so that one function serves both settings.
- The new trailing argument of `computeNewOutputs()` in C++ is `Rcpp::Nullable` with default `R_NilValue`, named `count`, because `compileAttributes()` cannot parse a default of `Rcpp::List::create()`.
- Test changes: the variation-partitioning test of Task 5 sums the Environmental, Spatial and Biotic columns, since the output also has a Total column; a dimension check uses `expect_equal` since one side is integer and the other double; the shared-predictor site WAIC test integrates on the log scale over -12 to 12, since the plan's integral overflowed.

## Follow-up: the size prior on more seeds and at 2 samples per site

Run 13 December 2026, 13:25 to 15:05 UTC, after Doug proposed the community prior by default except at 1 sample per site. `stage3-checks.R` gained `STAGE3_CHECKS_DATA_SEED`, which replaces the seed of dataset A, and two arms, `m2` and `m2_size_community`. The seed runs used data seeds 20261301, 20261302 and 20261303; the 2-sample pair used the original data. Six to eight fits shared the 4 cores, so their times are not comparable with the main run's.

- At 1 sample per site the community prior raises each species' estimated number of occupied sites on every dataset: by 4.7, 4.1, 4.7 and 4.7 sites on the four seeds (fixed +3.6, +7.4, +4.6 and +1.2; community +8.3, +11.5, +9.3 and +5.9). The mean occupancy error rises by 0.016 to 0.019 and the mean absolute error by 0.006 to 0.008. For the species in the two rarest bands the rise is 7.1 to 8.2 sites. Intercept coverage shows no consistent difference (0.80 to 0.93 under both).
- The size gains hold on every seed: for species with mean counts under 0.5, the mean error of the log size is +1.2 to +2.0 under the fixed prior and within 0.36 of zero under the community prior.
- The rise in occupied sites from the community prior, on the original data, by samples per site: +4.7 at 1, +0.8 at 2, +0.4 at 3 and +0.2 at 5. At 2 samples the mean occupancy error rises by 0.003 and the mean absolute error by 0.001.
- More samples per site, with the fixed prior: the RMSE of each species' number of occupied sites is 17.6, 11.0, 6.3 and 4.8 at 1, 2, 3 and 5 samples; the mean absolute error of the occupancy probability is 0.082, 0.060, 0.048 and 0.042; the log-size error for species with mean counts of 0.1 to 0.5 is +1.43, +0.47, +0.24 and +0.18. Each extra sample also adds effort, so this measures more sampling, not replication at a fixed total effort.

## Follow-up: a harder dataset that breaks the model's assumptions

Run 13 December 2026, 13:53 to 15:39 UTC, by `dev/count-model/stage3-hard.R`, at Doug's request. The script is `stage3-checks.R` with a different truth and eight arms, at 1 and 3 samples per site, crossing the two size priors with the two settings of `zeros`.

- The truth, from seed 20261214: 250 sites, 60 species, 3 samples per site, intercept mean -1.5 (bands of 5, 25, 25 and 5 species). Sizes drawn log-uniformly from 0.3 to 10 (realised 0.41 to 9.31). Abundance has its own coefficients on the two covariates (sd 0.5), an unobserved covariate (coefficients with sd 0.4) and `tau` uniform from 0 to 1.2, on top of the shared predictor. Occupancy has a smooth spatial field (range 0.3, species loadings with sd 0.7) that the model does not fit; the two latent factors can absorb part of it. So `tau` and `tau_0` have no true values here.
- 31.9% of cells are occupied; in the 3-sample data, 0.38 of the positive site and species pairs also have a zero sample.
- "mixed" still recovers each species' number of occupied sites: error +1.2 (RMSE 11.6, coverage 0.95) at 1 sample and -0.9 (RMSE 4.7, coverage 0.92) at 3, against +3.6 and +1.9 on the gentle data. The mean occupancy error is +0.004 and -0.005. The all-zero cells stay calibrated (at 1 sample: 0.046 predicted and 0.043 occupied, 0.152 and 0.131, 0.346 and 0.379, 0.570 and 0.510 in the four bins).
- "absence" fails harder than on the gentle data: the occupied sites are 19.1 too few per species at 1 sample (coverage 0.02) and 6.2 too few at 3 (coverage 0.23); the mean occupancy error is -0.077 at 1 sample. As on the gentle data, it is exact against the sites with a count. Under "absence" the size prior leaves occupancy almost unchanged (the same occupied sites; the mean occupancy error differs by 0.001), which is Alex's point: occupancy does not depend on the size.
- The community prior is harmful at 1 sample per site here. It pulls every log size down (mean error -1.41, -1.49, -0.76 and -0.57 by mean-count band, against +1.36, +0.25, -0.10 and -0.36 under the fixed prior), so it raises the occupied sites by 11.3 per species (+12.5 against +1.2), the mean occupancy error to +0.049, and the largest R-hat of the intercepts to 1.42. A likely reason: the unobserved covariate makes the common species' counts more overdispersed than the truth's sizes say, and the community mean follows them down. At 3 samples the two priors give the same occupancy (-0.5 against -0.9 sites, coverage 0.92 under both), and the community prior gets the rarest band's size right (-0.09 against +2.05) but the next band's worse (-0.64 against -0.28).
- The occupancy coefficients absorb the abundance's own effects. Their coverage is 0.48 to 0.68 in every arm, and the error of each occupancy coefficient rises with the true abundance-only coefficient on the same covariate: slope 0.57 at 1 sample and 0.59 at 3, correlation 0.65 and 0.64. `tau` is overestimated (posterior mean 0.93 and 0.96 against a true mean of 0.61). The cell-level coverage of the occupancy probability is 0.69 and 0.57. The shared predictor has nowhere else to put a covariate effect on abundance alone, so it puts part of it in occupancy. The number of occupied sites survives, but covariate effects on occupancy are not to be trusted when abundance has its own drivers.
- The log size is underestimated in the common bands under both priors (about -0.4 above a mean count of 1.5), as the unobserved covariate's extra variance goes into the size.
- Mixing stays acceptable with the interweaving step: largest R-hat of `tau` 1.04 and 1.09, of the coefficients 1.14 and 1.25; acceptance median 0.44.
- Missed species per plot: at 1 sample the truth is 4.59; the model's error +0.29 (correlation 0.65), Chao1's -3.13.
- Cost: 231 to 236 s per 1,000 iterations at 1 sample and 629 to 672 at 3, with 4 to 6 fits sharing the 4 cores.

## Answers after the follow-ups

- **Size prior.** Doug's rule, the fixed prior at 1 sample per site and the community prior otherwise, is supported. At 1 sample the community prior costs occupancy on all four gentle datasets and badly on the hard one. At 2 or more samples it costs under one occupied site per species on the gentle data and nothing on the hard one, and it recovers the sizes of the rarest species. How to count samples when sites differ (for example the median per site) is still open.
- **`zeros`.** The hard dataset strengthens the case for "mixed" as the default: when the model is wrong in other ways, "mixed" still recovers the number of occupied sites, and "absence" undercounts it by more than on the gentle data.
- **A new limitation.** When abundance has drivers of its own, the shared-predictor model puts about 0.6 of each such effect into the occupancy coefficient. Giving the count part its own covariates would address this; it is not in the stage 3 plan.

## Follow-up: the centring move

Run 13 December 2026, 18:00 to 19:05 UTC, at Doug's request, after the main run showed `tau_0` and `tau` of the commonest species mixing slowly. For a species whose predictor is far from zero at every site, the counts fix `tau_0 + tau * eta` but hardly separate the intercept from `tau_0`, which leaves a long ridge between them. Centring the count part on the intercept (`tau_0' = tau_0 + tau * b0`) would remove it, but needs a different coefficient update. The same effect comes from a move along the ridge: for each species, raise the intercept and the predictor by `d` and lower `tau_0` by `tau * d`, which leaves the expected counts where present unchanged (`count_centre_step()` in `R/count_moves.R`). It is exact, with the occupancy state summed out, and changes neither the model nor its priors. Its log ratio is tested against the joint density.

Four arms were rerun with the move: `m3_centre`, `m5_centre`, `m5_absence_centre` and `b3_absence_centre` in `stage3-checks.R`. For each, without and then with the move:

- `m3`: for the 4 commonest species, largest R-hat of `tau_0` 1.23 and 1.02, of `tau` 1.18 and 1.02; smallest effective sample size of `tau_0` 15 and 339, of `tau` 32 and 307, of the intercept 219 and 761. Over all 40 species, the median effective sample size of `tau_0` 375 and 955, of the intercepts 597 and 1,076.
- `m5`: R-hat of `tau_0` 1.11 and 1.01, of `tau` 1.04 and 1.01; effective sample size of `tau_0` 12 and 294, of `tau` 27 and 311, of the intercept 196 and 604.
- `m5_absence`: R-hat of `tau_0` 1.92 and 1.01, of `tau` 1.51 and 1.01; effective sample size of `tau_0` 21 and 245, of `tau` 64 and 238.
- `b3_absence`: R-hat of `tau_0` 1.26 and 1.02, of `tau` 1.19 and 1.03; effective sample size of `tau_0` 21 and 297, of `tau` 69 and 281.
- With the move, no value of `tau_0` or `tau` in any of the four arms has an R-hat above 1.1. The acceptance rate is 0.43 to 0.44, and the time per iteration is unchanged (within 0.3%). The coverage of the intercepts is the same in three arms (0.88, 0.88 and 0.82) and 0.90 against 0.93 in `b3_absence`, one species.
- The move is now on by default (`MCMCparams$count_centre = TRUE`); `FALSE` switches it off. The numbers in the earlier sections of this report were made without it.
