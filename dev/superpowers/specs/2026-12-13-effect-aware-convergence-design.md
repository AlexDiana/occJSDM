# Effect-aware convergence checks: is a coefficient's distance from zero settled?

Date: 13 December 2026. Status: designed and built on 13 December 2026, after Alex Diana's comment on PR 55. The approach (the Monte Carlo standard error of the interval ends, with an ESS floor of about 100 as a backstop) was agreed the same day, and so was the choice that the check prints a line in the summary and does not raise an R warning. Built on the branch of PR 55 (`claude/rank-normalised-rhat`), because both change `R/diagnostics.R` and its tests.

## Purpose

Alex's point (PR 55, 13 December 2026): an effective sample size (ESS) cut-off judges every parameter the same way, whatever its size. A coefficient with an ESS of 100 and a 95% interval of 2.1 to 2.2 is fine, because no rerun could bring it near zero. One with an interval of 0.001 to 3 is worrying even with an ESS of 1,000, because a rerun could put its lower end below zero and so change the conclusion. No package he knows of weighs the two together.

This design asks the question directly: could Monte Carlo error change whether a coefficient's 95% interval excludes zero?

## The rule

For each coefficient:

1. Take the 2.5% and 97.5% quantiles of its draws, pooled over chains (the `q2.5` and `q97.5` the package already reports).
2. Take the end nearer zero (the smaller in absolute value). For an interval that excludes zero that is the end that would have to cross zero for the conclusion to change. For an interval that spans zero it is the end that would have to cross for the interval to come to exclude zero.
3. Compute that end's Monte Carlo standard error (MCSE): how far the quantile would typically move if the chains were run again. This is Vehtari, Gelman, Simpson, Carpenter and Burkner (2021, section 4.3), as `posterior::mcse_quantile()` computes it: the ESS of the indicator of a draw being at or below the quantile, over split chains, and half the distance between the draws at the 15.9% and 84.1% points of a beta distribution of the quantile's position.
4. `zero_margin` = distance of that end from zero / its MCSE.
5. A coefficient is counted when `zero_margin` is below 2.

Alex's two examples, as constructed in the tests: the interval of 2.1 to 2.2 with an ESS of about 100 has a margin over 50; the interval of 0.001 to 3 with an ESS of about 1,000 has a margin under 0.1.

## Which parameters

Only coefficients, where "away from zero" is a conclusion:

- `B` (`beta_psi`, the occupancy covariates), except the embedding columns of a fit made with `embeddingVars`. Single embedding coefficients are not pinned down under the grouped prior (see `returnGroupedConvergence()`), so a statement about one being away from zero means nothing. In the end-of-fit summary a grouped fit without `embedding_rows` gets no check on `B`, because its rows cannot be told apart there.
- `beta_theta` (the collection covariates), except row 1, which is always the intercept (`process_covariates()` is called with `remove_intercept = FALSE`).

Not intercepts (`B0`, the intercept of `beta_theta`), probabilities (`p`, `q`, `theta0`), loadings (`L`, whose sign is not identified), scales, or latent traits. Trait effects `G` would qualify and are left for later; `returnConvergenceDiagnostics()` does not report them.

Spline basis coefficients from `splineVars` are rows of `B` and get the check, though a single basis coefficient being away from zero is not a conclusion anyone draws. They are few, and the line counts and does not warn.

## What a user sees

- **End of fit (`computeDiagnostics()`).** For `B` (or `B (measured)`) and `beta_theta`, one more line after the ESS line, for example `Zero  | 3 of 60 coefficients: 95% interval end within 2 MCSE of zero`, and when the count is above zero a second line pointing to the `zero_margin` column of `returnConvergenceDiagnostics()`. No R warning (decided 13 December 2026; see "Why a line and not a warning").
- **ESS floor.** For those two blocks the low-ESS warning fires when the smallest ESS among the coefficients is below 100, with the message `Low ESS in 'B'. Min ESS of a coefficient < 100`. Every other block keeps the floor of 50, and a coefficient block under 50 still gets the old message. The floor is there because the MCSE is itself an estimate, and with few effective draws it cannot be trusted.
- **`returnConvergenceDiagnostics()`** gains four columns at the end: `mcse_q2.5` and `mcse_q97.5` for every row, and `zero_margin` and `p_positive` for the coefficients above (`NA` elsewhere). The existing columns are unchanged.

## Why a line and not a warning

A coefficient's interval end can sit anywhere, so in a fit with many coefficients a few of them are nearly always near zero. Longer chains narrow the window, which is proportional to the MCSE and so to one over the square root of the ESS, but never close it. Measured on 2,000 simulated coefficients (normal posteriors, sd 1, centres drawn from a normal with sd 2, 2 chains of AR(1) draws with autocorrelation 0.9), with a second independent run of each to see which verdicts actually change:

- 1,000 draws per chain (median ESS 111): 287 counted. 86 verdicts on "the interval excludes zero" changed between the two runs; 75 of them were counted. A counted coefficient changed 26% of the time, one not counted 0.6%.
- 4,000 draws per chain (median ESS 427): 164 counted. 46 changed, 40 counted. 24% against 0.3%.
- 16,000 draws per chain (median ESS 1,691): 83 counted. 28 changed, 27 counted. 33% against 0.05%.

So the rule does what it is meant to: it finds about 9 in 10 of the coefficients whose conclusion a rerun would change, and a coefficient it passes almost never changes. But the count only halves when the chains are four times as long. As a warning it would fire on almost every fit with more than a few dozen coefficients, however long it ran, and a warning that always fires teaches users to ignore warnings.

On the shipped fits: `sampleresults` counts 1 of 20 coefficients in `B` (margin 1.6, ESS 216) and 3 of 20 in `beta_theta` (margins 0.11 to 0.84, with ESS between 860 and 1,730); `quickstartresults` counts 3 of 60 in `B` and 2 of 20 in `beta_theta`, among them an interval of -1.44 to 0.0008 with an ESS of 854 (margin 0.07). Neither fit trips the new ESS floor of 100.

## The probability of a positive effect (added 14 December 2026)

On PR 60 Alex proposed reporting the probability that an effect is positive. Under a normal approximation to the posterior that is `pnorm(mu / sigma)`. The mean is known only through the draws, with Monte Carlo standard error `sigma / sqrt(ESS)`, and integrating over it gives `pnorm(mean / (sd * sqrt(1 + 1 / ESS)))`. It was added as the column `p_positive`, beside `zero_margin`, not in its place, because it answers a different question: how sure the posterior is of the sign. The factor `sqrt(1 + 1 / ESS)` is under 1.005 for any ESS over 100, so the value barely depends on chain length and cannot say whether a rerun would change the conclusion. Alex's own interval of 0.001 to 3 gets about 0.975 with an ESS of 100 or of 1,000. It uses the `ess` column (coda's), and it inherits the normal approximation, which can be poor for a skewed posterior.

## Implementation

- `R/quantile-mcse.R` (new): `geyerESS()` (posterior's `.ess()`, written out, using `mvfft()` over the chains), `quantileMCSE()` (posterior's `ess_quantile()` and `mcse_quantile()`), `zeroMargin()` (the rule; `both = FALSE` computes only the near end's MCSE, which halves the cost at the end of a fit) and `EFFECT_LIMITS` (`margin = 2`, `min_ess = 100`). Plain R; no new dependency. `posterior` stays in Suggests, for the tests.
- `R/diagnostics.R`: `blockRhatESS()` takes `effect` and returns `zero_margin`; `computeDiagnostics()` marks the effects of `B` and `beta_theta` and prints the line; `summarisePosterior()` takes `effect_rows` and adds the three columns; `returnConvergenceDiagnostics()` marks the effects, reading `infos$coef_prior$is_emb` for the embedding columns.
- The ESS that the package reports is still coda's. Only the MCSE uses posterior's ESS of the indicator series, because that is what the MCSE of a quantile is defined with.

`pPositive()` in the same file computes Alex's probability.

Agreement: `quantileMCSE()` equals `posterior` 1.5.0's `quantile()`, `ess_quantile()` and `mcse_quantile()` to about 1e-14 over 200 random cases of 7 to 500 draws and 1 to 4 chains. One quirk is copied on purpose: with half chains of fewer than six draws posterior sums `rho[1:0]`, which is `rho[1]`, and so does `geyerESS()`.

## Cost

The check needs a sort and two fast Fourier transforms per coefficient. Measured on one core of the cloud container, for blocks of independent draws:

- 2,000 coefficients, 2 chains of 1,000: `blockRhatESS()` 1.4 s without the check, 2.9 s with it.
- 20,000 coefficients, 4 chains of 1,000: 27.5 s without, 50.2 s with.

`returnConvergenceDiagnostics()` computes both ends for every row, which on `quickstartresults` (221 rows) takes about 2 s. A C++ port, already listed as a follow-up for the rank-normalised R-hat in PR 55, would take most of this back.

## Tests

`tests/testthat/test-quantile-mcse.R` (new):

- Agreement with `posterior::ess_quantile()` and `posterior::mcse_quantile()` on 60 random cases (skipped without `posterior`), and values pinned from posterior 1.5.0.
- NA where draws are missing or all one value; the MCSE shrinks with longer chains.
- Alex's two examples, built as AR(1) chains with the stated ESS and interval.
- The near end on either side of zero and across it; `both = FALSE` gives the same margin.
- `computeDiagnostics()`: the count line and its pointer, no warning, no line for blocks that are not coefficients, the intercept of `beta_theta` left out, the embedding rows left out, and the ESS floor of 100 for coefficients only.
- `returnConvergenceDiagnostics()`: `zero_margin` for effects only, none for embedding columns.

`tests/testthat/test-diagnostics.R`: the expected column names gain the three new columns, and the comparisons with the 0.3.0 implementation leave out the new lines and the new floor warning (`without_effect()`), as they already left out the R-hat lines.

## Choices for review

1. **Warning or line.** Decided 13 December 2026: a line.
2. **The margin of 2.** If the MCSE is right and the end's error is roughly normal, an end exactly 2 standard errors from zero crosses it on a rerun about 2% of the time, and nearer ends more often. A larger margin would count more coefficients and catch a few more of the reversals; this was not measured. 2 is the conventional choice.
3. **The ESS floor of 100 for coefficients.** Agreed in principle. It changes behaviour: a fit whose smallest coefficient ESS is between 50 and 100 now warns where it did not.

## Not in this design

- `returnGroupedConvergence()` is unchanged. Its measured-coefficient check is about chains agreeing, not about effects near zero.
- Trait effects `G`, and a version for other interval widths (the 90% interval, say).
- The lessons and the Quickstart text are not changed, except the printed dimensions of the diagnostics table in the rendered Quickstart, which gains four columns (221 by 15).
