# Nonlinear species responses in embedding space

Date: 10 December 2026. Status: a design written by Claude at Doug's request ("make a plan to give species nonlinear responses within embedding space itself"), not yet approved. Nothing has been implemented or run beyond the empirical checks on A3 and A4 under *Evidence*. The recommendations are Claude's, made from reading the code on `main` at `4e00672` (PR 56 merged). On 11 December 2026 Doug chose to run the stage 0 pilot on A4 and then, after it, to build stage 1 and validate that at held-out sites (*Pilot result*, below). Stage 1 was built on 11 December 2026 with the plug-in axis as the default use; the departures from this design are listed under *As built*. On 12 and 13 December 2026 stage 1 was tested at held-out plots on A4, where the curves fail to show a gain over the linear model (*Held-out result*, below).

## Summary

- Under the grouped prior a species responds linearly to the embedding: it can only rise or fall along any direction in embedding space. This design lets species have curved responses (humps, plateaus, steeper-than-logistic ends) inside embedding space.
- The recommended route is a shrunk spline *departure* along one or a few fixed site-level axes, by default gradient 1 of a previous linear grouped fit. The departure basis is built orthogonal to every linear term of the design, so it holds only what the linear embedding cannot express, and it enters the existing joint coefficient draw as a few extra columns with a half-Cauchy scale of their own. Every draw stays conjugate.
- A spline on each of the 64 embedding columns is not recommended: the evidence finds no curvature on single bands, and band-by-band shapes have no meaning because the embedding can be rotated without changing the fit.
- The work is staged: a pilot on Doug's soil fungi model A3 that needs no package code, the feature behind a flag, a simulation study, and only if needed a version that learns the curved direction inside the sampler.

## Why

Doug's soil fungi model A3 shows curvature along embedding gradient 1 that the linear embedding cannot express (see *Evidence*). Response curves along a productivity gradient, with humps for mid-gradient specialists, are also what ecologists expect and want to read, and the linear grouped prior cannot produce them. Splines on measured covariates already work beside the embedding (PR 56), but not on the embedding itself.

## Evidence

From A3 (323 OTUs, 1 latent factor, 64 OlmoEarth bands), checked on 10 December 2026. Scripts and plots are in the project's shared files, `nonlinear-embedding-check/`; the fit is not in the repository. Each OTU got a spline-versus-linear likelihood-ratio test with A3's fitted logit as an offset, compared with 40 datasets simulated from the fit.

- Embedding gradient 1 (productivity) has excess curvature: summed LRT 870 against a null mean of 664 and a null maximum of 724, so the community-level signal is beyond every simulated dataset (p = 1/41, the smallest the 40 simulations allow). 12 percent of OTUs are nominally significant against 5.5 percent under the null. Shapes are mixed: mid-gradient humps and rises that are steeper than logistic.
- No OTU survives a false-discovery-rate cut on its own. The signal is many small departures, not a few strong ones.
- Gradients 2 and 3, the top 5 principal components of the embedding, and the 5 bands with the largest axis scales show nothing. Gradient interactions are weak at most (g1 x g3, p about 0.07).
- The latent factor carries almost no nonlinear embedding signal (spline R2 0.02), so A3's factor is not already standing in for the curvature.

The same check on model A4 (829 OTUs, A3's model on the OTUs in 41 to 160 plots, 268 plots, 1,000 of the fit's 4,000 draws), run on 10 December 2026, replicates this. Scripts, tables and plots are in `nonlinear-embedding-check/A4/`.

- Gradient 1 (77 percent of A4's embedding effect, the same direction as A3's gradient 1) again has curvature beyond every simulated dataset: summed LRT 2143 against a null mean of 1707 and a null maximum of 1852. 10.7 percent of OTUs are nominally significant against 5.7 percent under the null; 51 of the 89 nominal OTUs are humped. Again no OTU survives a false-discovery-rate cut.
- The signal is not confined to A3's OTUs: 10.1 percent of the 506 OTUs that are new in A4 are nominally significant on gradient 1, against 11.8 percent of A3's 323.
- Gradients 2 and 3, the top 5 principal components and the 5 top-scale bands again show nothing.
- Unlike A3, the interactions of gradient 1 with gradients 2 and 3 are both beyond every simulated dataset (summed LRT 982 and 967 against null means of 840 and 844; 8.3 and 6.2 percent nominal against 5.2). The excess is about a third of that of gradient 1's curvature. Gradients 2 by 3 show nothing.
- The latent factor again carries little nonlinear embedding signal (spline R2 0.07 against linear 0.04).

Three consequences shape the design. The curvature lives mainly along one low-dimensional direction defined by the species' responses, not along any single band or along the directions in which the embedding itself varies most. And the per-species effects are small, so whatever is added must be shrunk hard by default and must show its value at the community level (shared curve shapes, WAIC), not as many confident per-species calls. And with more OTUs, gradient 1's response may also change along gradients 2 and 3, so the design must leave room for a departure on two axes jointly.

## What the code does today

- The occupancy logit is `eta = B0 + X B + U L`, plus spatial terms when used. Given the Polya-Gamma weights `Omega`, B is drawn jointly and conjugately. Anything that enters `eta` linearly in coefficients, given fixed site-level columns, costs little to add.
- Coefficients are structured as `B = Tr_b G + A C + R`: a trait regression (under the grouped prior `Tr_b` has a leading column of ones, so the first row of G is the community mean response), latent traits A with responses C, and leftovers R. Every design column gets a column of G, a column of C and a column of leftovers.
- `coef_prior_sds()` gives each design column its prior scale: `sigma_b` for measured columns, `sigma_emb` times `lambda_k` for embedding column k. `sample_coef_scales()` draws the scales by half-Cauchy auxiliary-variable steps, and `axis_scale_move()`, `sigma_emb_move()` and `sigma_b_move()` are scale-expansion Metropolis moves that keep them mixing.
- The coefficient prior knows exactly two groups, "measured" and "embedding". The logical vector `is_emb` is threaded through `read_coef_prior()`, the scale draws, the moves, `chains.R`, `output.R` and `grouped-convergence.R`.
- `returnEmbeddingGradients()` returns site scores and the weights that compute them from the standardised embedding columns, so a gradient of one fit can be scored at the sites of another.

## Goals

- Species response curves along a named axis in embedding space, with credible bands, and a community mean curve.
- Shrinkage strong enough that a linear truth gives straight curves and no gain in WAIC.
- No change to the conjugate structure of the sampler.
- No change to any existing fit when the feature is off: same random numbers, same output.

## Non-goals

- Curvature along every direction of the embedding, or along single bands.
- Interactions between axes in the first build, beyond allowing a second or third axis with its own additive curve. A4's interactions of gradient 1 with gradients 2 and 3 make a joint departure on two axes (a tensor-product basis, projected in the same way) the first extension to consider; see *Staged plan*.
- Curves for the detection or collection stages; occupancy only, as for splines.
- Learning the curved direction inside the sampler in the first build (see *Staged plan*, stage 3).
- Per-species tests or p-values.

## Anti-goals

These would make the work a failure even if the code ran.

- Curvature reported where the truth is linear, because the axis was chosen from the same data.
- A departure term that overlaps the linear embedding, so that the split between them depends on the prior and is read as a finding.
- Any change to the output or the random numbers of a fit that does not ask for curves.

## Constraints

- The existing tests must pass unmodified.
- `B_output` is the largest object a fit holds; the new columns add only a few rows to it.
- No new dependency beyond `splines`, which PR 56 already uses.
- Project rules as in `AGENTS.md` and `CLAUDE.md`: markdown one paragraph per line, no pipe tables, no em-dashes.
- No dataset content in the repository. Tests use constructed or simulated data only.

## Approaches considered

### A. A spline on each embedding column

Replace each of the 64 embedding columns with a spline basis of df 4 or 5, with `lambda` indexed by variable and shared across that variable's basis columns. An earlier scoping read costed this at 3 to 5 days plus a simulation study.

- An additive model in 64 dimensions is not invariant to rotating the embedding, so the shapes it finds cannot be interpreted, and the package's own help says the columns have no meaning one by one.
- The evidence finds nothing on the bands with the largest axis scales, which are the axes this approach would model.
- The embedding block grows to 256 to 320 coefficients per species and the joint draw from about 70 to about 330 columns; `lambda` changes shape everywhere it is used, and the 0.7 / K default and `axis_scale_move()` (now a block likelihood ratio) need recalibrating.
- Rejected: the largest cost, aimed where the evidence says the signal is not.

### B. A quadratic (Gaussian niche) on a few gradient scores

Add the square of each gradient score as a site column, with species coefficients shrunk under a scale of its own. A negative coefficient is a Gaussian niche along the gradient.

- One parameter per gradient per species. It captures humps and U shapes, but not the steeper-than-logistic rises the evidence also shows.
- Kept as the smallest basis choice inside C, not as a feature of its own.

### C. A shrunk departure on fixed axes (recommended)

Described under *The model*. It fits the evidence, adds a handful of columns, keeps every draw conjugate and reuses the grouped-prior machinery. Its weakness is that the axis is fixed before the fit; *Cautions* and *Tests* deal with that.

### D. A learned projection (single-index model)

As C, but the axis `z = X_emb w` is a parameter, with the 64 values of `w` updated inside the sampler by elliptical slice sampling given the Polya-Gamma weights, and the departure basis rebuilt each time `w` moves. A Gaussian niche in a learned low-rank projection is the same idea with a parametric curve.

- It removes the plug-in problem of C and gives the direction its uncertainty.
- It is the only non-conjugate block in the model. The direction is weakly identified when departures are small, as in A3, so mixing of `w` is the main risk. Sign and scale of `w` must be fixed, as `gradient_parts()` fixes them, and with two or more axes they rotate into each other wherever the curves are near-linear.
- 2 to 3 weeks plus a mixing study: a research project rather than a feature. Kept as stage 3.

### E. A Gaussian process on a low-rank projection

With a fixed projection this is C with a different basis: a low-rank GP basis is a penalised spline by another name, and the spatial SoR machinery with its length-scale grid could in principle supply it. With a learned projection it inherits the problems of D and adds length-scale mixing. Not pursued separately; the length-scale grid is worth remembering if the fixed smoothness of C proves too rigid.

## The model

For each of a small number of site-level axes `z_t` (default: gradient 1 only), the occupancy logit gains a term:

`eta = B0 + X B + D F + U L`

- `D_t`, the departure basis of axis t, is a cubic B-spline basis of `z_t` with `df` columns and a second-difference penalty, projected orthogonal to `[1, X]` (every occupancy column, embedding included), then put in Demmler-Reinsch form, so that independent Normal coefficients with one shared variance are exactly a P-spline smoothness penalty. Columns with negligible penalised variance after the projection are dropped; for df 4 about 3 remain. `D` binds the axes' bases side by side.
- Because the departure is orthogonal to everything linear, it holds only what the linear embedding and the measured covariates cannot express, which is exactly what the A3 check measured, and it cannot trade off against them.
- `F` holds each species' departure coefficients, with the same structure as B: `F = Tr_b G_D + A C_D + R_D`. The leading column of ones in `Tr_b` gives a community mean curve, the latent traits let species with similar traits share shapes, and the leftovers are each species' own departure from the community.
- One scale `tau_t` per axis, with a half-Cauchy prior, plays the role that `lambda_k` plays for one embedding column: the leftovers, the G columns and the C columns of axis t have prior standard deviations proportional to `tau_t`, with the `c_base` rule of the embedding block.
- A species' curve along axis t is its linear embedding response along the direction of `z_t` plus `D_t f_s`. Under the plug-in default, the direction is the gradient's weight vector, so the linear part is the species' loading on that gradient.

### Where the axis comes from

Fixed before the fit. Default: the site scores of gradient 1 of a previous linear grouped fit, computed from that fit's `weights` applied to the new fit's standardised embedding columns. Alternatively any site-level axis the user supplies, such as an embedding principal component or a measured covariate. A gradient estimated from the same data is a plug-in: it ignores the direction's uncertainty and lets the data choose which direction gets curvature. Because the departure is orthogonal to every linear term, the data can only choose which nonlinear functions are offered, not inflate the linear fit, and with one axis that selection is mild. Test 1 under *Tests* decides whether it is acceptable.

## How it is fitted

- The departure columns are more columns of the design, drawn in the existing joint draw of B (p grows by about 3 per axis).
- `tau_t` is drawn by `sample_scale_half_cauchy()` from the sum of squares of axis t's leftovers, G columns and C columns, as `lambda_k` is now.
- A new `curve_scale_move()`, modelled on `axis_scale_move()`, proposes `log(tau_t)` plus a Normal step and scales axis t's block of leftovers, G and C by the same factor, with the likelihood ratio conditioned on the Polya-Gamma weights. The prior and the Jacobian cancel as in the existing moves. It is a block over the axis's 3 or so columns, so `lin` and `quad` sum over the block. Its step adapts during burn-in with `axis_step_adapt()`.
- `axis_move_start()` decides which model types run the move, as for the axis scales.

### Generalising the coefficient prior from two groups to several

This is the main refactor and most of the effort. `coef_prior$is_emb` becomes a group per design column ("measured", "embedding", "curve:gradient1" and so on), with `is_emb` kept as a derived field so that existing code paths and tests are unchanged. Touched: `read_coef_prior()`, `occ_design_columns()` (a new kind "curve"), `coef_prior_groups()`, `coef_scales_start()`, `coef_C_start()`, `coef_prior_sds()`, `sample_coef_scales()`, `axis_move_start()`, `chains.R` and `runOccJSDM.R` for a new `tau_output`.

## Proposed interface

A new entry in `listParams`, for example:

```r
listParams = list(embeddingVars = emb_cols,
                  embeddingCurves = list(axes = "gradient1", df = 4,
                                         from = fit_linear))
```

`from` is a fitted linear grouped model whose gradient weights score the sites; `axes` names its gradients. Alternatively `axes` is a matrix of site scores with one named column per axis and site names as row names, matched by name, never by row order. A prior entry `curve_scale` sets the half-Cauchy scale of `tau_t`. Off by default; requires the grouped prior. The basis, its projection and the axis scores are stored in `infos` so that curves and predictions at new sites can be rebuilt.

### Outputs

- `returnEmbeddingCurves(fit)`: per species and axis, the curve along the axis with 90 percent bands, the community mean curve, and the posterior of each species' departure size.
- `plotEmbeddingCurves()`: small multiples ordered by departure size, as in the check's `2_top_otus_grad1.png`.
- `returnGroupedConvergence()` gains Rhat and ESS of `tau_t` and of the curves, and the correlation between the factor scores U and the fitted departures.
- `returnEmbeddingGradients()` and `returnEmbeddingBlends()` are unchanged: they keep describing the linear part.
- `computeSiteWAIC()` and `compareSiteWAIC()` already compare a linear and a curved fit.

### Defaults to calibrate

`df` (4), the half-Cauchy scale of `tau_t` (set so that the prior predictive standard deviation of a species' departure on the logit scale is about 0.3 to 0.5), and the starting step of the scale move. Calibrated in stage 2.

## Cautions

- **The plug-in axis.** See *Where the axis comes from*. If test 1 fails, either the axis must come from data the fit does not see (another season, a held-out half of the sites) or stage 3 is needed.
- **Latent factors.** The departure is orthogonal to X but not to U. If every species bent along the same curve, one factor could absorb it, and `tau_t` and the factor would trade off and mix slowly. Different species having different shapes, as in A3, limits this to the shared part. The U correlation diagnostic reports it, and test 3 measures it.
- **Few sites.** With few sites relative to the 64 embedding columns, most functions of `z` already lie in the span of `X_emb`, and the projection leaves little of the basis. The builder must report how many columns survive and refuse when none do.
- **Small effects.** In A3 the per-species departures are small. Most species curves will be shrunk close to straight, and the payoff is mainly the community curve and a handful of species. The help text must say so.

## Tests

### Unit tests

- The departure basis is orthogonal to `[1, X]` to rounding error, and its Demmler-Reinsch form reproduces the P-spline penalty.
- The `tau_t` draw matches a conjugate reference.
- `curve_scale_move()` leaves its target invariant, in the style of the existing tests of `axis_scale_move()`.
- A fit with the feature off draws the same random numbers and returns the same output as before.
- An end-to-end fit beside `embeddingVars` and `splineVars`.

### Simulation study

In `dev/simstudy/`, with an extension of `simulateOccJSDMData()` that generates an embedding with low-rank structure and species responses equal to a linear part plus a curve along a known direction `z = X_emb w`.

1. Linear truth, plug-in axis from a linear fit: the false-curvature check. `tau` should shrink, curve bands should cover straight lines, and WAIC should not prefer the curved fit. This decides whether the plug-in is acceptable.
2. Curved truth along one axis with A3-like effect sizes (many small departures, mixed humps and sigmoids): recovery of species curves (RMSE, 90 percent band coverage), of the community curve and of `tau`.
3. Curved truth with a shared shape, and 1 or 2 latent factors: whether the factor absorbs the curvature, and whether the U correlation diagnostic flags it.
4. The truth curves along a direction at 30 and 60 degrees from the plug-in axis: how much curvature is lost.
5. Few sites relative to the 64 embedding columns: the builder's report and refusal.
6. Curvature along gradient 1 that changes along gradient 2, at the size A4 shows: how much an additive curve misses, and whether a joint departure on the two axes recovers it.

## Staged plan

1. **Stage 0, a pilot with no package code (about half a day, plus fit time on Doug's Mac).** Refit A3 with the departure basis of gradient 1, built from A3's own gradient weights and projected orthogonal to A3's design, added as precomputed numeric occupancy covariates. They sit in the measured group under `sigma_b`, which is cruder than the planned prior but enough to ask whether the curved fit beats A3 on site WAIC, how many OTUs show clear curves, and whether the latent factor changes. If it shows nothing, stop. A4 is the stronger test bed (more OTUs, and the signal replicates in its 506 new OTUs); run the pilot on whichever of A3 and A4 is taken forward.
2. **Stage 1, the feature behind a flag (about 5 to 7 days).** The basis builder, the multi-group coefficient prior, the scale draw and move, outputs and convergence additions, unit tests. One branch and draft PR, marked experimental in NEWS and the help.
3. **Stage 2, simulation study and calibration (about a week of compute and reading).** Tests 1 to 6, recorded in a RECORD.md on the dev/simstudy pattern; defaults calibrated. The PR leaves draft only when test 1 passes.
4. **Stage 3, optional: a learned projection.** Only if stage 2 shows the plug-in axis loses or invents curvature in realistic settings. A design of its own.

## Pilot result

Stage 0 was run on A4 on 10 and 11 December 2026 (project files `nonlinear-embedding-check/A4/`): A4's design plus 4 columns of a natural spline (df 5) of A4's gradient 1, projected orthogonal to A4's design, as measured covariates, with A4's settings (5.6 hours on the laptop, verdict "review" on the same checks as A4). The median OTU's departure had a standard deviation of 0.16 on the logit scale and 3 of 829 OTUs were clearly above 0.2; the community curve was nearly flat (0.075); the latent factor was unchanged (correlation 0.994) and the measured coefficients close to A4's (0.95 to 0.96). `sigma_b`, shared with the curve columns in the pilot, fell from 0.03 to 0.008, which is why the design gives curves a scale of their own. `computeSiteWAIC()` could not score either fit (its fixed quadrature grid fails with 829 OTUs at a site), so site WAIC was computed with adaptive Gauss-Hermite quadrature (agreeing with the package to 6e-8 where the package converges): the curved fit was lower by 2163 (paired SE 751, better at 155 of 268 plots), but `p_waic` was over 0.4 at every plot in both fits and about half the gain came from a lower `p_waic`, so the comparison was read as a lean, not a verdict.

## Held-out result

Stage 1 (this PR at 386234c) was tested at held-out plots on A4 on 12 and 13 December 2026, on the laptop. The full record is in the BioDivAbove project, `occjsdm_its2/RECORD-curves-holdout.md`; the fits are not in the repository. On A4 the curves fail to show a gain in prediction at held-out plots over the linear model.

- Design: A4's five spatial folds (79 spatial groups). In each fold, the linear model refitted on 386234c is compared with the same model plus `embeddingCurves` with `df = 4` on gradient 1 of the fold's own linear fit (so the held-out plots never shape the axis), with A4's settings: 4 chains, 5,000 burn-in and 5,000 sweeps thinned by 5, 1 latent factor, seed 20261201. Held-out plots get their curve columns from `curve_columns_new()`, as `predictNewSites(curveAxes = )` does. The score is the mean log loss per plot and OTU over the 829 OTUs, with the latent factor averaged out.
- Pooled over the 268 plots: 0.54320 with curves against 0.54506 without, a difference of -0.0019 (standard error 0.0014 from a bootstrap over the 79 spatial groups, 95% interval -0.0046 to +0.0010). 56% of plots favour the curves. Mean AUC difference +0.0047 (median AUC 0.644 against 0.635).
- The folds disagree in sign: +0.0032, -0.0071, -0.0046, +0.0009 and -0.0017 (curves minus linear; negative favours curves), so 3 of 5 folds favour the curves; their standard deviation (0.0041) is larger than the standard error of four of the five folds.
- The curves are small: each fit kept 3 curve columns, the median species' departure has a standard deviation of 0.09 to 0.13 on the logit scale by fold, and the curve scale is 0.03 to 0.04. All ten fits get the verdict "review", as do A4's own held-out fits.
- Build check: the linear refit on 386234c and A4's own held-out fits on 5f29080 differ by +0.0010 (standard error 0.0006 across plots), so the build change does not explain the result.

## As built

Stage 1, 11 December 2026.

- Interface: `listParams$embeddingCurves = list(axes = , df = 4)`, with `axes` a numeric matrix with site row names or a data frame with a `Site` column, matched by name. There is no `from` argument: pass `returnEmbeddingGradients(fit_linear, n_gradients = 1)$site_scores`. Prior entry `curve_scale`, default `0.4 / sqrt(3 * k)`.
- Basis: a natural spline (`splines::ns`) of the axis, projected orthogonal to `[1, X]`, with the directions whose singular value is at least 5 percent of the basis's size kept and scaled to unit standard deviation. Independent Normal coefficients on these columns are a ridge penalty on the spline, not the second-difference P-spline penalty of *The model*; a smoothness penalty is left for later.
- Prior: the curve columns are a third group. A curve column's leftover, G and C prior standard deviations are its axis scale (no group scale), with `c_base` as for embedding columns. The embedding scales, `sigma_b` and their moves treat curve columns as neither measured nor embedding.
- Sampler: one half-Cauchy draw per axis after the embedding scales, and in `binary` fits one scale-expansion proposal per axis after the axis scale move, with its step adapted during burn-in. A fit without curves draws exactly the random numbers it drew before.
- Outputs: `returnEmbeddingCurves()`, `plotEmbeddingCurves()`, `curvescale_output`, `infos$embedding_curves`, curve acceptance in `infos$axis_move`, and a `rhat_curve` row (flagged) in `returnGroupedConvergence()`. Not built: the correlation between the factor scores and the departures. Prediction at new sites was added after: `predictNewSites()` takes the axis values at the new sites in `curveAxes` and rebuilds the curve columns with the fit's knots, projection and scaling.

## Decisions that are Doug's

1. Where the axis comes from in stage 1: a plug-in gradient of a previous linear fit (recommended), user-supplied axes only, or straight to the learned projection.
2. Whether to run the stage 0 pilot on A3 first (recommended) or start stage 1 directly.
3. Whether Alex should agree before stage 1, since it changes the structure of the coefficient prior.
4. Where the simulation study runs: here, or designed here and run in the AlphaEco project as with earlier studies.
