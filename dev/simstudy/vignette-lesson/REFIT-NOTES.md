# Refit at the community-mean intercept prior: what changes in the lessons

4 November 2026. Since 1b4a2cd, `runOccJSDM()` defaults to `b0_prior = "community"` for binary, occupancy and two-stage data with more than one species. Every shipped and lesson fit had been made with the fixed Normal(0, 1) prior. This note records the refit at the new default and lists every number or claim in the vignettes and README that changes, for Doug's review of Lessons 2 to 4. No lesson or Quickstart prose was edited; the `.md` renders of the Quickstart and Lessons 0, 2, 3 and 4 were regenerated. Later the same day Doug chose to keep the fixed prior for the alternative-prior arm only (see Decisions); this note describes that final state and keeps the community-prior version of that arm as a record.

## Summary

- **In the default-prior fits, almost nothing moves.** This community's true mean occupancy intercept is about -0.1 on the logit scale, where the fixed prior was already centred, so the community mean changes estimates by at most about half a percentage point. The pull towards the middle in Lesson 2 is unchanged (for example, PCR fit below 20%: 11.8 points too high before, 11.7 now).
- **mu_b0 converges in every default-prior fit at 3,000 + 6,000** (R-hat at most 1.0003, ESS at least 8,394), so the lesson burn-in was not lengthened.
- **The alternative-prior arm keeps the fixed prior (Doug, 4 November).** Fitted with the community mean, both alternative-prior fits (Beta(1, 4) contamination priors) had chain 4 in a mirror explanation for OTU_10: high occupancy (intercept 1.58, truth -0.68) with most detections blamed on field contamination (`theta0` 0.69, truth 0.08), while the other three chains agreed with each other (intercept -1.8, `theta0` 0.11). The longer fit had largest R-hat 9.24, 27 flagged parameters (2 before) and mu_b0 R-hat 1.28, and a burn-in of 15,000 did not free the chain. With the same seeds and `b0_prior = "fixed"`, no chain enters that mode, so both alternative fits were refitted that way: the longer fit now has 2 flags (OTU_6's collection intercept, R-hat 1.016, ESS 343, and its `theta0`, R-hat 1.014, ESS 385). This is one seed, so it shows the mode is reachable under the community mean, not that the community mean causes it. The lessons now compare a default fit with the community mean against an alternative fit with the fixed prior, so they should say so; suggested wording is under "Why the alternative arm uses the fixed prior" below.
- **The Quickstart's featured flag is now a covariate effect, not `theta0`.** In the refitted `quickstartresults` (same seed and settings) no `theta0` is flagged (largest R-hat 1.004, 1.039 before), which stopped the render at chunk `featured-flag`. Doug chose option (c): ship the refit and feature the flagged parameter with the highest R-hat. That is `beta_psi` for `protectedprotected` in Mammalia_Carnivora_3 (R-hat 1.015). Only code was changed; the sentences around it that no longer fit are listed below with suggested replacements, and the Quickstart renders against the installed package.
- **`computeSiteWAIC()` fails with its default quadrature orders on the new one-factor fit.** One posterior draw has a residual SD of 4.07, and the default ladder (15, 25, 41, 65) does not converge there. Lesson 4's displayed call (`computeSiteWAIC(fit_one_factor, threshold = 1)`, all draws) would stop with "Joint quadrature did not converge". The lesson's WAIC bundle was computed with orders 101 and 161 added (and 181 and 241 on the stricter check), which converge and agree with each other. Resolved on main by 4326682 (4 November, not yet on this branch): the default `quadrature` is now c(15, 25, 41, 65, 101, 161), and on this one-factor fit `computeSiteWAIC(fit, threshold = 1)` with all draws converges, with 3 of 24,000 draws needing order 101.

## What was refitted

- Build archive: `/Users/douglasyu/src/occJSDM-lesson-archives/lesson-archive-community-prior-fixed-alt-20261104`, with its own `library` (1b4a2cd's `R/` and `src/`, R 4.6.1, Accelerate BLAS), `run-rebuild.py` (the exact steps), `verify-relaxed.sh`, `logs/` and `build-steps.jsonl`. Recorded source commit 5290373, which adds `b0_prior = "fixed"` to the alternative arm in `helpers.R`. Battery power, Low Power Mode off, one thread per fit. Same seeds, data, contamination priors, MCMC schedules and fit arguments as the 7 October build. The perfect, default, alternative and longer alternative fits took 27, 101, 71 and 126 s; the one-factor prediction and unbalanced fits took 76 and 81 s.
- The perfect, default, one-factor and unbalanced fits use the package default (the community mean) and are identical, draw for draw, to those of the first refit archive, `lesson-archive-community-prior-20261104` (AC power; recorded source commit 739a1f2). That archive is kept as the record of the alternative arm fitted with the community mean, with the two diagnostic fits in `diagnose-alternative/`.
- Shipped data: `data/sampleresults.rda` (seed 20261007, 2 chains of 5,000 + 5,000, 1.1 minutes) and `data/quickstartresults.rda` (seed 20261101, 2,000 + 2,000, `nthin = 2`, 0.5 minutes), by `dev/release/2026-11-04-community-prior-refit/refit-shipped.R`, which also saved their diagnostics and provenance there.
- Teaching bundles regenerated (from the second archive) in `vignettes/teaching-data/`: `nonspatial-lesson`, `output-lesson`, `diagnostics-lesson`, `latent-presence-lesson`, `native-plots`, `ordination-examples`, `remaining-plots-data`, `native-traits-data`, `covariate-effect-data`, `prediction-lesson`, `unbalanced-lesson`, `site-waic-lesson`, and the PNGs their exporters write. WAIC tables are in `community-prior-validation/`.
- Not refitted, because they come from separate studies: `jsdm-comparison.rds`, `lesson-4-calibration.rds`, `lesson-4-extension.rds` and `lesson-4-species-errors.csv` (Lessons 5 and 6), `spatial-lesson.rds` (Lesson 7) and `mirror-labelling-chains.csv` (interval-calibration study). All were fitted with the fixed prior; Lessons 5 to 7 still describe fixed-prior fits.

## Convergence of mu_b0 and of each fit

From `community-prior-validation/mu-b0-convergence.csv` (`check-mu-b0.R`) and the shipped-fit diagnostics. "Flagged" uses R-hat above 1.01 or ESS below 400 over `returnConvergenceDiagnostics()`.

- Perfect observation (binary, 3,000 + 6,000): mu_b0 R-hat 1.000, ESS 17,091; 0 of 31 flagged.
- Default PCR fit: mu_b0 R-hat 1.000, ESS 9,260; 0 of 101 flagged.
- Alternative priors, fixed intercept prior, shorter (3,000 + 6,000): no mu_b0; 4 of 100 flagged, largest R-hat 1.013 (OTU_6's `beta0_psi`, `beta_psi` for X_psi.EnvCov.1, collection intercept and `theta0`; smallest ESS 157).
- Alternative priors, fixed intercept prior, longer (6,000 + 12,000), the one the lessons use: no mu_b0; 2 of 100 flagged, largest R-hat 1.016 (OTU_6's collection intercept, ESS 343, and `theta0`, R-hat 1.014, ESS 385). Before the refit (a56f554, R 4.5.0) the same arm had 2 flags, largest R-hat 1.013 (OTU_6's first environmental slope and `theta0`).
- Record, alternative priors with the community mean (first refit archive): shorter fit mu_b0 R-hat 1.241, ESS 3,522, 30 of 101 flagged, largest R-hat 9.30; longer fit mu_b0 R-hat 1.278, ESS 6,258, 27 of 101 flagged, largest R-hat 9.24 (OTU_10's `theta0`, ESS 18,764); at 15,000 + 6,000, mu_b0 R-hat 1.24, 28 flagged, largest R-hat 9.21. In all three, chain 4 had OTU_10's intercept at about 1.57 and `theta0` at about 0.69.
- One-factor prediction fit: mu_b0 R-hat 1.000, ESS 8,775; 2 of 101 flagged (`beta_psi` for X_psi.EnvCov.1 of OTU_2 and OTU_3, R-hat 1.01).
- Unbalanced fit: mu_b0 R-hat 1.000, ESS 8,395; 0 of 101 flagged.
- `sampleresults`: mu_b0 R-hat 1.001, ESS 614; 34 of 131 flagged (31 of 130 before), largest R-hat 1.07 (1.10 before); the spatial blocks (`Bs`, `Gs`, `As`, `Cs`) still warn.
- `quickstartresults`: mu_b0 R-hat 1.000, ESS 1,832; 10 of 221 flagged (4 of 220 before): 6 for R-hat (largest 1.02, all `beta_psi` or `beta0_psi`) and 4 for ESS (smallest 240).
- Quickstart data at 10,000 + 10,000, `nthin = 1` (claim check, not shipped): 3 of 221 flagged (R-hat 1.01 to 1.02); mu_b0 R-hat 1.00, ESS 3,738; 1.4 minutes.

The collapsed shift step accepted 44% of proposals in every two-stage fit with the community mean.

## Decisions for Doug

- **Quickstart traceplot section (decided 4 November: option (c)).** The featured parameter is now chosen by code; the prose around it still describes `theta0` and needs Doug's edits, listed under Quickstart below.
- **The alternative-prior example (decided 4 November: "Refit it as fixed").** Both alternative-prior fits keep the Beta(1, 4) contamination priors and add `b0_prior = "fixed"`; every other lesson fit uses the default community mean. Lessons 2 and 3 need a sentence saying why; see below.
- **WAIC quadrature (resolved by 4326682 on main, 4 November).** `computeSiteWAIC()`'s default `quadrature` is now c(15, 25, 41, 65, 101, 161), so Lesson 4's displayed call works on the full one-factor fit from that commit onwards. The lesson's WAIC bundle was computed on this branch with the `wide` option of `validate-waic.R`, whose default ladder is the same as the new package default.

## Why the alternative arm uses the fixed prior: sentences to add

No verifier checks the displayed fitting code against the saved fits, so these were left for Doug.

- Lesson 2, line 937, **prose**: "We refit the **same observations**, changing only the priors on laboratory and field-stage false-positive rates from Beta(1, 20), mean 4.8%, to Beta(1, 4), mean 20%". No longer "only". Suggested addition after that sentence: "This fit also keeps the earlier fixed prior on baseline occupancy (`b0_prior = "fixed"`) instead of the default community mean. With the community mean, one of its four chains settled in a mirror explanation for OTU_10, treating the species as common and most of its detections as field contamination, while the other three chains agreed on the truth-like explanation. Keeping the fixed prior here isolates the effect of the contamination priors. The [diagnostics section of Lesson 3](occJSDM-lesson-3.md#when-chains-settle-on-two-different-explanations) explains how to spot such a split."
- Lesson 2, line 939, **prose**: "Changing two priors together tests the combined assumption; it does not identify which change caused a difference." Suggested: "Changing the two contamination priors together tests the combined assumption; it does not identify which change caused a difference. The baseline-occupancy prior also differs from the default fit's, as explained above, but in this survey its effect on the default fit was at most half a percentage point."
- Lesson 2, line 953, displayed code in chunk `alternative-priors` (`eval=FALSE`), which line 939 says "reproduces the longer alternative fit used in the saved results": `listPriors = list(a_q = 1, b_q = 4, a_theta0 = 1, b_theta0 = 4)` now needs `b0_prior = "fixed"` added to reproduce it. Suggested: `listPriors = list(a_q = 1, b_q = 4, a_theta0 = 1, b_theta0 = 4, b0_prior = "fixed"),`.
- Lesson 2, line 294, **prose**, introduces the third fit "with more permissive contamination priors". Optional: "with more permissive contamination priors (and the earlier fixed prior on baseline occupancy)".
- Lesson 3, line 202, **prose**: "It replaces the package's default Beta(1, 20) priors on the laboratory false-positive rate `q` and the field-contamination rate `theta0` with Beta(1, 4) on both". Suggested addition: "and, unlike the other fits, it keeps the fixed prior on baseline occupancy, for the reason given in Lesson 2."
- Lesson 3, line 322, **prose**: "One of our simulation studies found such a mirror explanation when laboratory contamination was set far above what the default priors assume; the appendix describes it." Optional, since the lessons' own data showed one: "We met one in these lessons too: fitted with the default community mean, the alternative-prior fit from Lesson 2 had one chain that treated OTU_10 as a common species whose detections were mostly field contamination, with Rhat above 9 for that species' parameters. That is why Lesson 2 fits it with the fixed prior." If added, the appendix sentence "This is the only such case found in these studies" (lines 1924 to 1939) needs the same qualification.

## Changes by file

Source lines are in the `.Rmd`; "md" lines are in the regenerated `.md` render. Items marked **prose** are hard-coded text that is now wrong and needs an edit. The others are inline R or code output and update by themselves, but read differently.

### README.md

- Line 83, **prose**: "`sampleresults` was refitted under per-chain seeding and retains some diagnostic flags ... See the refit report (2026-10-13)". It is now the 4 November refit at the community prior (`dev/release/2026-11-04-community-prior-refit/`), with 34 flags.
- Line 74, **prose**: the numbers for pull towards the middle come from the fixed-prior `current-main-recheck` study, not from the new default. Simulation studies show that the community mean removes most of the overestimation of rare species' occupancy, so this bullet describes the old default.

### R/data.R (not edited)

- `quickstartresults` docs (lines 161 to 166): "The script that made it, with its record, is in `dev/release/2026-11-01-quickstart-data/`". It is now made by `dev/release/2026-11-04-community-prior-refit/refit-shipped.R`, and the documented call and "default priors" still hold. "A few parameters miss the quickstart's convergence rule" still holds (10 do). Not edited, because any change in `R/` changes the source hashes that every lesson fit records, and the build scripts would then refuse the archive.

### Quickstart (`occJSDM-00-quickstart.Rmd`)

**Code changed** (option (c), Doug's choice of 4 November). Chunk `featured-flag` (lines 159 to 192) now features the flagged parameter with the highest `rhat`, using the reader's rule (`rhat > 1.01`). It compares it with the same parameter (same covariate or primer) in the species where that parameter's `rhat` is lowest. The guard is kept, as `stopifnot(featured_rhat > 1.01)` on the picked parameter. The code works for any parameter type, so a later refit cannot silently feature an unflagged one. The visible chunk `traceplot` (lines 196 to 200) now plots `featured_draws` with `param_name = featured_param`, because it used to plot `theta0` directly. In the shipped fit the featured parameter is the effect of protection (`beta_psi`, `label1` `protectedprotected`) on Mammalia_Carnivora_3, R-hat 1.015 (shown as 1.02 in the table), ESS 604. The comparison species is Mammalia_Carnivora_2, R-hat 1.000. The chain means are 1.79 and 1.67 on the logit scale, and the chains overlap broadly.

**Sentences that no longer fit** (line numbers are in the edited `.Rmd`; quoted text shows inline R as rendered now):

- Line 143, inline: "The table has 11.05 rows for each of the 20 species". The diagnostics table gains one `mu_b0` row (221 rows, not 220). Suggested: "The table has `r (nrow(diagnostics) - 1) / n_species` rows for each of the `r n_species` species, and one for the whole community:". Then add a bullet after line 149: "- `mu_b0`: the community's average baseline occupancy, on the logit scale, which each species' baseline is drawn towards (one for the whole community)."
- Line 194. Old: "10 of the 221 parameters are flagged here: 6 for a high `rhat` and 4 for a low `ess`. Take the field false-positive rate (`theta0`) of Mammalia_Carnivora_3, whose `rhat` is 1.015. `plotTraceplot()` shows its two chains beside those of Mammalia_Carnivora_2, whose `theta0` has the lowest `rhat` (1.000):". (Before the refit: "4 of the 220 ...: 4 for a high `rhat` and 0 for a low `ess`. Take the field false-positive rate (`theta0`) of Mammalia_Artiodactyla_2, whose `rhat` is 1.039".) Suggested: "`r nrow(flagged)` of the `r nrow(diagnostics)` parameters are flagged here: `r n_rhat_flags` for a high `rhat` and `r n_ess_flags` for a low `ess`. Take the one with the highest `rhat`: the effect of protection (`beta_psi` for `protectedprotected`) on `r featured_species`, whose `rhat` is `r sprintf("%.3f", featured_rhat)`. `plotTraceplot()` shows its two chains beside those of `r healthy_species`, whose protection effect has the lowest `rhat` (`r sprintf("%.3f", healthy_rhat)`):". If the wording should survive a future refit, "the effect of protection (`beta_psi` for `protectedprotected`)" can be made inline from `featured$param` and `featured$label1`.
- Line 202. Old: "For Mammalia_Carnivora_2 the two chains overlap throughout. For Mammalia_Carnivora_3, chain 1 makes more frequent and higher excursions than the other, so its mean is 1.79 against 1.673. In short, the chains disagree about how high the rate can go, and that disagreement is what `rhat` measures." The figure does not show larger excursions in one chain, and "the rate" no longer applies. Suggested: "For `r healthy_species` the two chains overlap throughout. For `r featured_species` they overlap too, but chain `r high_chain` sits slightly higher than the other, with a mean of `r round(max(chain_means), 2)` against `r round(min(chain_means), 2)` on the logit scale. That small disagreement between chains is what `rhat` measures, and here it is just over the rule's limit." The rounding changes from 3 to 2 digits, because the current output mixes 1.79 with 1.673.
- Line 206. Old: "For instance, a flagged field false-positive rate (`theta0`) matters less if you are interested in covariate effects (`beta_psi` and `beta_theta`), but it matters more if you want to know where a species really occurs." The flagged parameter is now itself a covariate effect. Suggested: "For instance, this flag matters if your question is how Red Listed species respond to protection, because `r featured_species` is Red Listed, but much less if you are interested in the field or PCR error rates."
- Line 207. Old: "For this dataset and fit, we have found that a run of 10,000 burn-in and 10,000 kept iterations, without thinning, cleared every flag. More iterations do not always help, though." At the new default, 10,000 + 10,000 (seed 20261101, 1.4 minutes) leaves 3 of 221 flagged: `beta0_psi` of Mammalia_Rodentia_3, `beta_psi` for `protectedprotected` of Mammalia_Artiodactyla_3 and `theta0` of Amphibia_Anura_1, all with R-hat 1.01 to 1.02 and ESS above 1,000. The featured parameter is cleared. Suggested: "For this dataset and fit, we have found that a run of 10,000 burn-in and 10,000 kept iterations, without thinning, cleared the flag above and left three parameters just over the rule (`rhat` 1.01 to 1.02). More iterations help, but they do not always clear every flag."
- Line 208. Old, as rendered: "Mammalia_Carnivora_3 is estimated to occupy about 52 of the 100 sites. Its field false-positive rate can only be learned from the sites it does not occupy, and here there are few of them." The second sentence is about `theta0`, and its inline condition (occupied sites over half) now picks "few of them" for 48 unoccupied sites. Before, the sentence was about Mammalia_Artiodactyla_2 at about 80 of 100. Suggested: "`r featured_species` is estimated to occupy about `r featured_occupied` of the `r n_sites` sites. Its response to protection can only be learned from the contrast between its protected and unprotected sites, and the survey has 46 protected and 54 unprotected sites, so each side holds only a couple of dozen occupied sites." Alternatively, drop the species-specific sentence and keep only the general advice. The flagged-species list in the same bullet updates by itself (now six species).
- The four ESS flags (`beta_psi` for `protectedprotected` of Mammalia_Rodentia_1, Mammalia_Eulipotyphla_2 and Amphibia_Anura_3, ESS 240 to 399, and the collection intercept of Mammalia_Rodentia_2, ESS 388) are new; before, no parameter failed on ESS. No sentence is wrong because of them, but the section never shows an ESS flag. An optional sentence after line 202: "The other kind of flag, a low `ess`, means the chains agree but move slowly, so fewer independent draws stand behind the summary; here the slowest is the protection effect of Mammalia_Eulipotyphla_2, with an `ess` of 240."
- Line 87, "Fitting live takes just over a minute": the refit took 0.5 minutes on 2 cores (AC power, Low Power Mode off), so "under a minute" may now fit. Not changed by the prior as such; check on Doug's machine.

**Inline values that changed** (no edit needed): baseline range (line 235) 0.22 to 0.78, now 0.21 to 0.78; trait coefficients (line 343) `log10_body_mass` on `hmi` -0.55 (-0.91 to -0.22), now -0.54 (-0.87 to -0.24), and `red_listed` on protection 0.81 (0.25 to 1.38), now 0.80 (0.22 to 1.35); positively associated pairs (line 467) 38, now 37; typical interval width (line 493) 3.1, now 3; protection effect at new sites (line 593) 0.14 to 0.43, now 0.14 to 0.44.

**Update, 5 December 2026 (rank-normalised R-hat).** `returnConvergenceDiagnostics()` now reports the rank-normalised R-hat, under which no parameter of `quickstartresults` exceeds 1.01 (largest 1.009), so the guard `stopifnot(featured_rhat > 1.01)` stopped the render again. Of the ten flags above, the four for a low `ess` remain. Doug asked for the passage to be rewritten: chunk `featured-flag` now features the flagged parameter with the lowest `ess` (the effect of protection on Mammalia_Eulipotyphla_2, `ess` 240) beside the same effect in the species where its `ess` is highest, and stops unless that parameter is a protection effect flagged for `ess` and not for `rhat`. The sentences listed above for lines 194, 202, 206 and 208 were rewritten to describe a low `ess`, so their suggested replacements no longer apply. The sentence at line 207 was left as it was, because it is true again: 10,000 + 10,000 without thinning (seed 20261101, 2.9 minutes on battery) leaves 0 of 221 flagged under the new statistic. The suggestion for line 143 is still open.

**Records and tests:** `tests/testthat/test-quickstart-data.R` expects 2 to 10 flags in `quickstartresults`; the refit has exactly 10, so it passes at the upper edge. The test was left unchanged. `dev/release/2026-11-01-quickstart-data/RECORD.md` describes the fixed-prior fit (its flags, the 10,000 + 10,000 run that cleared every flag, the trait coefficients, 76 of 190 pairs); it is a dated record and was not edited.

### Lesson 0

- md "The simulation was made at occJSDM revision": old a56f554, R 4.5.0; new 739a1f2, R 4.6.1.
- md 1004: `identical(field_off$data_list, survey_data)` old FALSE, new TRUE. The bundle's simulation is now made by the same package and R version as the reader's, so the regenerated survey matches exactly.

### Lesson 2

- Line 330, inline (md 408): "the alternative-prior fit has 2 parameters outside one screen or the other, with a largest Rhat of 1.013 and a smallest ESS of 397"; now 2, 1.016 and 343. The table that follows (md 418 to 421) lists OTU_6's collection intercept (R-hat 1.016, ESS 343) and `theta0` (1.014, 385), instead of OTU_6's first environmental slope (1.013, 1,273) and `theta0` (1.007, 397).
- Diagnostics summary table (md 402 to 404): alternative fit largest R-hat 1.013, now 1.016; smallest ESS 397, now 343; largest occupancy-probability R-hat 1.007, now 1.004; parameters above R-hat 1.01, 1, now 2. Default fit largest R-hat 1.009, now 1.006; smallest ESS 835, now 907.
- Line 294, **prose**, says the third fit was extended because "its field-contamination rate for OTU_6 was slow to agree across chains"; still true (OTU_6's `theta0` is flagged).
- Error table (md 563 to 572) and lines 473 to 481 inline: perfect fit 20% to 80% signed 0.5, now 0.4; PCR fit all-pairs MAE 15.4, now 15.5; PCR signed below 20% 11.8, now 11.7; PCR signed above 80% -14.7, now -15.0; PCR signed 20% to 80% 3.1, now 3.0. Perfect-fit bias numbers (6.2 and 8.8) unchanged.
- Coverage (md 607 to 609, inline): perfect 89.2%, now 89.5%; PCR 76.8%, now 77.0%; misses 23.2%, now 23.0%.
- Case table and case paragraphs (md 837 to 878, inline): weak true detection site 54.9%, now 54.4%, sample 17.7%, now 17.4%; laboratory false positive site 98.7%, now 98.3%, sample 1.7%, now 1.8%; strong true detection site 98.4%, now 98.3%; field-stage false positive site 0.7%, now 0.6%. Fitted underlying probability at the weak case's site 86.1%, now 86.3% (md 952).
- Field-stage summaries (md 1003 to 1096, inline): mean site probability of field-stage false positives 47.4%, now 47.3%; lone contaminated sample average 44.4%, now 44.3%, maximum 89.7%, now 89.4%; highest fitted occupancy 82.1%, now 81.7%; and other changes of 0.1 to 0.4 points in the same tables.
- Line 998 (md 1168), inline: the field-stage case under the alternative priors stays at 0.6%, and "close to its 0.6% under the default priors" (0.7% before) still reads correctly. Mean site probability of field-stage false positives under the alternative priors 41.4%, now 41.5%. Mean absolute error, default then alternative: 15.4 to 16.2 before, 15.5 to 16.3 now. With the community mean in the alternative arm these had been 24.9%, 43.8% and 16.9, the stuck chain's doing.
- Lines 509 to 515, **prose**, section "Why low and high probabilities are pulled towards the middle": the second paragraph says "The prior for baseline occupancy, `B0` ... the default puts about 95% of its weight on baselines between 12% and 88%, so a species whose baseline lies outside that range is pulled towards it." This is no longer the default behaviour. By default, each species' `B0` now has a Normal(`mu_b0`, 1) prior around an estimated community mean, so species are pulled towards their own community's average, not towards 50%. The 12% to 88% range now describes how far a species can sit from the community mean, and the fixed centre applies only with `b0_prior = "fixed"` (as in this lesson's alternative-prior fit). The experimental `sigma_b0` blockquote (line 515) describes studies run with the fixed prior. Lesson 6's line 614 points to this paragraph for "how the default prior pulls rare and common species towards the middle", so it needs the same change.
- Line 1046, **prose** summary bullet: "Occupancy estimates are pulled towards the middle: rare species' probabilities come out too high". Still true of this lesson's fits, whose species are not rare as a community. With the community prior that is mainly the within-species pull described in line 511.
- Line 1042 (md 1219), inline: complete-survey MAE 15.4, now 15.5 (the reduced fit stays 15.4), so "against 15.4 for the complete survey" now reads "15.4 ... against 15.5". Replication table (md 1331 to 1336) changes by 0.1 to 0.2 points; signed error for the three affected sites -0.6, now -0.8.
- Unbalanced diagnostics (md 1338 to 1365, inline): largest parameter Rhat 1.004, now 1.009; occupancy-probability Rhat 1.008, now 1.007; minimum ESS 1,221, now 1,279.
- Line 1201 (md 1398), inline: revision a56f554 and R 4.5.0, now 5290373 and R 4.6.1.

### Lesson 3

- Line 142 (md 171), inline: perfect fit's table 30 parameters, now 31; smallest ESS 2,097, now 2,092. PCR fit 100 parameters, now 101; largest Rhat 1.009, now 1.006; smallest ESS 835, now 907. Both gain the `mu_b0` row.
- Diagnostic summary table (md 168 to 169) and the slope and trait diagnostics (md 425 to 428): small changes, for example PCR environment ESS 736, now 817.
- Line 200 onwards, section on the longer alternative-prior fit: the flagged table (md 247 to 248) still has 2 rows, now OTU_6's collection intercept (R-hat 1.0161, ESS 343) and `theta0` (1.0141, 385), each flagged on both screens. Before, they were OTU_6's first environmental slope (R-hat 1.0132, ESS 1,273, flagged for R-hat only) and `theta0` (1.0074, 397, flagged for ESS only).
- Line 213, **prose**: "For example, `theta0` for OTU_6 has a low effective sample size even though its Rhat is below 1.01. Looking at Rhat alone would miss that warning. The first environmental slope for OTU_6 is flagged for Rhat instead." Now both rows fail both screens, so the contrast is gone. Suggested: "For example, `theta0` for OTU_6 fails both screens, with Rhat 1.014 and an effective sample size of 385, and so does OTU_6's collection intercept. Both belong to the same species: when a species' contamination rate is poorly pinned down, the parameters that trade off against it often move slowly too." (The numbers can be inline from `flagged_alternative`.)
- Line 292, **prose**: the selection rule (lowest `theta0` ESS) still picks OTU_6, so the trace figure `flagged-field-trace` still shows OTU_6.
- Line 316 (md 358), inline: "The package's ESS for this parameter is about 397", now 385. (With the community mean in this arm, this rendered as "about 1.8764^{4}, 395", because two `theta0` rows were flagged; with one flagged `theta0` again the inline code is fine.)
- Line 748 (md 769), inline: the generating curve lies inside the 95% band for six of ten species, now five; largest gap 0.32, now 0.33 (OTU_5).
- Baseline table (md 819 to 828, inline): every species' baseline estimate moves by at most 2.4 points (OTU_6 lower bound 57.4%, now 55.0%).
- Latent-presence tables (md 1514 to 1585 and 1655 to 1666): site-presence probability for OTU_1 at site 1, 0.987, now 0.983, and similar third-decimal changes.
- Ordination scores (md 1856 to 1864): small changes. The TODO note on the ordination contribution (correlations 0.67 and 0.49, slopes 0.31 and 0.04, from `output-lesson.rds`) should be rechecked against the new bundle.
- Figures regenerated: `collection-trace`, `environmental-coefficients`, `flagged-field-trace`, `ordination-contribution`, `primer-trace`, `trait-effects`, and the native-plot, native-trait and covariate-effect PNGs in `teaching-data/`.

### Lesson 4

- Line 230 (md 232), inline: average absolute error within the training ranges 8.8, now 8.9 (10.9 outside, unchanged).
- Line 246 (md 253), inline: mean overestimation 0.52 and 0.36 points, now 0.33 and 0.20; average absolute error "about 8.9" unchanged.
- Scores (md 296 to 299, inline): negative log scores 0.5546 and 0.5538, now 0.5547 and 0.5541; Brier with two hidden covariates 0.1868, now 0.1870.
- Line 304 (md 322), inline: paired Brier difference 0.00033, now 0.00021, still "slightly favouring the fit with two". SE 6.6e-05, now 5.3e-05 (also md 479).
- Line 358, **prose** (md 381): "There are no flagged rows under these checks." The one-factor fit's parameter table now has 2 flags (R-hat 1.01, `beta_psi` of OTU_2 and OTU_3), though the probability checks the sentence refers to still pass (largest Rhat 1.004, smallest ESS 1,089, both inline). The diagnostics table (md 378 to 379) shows 101 parameters and 2 flags.
- Line 387, displayed code `computeSiteWAIC(fit_one_factor, threshold = 1)`: fails on the new full fit with the package's old default quadrature, and works from 4326682 onwards (see Decisions).
- Line 395, **prose**: "PR #14 merged on 7 October 2026. We rebuilt this three-sample survey with the same seeds, priors and MCMC schedules. All six fits' posterior results were identical to those in the previous archive." No longer true: the fits are now the 4 November community-prior refits, whose posteriors differ. "checked on 4,000 of each fit's 24,000 retained draws" still holds, but with the wider quadrature orders.
- Out-of-sample WAIC (md 402 to 403): 24,495.31 and 24,501.00, now 24,498.09 and 24,504.65. Site WAIC (md 439 to 440): 23,121.60 and 23,120.29, now 23,121.33 and 23,119.88; sites flagged for large penalties 99 and 99, now 100 and 99. Comparisons (md 455 to 456): difference at 1,000 draws 0.47, now 1.68; at 4,000 draws 1.31, now 1.45; paired SE 0.76, now 0.67.

## Verifier and script changes made for this rebuild

- `helpers.R`: the alternative arm's `listPriors` adds `b0_prior = "fixed"` (5290373). `verify_diagnostics.R`: expected flag count in the longer alternative fit, 2 throughout (it was briefly 27 while that arm used the community mean; dated comment).
- `prediction-verify.R`: tolerance of the single-draw quadrature check, 1e-8 before, 1e-7 now. At the draw with residual SD 4.07, the verifier's own 121-node rule differs from adaptive integration by 3.6e-8; exported means agree to 5e-10.
- `validate-waic.R`: optional fourth argument `wide`, which appends orders 101 and 161 (181 and 241 on the stricter check). Both WAIC runs used it.
- `export-waic.R`: records the export date and the archive's source commit instead of the hard-coded 7 October values, and takes the record folder as an optional argument.
- `check-mu-b0.R`: new; tabulates mu_b0 (blank for fixed-prior fits) and overall convergence for every lesson fit.
- Pre-existing drift, not fixed: `verify_native_plots.R`, `ordination-verify.R`, `remaining-plots-verify.R`, `native-traits-verify.R` and `covariate-effect-verify.R` compare their example Rmd chunks with Lesson 3's, and `unbalanced-verify.R` compares with Lesson 2's. Doug's prose edits (13d9eb4, fdcfec3) changed a plot title and a theme line in Lesson 3, and Lesson 2's displayed fit now adds `ncores = 4L`. These comparisons fail regardless of the refit. In this rebuild, each verifier was run as committed. Where only that comparison failed, its data checks were rerun from a copy without it (`verify-relaxed.sh` and the `*-data-only` or `*-snippet-chunk` logs in the archive), and every data check passed. Updating the example Rmd files to match the lessons is left for after Doug's review.

## Reproduce

From the repository root, with the archive created as above. The shipped refits were run once, from the first archive; the lesson chain's `logs/sampleresults.done` gate was created by hand in the second.

```sh
A=/Users/douglasyu/src/occJSDM-lesson-archives/lesson-archive-community-prior-fixed-alt-20261104
R CMD INSTALL --preclean --library=$A/library .
python3 $A/run-rebuild.py          # the lesson chain
R_LIBS=$A/library Rscript dev/simstudy/vignette-lesson/check-mu-b0.R $A dev/simstudy/vignette-lesson/community-prior-validation/mu-b0-convergence.csv
F=/Users/douglasyu/src/occJSDM-lesson-archives/lesson-archive-community-prior-20261104
$F/run-shipped.sh                  # sampleresults, then quickstartresults
```

In the first archive `$F`, the diagnostic alternative-arm fits are `$F/diagnose-alternative/fit.R` (logs and summaries beside it), and the Quickstart claim check is `$F/quickstart-long-check.R`.

## Rebuild of 5 December 2026 (rank-normalised R-hat)

Doug asked for the lesson archive to be rebuilt on `claude/rank-normalised-rhat`, so that the saved diagnostic tables carry the rank-normalised R-hat. Everything above this section describes the 4 November build and is kept as its record.

### What was rebuilt

- Archive: `/Users/douglasyu/src/occJSDM-lesson-archives/lesson-archive-rank-rhat-20261205`, with its own `library` (the branch at 2207da1, R 4.6.1, Accelerate BLAS), `run-rebuild.py`, `verify-relaxed.sh`, `logs/` and `build-steps.jsonl`. AC power, Low Power Mode off, one thread per fit. The steps are those of the 4 November `run-rebuild.py`, without the gate on the shipped `sampleresults`, which was not refitted. Neither was `quickstartresults`.
- Same seeds, data, contamination priors, MCMC schedules and fit arguments as on 4 November. The alternative-prior arm still keeps `b0_prior = "fixed"`.
- The perfect, default, alternative and longer alternative fits took 25, 84, 66 and 128 s; the one-factor prediction and unbalanced fits took 77 and 82 s.
- **The fits are not identical to those of 4 November.** The sampler on `main` has changed since 5290373 (the merges of pull requests 47, 50 and 51 and of the grouped prior stack, 41 and 44 to 46, all touch the sampler files), so the same seeds give different draws from the same posteriors. Posterior means in the diagnostics tables moved by at most 0.05, 0.06 and 0.08 posterior standard deviations in the perfect, default and longer alternative fits (medians 0.015, 0.011 and 0.010). The R-hat change itself does not alter draws: seeded fits are identical on `main` and on this branch.
- All eleven bundle verifiers, the WAIC verifier and the source-check tests pass. `verify_diagnostics.R` pinned 2 flags in the longer alternative fit and now pins 3.
- The WAIC validation tables are in `rank-rhat-rebuild-validation/`. `community-prior-validation/` keeps the 4 November tables.
- The optional score check was also run (`logs/39-prediction-verify-score-mcse.log`): the Monte Carlo standard error of the paired Brier difference is 0.00023 (0.00026 before).

### Convergence of each fit

- Perfect observation: 31 parameters, none flagged, largest R-hat 1.002, smallest ESS 2,096.
- Default priors: 101 parameters, none flagged, largest R-hat 1.005 (1.006 before), smallest ESS 890 (907).
- Alternative priors, longer fit: 3 of 100 flagged, all OTU_6 and all for R-hat only: `theta0` (R-hat 1.015, ESS 433), `beta0_psi` (1.014, 769) and the collection intercept (1.012, 491). Before: 2 flagged, the collection intercept (1.016, 343) and `theta0` (1.014, 385), each on both screens. No parameter of this fit now has an ESS under 400.
- One-factor prediction fit: 101 parameters, none flagged (2 before), largest R-hat of a species' average predicted probability 1.007, smallest ESS 872.
- Unbalanced fit: no parameter flagged, largest R-hat 1.007 (1.009).

### Lessons

Lessons 0, 2, 3 and 4 were re-rendered against the archive's library. Most changes are inline values that moved in the last digit or two. The sentences below were edited, because the new statistic or the new fits made them wrong:

- Lesson 2, line 292, and Lesson 3, lines 148, 173 and 175: the package's R-hat is now described as the rank-normalised one, and the end-of-fit warning as 1.05.
- Lesson 3, line 213. Old: "For example, `theta0` for OTU_6 has a low effective sample size even though its Rhat is below 1.01. Looking at Rhat alone would miss that warning. The first environmental slope for OTU_6 is flagged for Rhat instead." This was already listed above as stale. It now names the flagged parameters and their species from the table, says that each is flagged for R-hat while its ESS passes, and says why flags come together for one species. The render stops if the flags belong to more than one species.
- Lesson 4, line 395. Old: "PR #14 merged on 7 October 2026. We rebuilt this three-sample survey with the same seeds, priors and MCMC schedules. All six fits' posterior results were identical to those in the previous archive." Now: "This three-sample survey and its fits were last rebuilt on 5 December 2026, with the same seeds and MCMC schedules as before."
- Lesson 4, line 418. Old: "The nominal advantage changes from about 0.47 points with 1,000 draws to 1.31 with 4,000. In the larger check, its across-site SE is about 0.76 and its approximate Monte Carlo SE is 0.73." Those were the 7 October numbers. The values are now inline from the saved table: -0.37 with 1,000 draws and 0.61 with 4,000 (1.68 and 1.45 on 4 November), SE 0.65, Monte Carlo SE 0.75. The sentence adds that the sign depends on the number of draws when it does.
- Lesson 4, line 420. Old: "Both models flag 99 of the 100 sites." Now inline: 98 for the one-factor fit and 100 for the two-factor fit.
- Lesson 4, line 439: the hard-coded Monte Carlo standard error 0.00026 is now 0.00023, and the step name is "39-prediction-verify-score-mcse". The difference is now 1.9 of those standard errors from zero (1.7 as rendered before).

Checked and still true without an edit:

- Lesson 2, line 294: OTU_6's field-contamination rate is still the parameter that was slow to agree across chains.
- Lesson 2, line 330, inline: the alternative-prior fit has 3 parameters outside one screen or the other, largest R-hat 1.015, smallest ESS 433.
- Lesson 3, line 292: the lowest `theta0` ESS still belongs to OTU_6, so the trace figure still shows OTU_6. Line 316, inline: its ESS is now 433.
- Lesson 3, line 748, inline: the generating curve lies inside the band for six of ten species (five on 4 November).
- Lesson 4, line 304: the paired Brier difference is 0.00043 (0.00021), still "slightly favouring the fit with two". Line 358: "There are no flagged rows under these checks" is now true of the parameter table as well.

Not done here:

- The other suggestions listed above for the 4 November build (for example Lesson 2's displayed `b0_prior = "fixed"` and the README lines) are still Doug's to decide.
- The TODO note on the ordination contribution (correlations and slopes from `output-lesson.rds`) should be rechecked against the new bundle.
- `dev/simstudy/vignette-lesson/test_lesson_links.R` stops because it looks for `vignettes/occJSDM.Rmd`, which no longer exists. That is older than this rebuild.

