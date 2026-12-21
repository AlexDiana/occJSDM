# Community mean for covariate effects (b_mean): record

## Identity with main

This section records that, with `b_mean` off, fits and simulator outputs are identical to those of main. The baseline is commit 6573422 (main, where the branch was cut). The branch library was installed from commit 184eac8 (the branch head when the check was run). It was run again after the final-review fixes, with a library installed from commit ec1b503 (all sixteen names identical again).

`identity.R` is run once against a library built from each commit (`Rscript --vanilla identity.R --lib PATH --out FILE`). Every fit uses the tier-1 chains (2 chains, 20 burn-in, 20 kept, no thinning), one thread, and `set.seed(11L)` plus `occJSDM:::setOccJSDMSeed(11L)` immediately before it. The two saved files are compared name by name with `identical()`. The fixture helpers are copied into the script, so both libraries run the same helper code; they did not change between the two commits.

The sixteen names:

- `fixed_binary_plain`, `fixed_binary_spatial`, `fixed_continuous_plain`, `fixed_continuous_spatial`, `fixed_occupancy_plain`, `fixed_occupancy_spatial`, `fixed_two_stage_plain`, `fixed_two_stage_spatial`: the whole `results_output` of a fixed-prior fit
- `grouped_binary_embedding`, `grouped_occupancy_embedding`, `grouped_binary_noembedding` (`b_prior = "grouped"`, no embedding): the whole `results_output` of a grouped fit
- `sim_binary`, `sim_continuous`, `sim_occupancy`, `sim_two_stage`, `sim_grouped`: the whole list returned by the simulator

Result: `identical()` is TRUE for all sixteen names. No configuration stopped with an error in either library, and the saved `results_output` objects hold no timing, so nothing was left out of the comparison.

## Timing

Run on 5 December 2026 from 06:22:43 GMT, at commit bd78fa8 (library and scripts, tree clean), into the results folder's `timing/`. Six fits, one per model type and arm, on replicate 901, which the study does not use: 4 chains of 5,000 burn-in and 5,000 kept sweeps, one thread, 5 workers. Power: mains, Low Power Mode off. No other R job was running; Backblaze was uploading on about one core when the run started. All six fitted in 8.5 minutes, and all six records are complete with no error (the plain arm has no constant, as expected). No estimate, interval or R-hat was read.

Wall time and peak memory per fit:

- binary, plain: 106 s, 683 MB
- binary, mean: 112 s, 691 MB
- occupancy, plain: 332 s, 631 MB
- occupancy, mean: 332 s, 631 MB
- two-stage, plain: 444 s, 695 MB
- two-stage, mean: 404 s, 789 MB

Cost of the study, for each model type 100 fits times the mean wall time of its two timing fits, divided by 5 workers: binary 36 minutes, occupancy 111 minutes, two-stage 141 minutes, about 4.8 hours in all (stage 1 about 36 minutes, stage 2 about 4.2 hours). Peak memory stays under 0.8 GB per worker, so about 4 GB for five.

Decision: the total is well under the spec's limit of about a day, so the study goes on as specified, with 50 replicates and chains of 5,000 and 5,000.

## Stage 1

Predictions committed at 2026-12-05 08:46:40 GMT (f5a5611). The run log's first line is 2026-12-05 08:54:30 GMT, so the predictions came first. Library commit bd78fa8, scripts at f5a5611 (tree clean), mains power, Low Power Mode off, no other R job running. 100 binary fits (2 arms by replicates 1 to 50), 4 chains of 5,000 and 5,000, 5 workers; all 100 fitted in 42.0 minutes with no error. Summary: `summarise.R --dir RES/stage1 --stage 1`, written to `stage1/summary-stage1.txt` and `stage1/per-fit-stage1.csv` in the results folder.

Reading: **no shortfall to fix in this design.** The `plain` arm's average estimate for covariate 1 is 0.472, which is not under the 0.45 line. By the spec's rule stage 2 is not launched, and Doug decides whether to change the truth.

The control itself holds: the `mean` arm passes every part in binary fits.

- Mixing: 50 of 50 fits with both community averages under an R-hat of 1.1 (need 45).
- Gain, covariate 1 (truth 0.5): mean error 0.005, covered in 46 of 50 (need 44).
- Honest at zero, covariate 2 (truth 0): mean error -0.015, covered in 49 of 50.
- No harm (reported in stage 1, not judged): pooled single-species coverage 0.942 in both arms, over 3,000 rows each.

Reported, not judged:

- The `plain` arm: covariate 1 estimate 0.472 (mean error -0.028), covered in 48 of 50; covariate 2 mean error -0.014, covered in 49 of 50; 50 of 50 fits mixed.
- Scatter at zero, paired by replicate: standard deviation of the covariate 2 error 0.055 in both arms, root mean square 0.057 (`mean`) against 0.056 (`plain`), correlation 0.97 between the arms. The `mean` arm was further from 0 in 33 of 50 pairs.
- R-hat of the constant (`mean` arm): median 1.003 and 1.004, largest 1.018, all 50 under 1.1 for both covariates.
- Largest R-hat over species' effects: median 1.005 in both arms, largest 1.017 (`mean`) and 1.012 (`plain`).
- Wall time per fit about 2 minutes (median 126 to 128 s), peak worker memory up to 0.9 GB.

Against the predictions:

- Shortfall: predicted 0.46 to 0.49, with "no shortfall" more likely than not; got 0.472 and no shortfall. The `plain` arm's coverage for covariate 1 was predicted at 40 to 48 of 50; got 48.
- Mixing: predicted at least 48 of 50; got 50.
- Gain: predicted an error under 0.02 and 45 to 49 of 50 covered; got 0.005 and 46.
- Honest at zero: predicted an error under 0.02 and 45 to 49 covered; got -0.015 and 49.
- No harm: predicted the arms within 0.01 of each other and both at about 0.90 to 0.94; got 0.942 in both, just above the range.
- No result was a surprise by the file's own definitions.

What this means: with true effects that vary across species as widely as the harness's standard truth (a standard deviation of about 1 to 2 on the logit scale), the default prior's pull of the community average towards zero is small, about 6% of a true average of 0.5, and its intervals still cover. The shortfall of the binary evidence, made with a spread of about 0.5, is not reproduced. The spec names the alternative: a truth with a narrower spread, which needs a larger change to the simulator and is Doug's decision.

## Stage 1 under the narrower truth

Under the spec's amendment of 5 December 2026: each covariate's true effects have a spread across species of exactly 0.5. Predictions for this truth committed at 2026-12-05 10:02:00 GMT (2a317e7). The run log's first line is 2026-12-05 10:10:49 GMT, so the predictions came first. Library commit e5c17af (`lib-e5c17af` in the results folder), scripts at 2a317e7 (tree clean), mains power, Low Power Mode off, no other R job running. 100 binary fits, 4 chains of 5,000 and 5,000, 5 workers; all 100 fitted in 44.6 minutes with no error. Summary: `summarise.R --dir RES/stage1-narrow --stage 1`, written to `stage1-narrow/summary-stage1.txt` and `stage1-narrow/per-fit-stage1.csv` in the results folder.

Reading: **no shortfall to fix in this design**, again. The `plain` arm's average estimate for covariate 1 is 0.461, which is not under the 0.45 line. By the spec's rule stage 2 is not launched, and the next step is Doug's.

The control holds: the `mean` arm passes every part in binary fits.

- Mixing: 50 of 50 fits with both community averages under an R-hat of 1.1.
- Gain, covariate 1 (truth 0.5): mean error 0.005, covered in 48 of 50.
- Honest at zero, covariate 2 (truth 0): mean error -0.011, covered in 48 of 50.
- No harm (reported in stage 1, not judged): pooled single-species coverage 0.953 (`mean`) against 0.954 (`plain`), over 3,000 rows each.

Reported, not judged:

- The `plain` arm: covariate 1 estimate 0.461 (mean error -0.039), covered in only 39 of 50, fewer than the 44 the rule asks of the `mean` arm; covariate 2 mean error -0.011, covered in 47 of 50; 50 of 50 fits mixed.
- Scatter at zero, paired by replicate: standard deviation of the covariate 2 error 0.035 (`mean`) against 0.033 (`plain`), a ratio of 1.04; root mean square 0.036 against 0.035; correlation 0.90. The `mean` arm was further from 0 in 22 of 50 pairs.
- R-hat of the constant: median 1.000 and 1.001, largest 1.002, all under 1.1.
- Largest R-hat over species' effects: median 1.001 (`mean`) and 1.002 (`plain`), largest 1.003 in both.
- Wall time per fit about 2 minutes (median 132 to 133 s), peak worker memory up to 0.9 GB.

Against the predictions for this truth:

- Shortfall: predicted an estimate of 0.33 to 0.43 and an 85% chance that the shortfall would be shown; got 0.461 and no shortfall. That prediction fails, and by the file's own definition (an estimate of 0.45 or more) it is a surprise. The reasoning behind it, that the leftover scale held near 0.33 would pull each species' effect strongly towards zero, overstated the pull: narrowing the spread from about 1 to 2 down to 0.5 moved the `plain` arm's error only from -0.028 to -0.039.
- The `plain` arm's coverage for covariate 1: predicted 10 to 35 of 50; got 39, above the range.
- Mixing: predicted at least 48 of 50; got 50.
- Gain: predicted an error under 0.03 and 44 to 49 covered; got 0.005 and 48.
- Honest at zero: predicted an error under 0.03 and 44 to 49 covered; got -0.011 and 48.
- No harm: predicted the `mean` arm at or above the `plain` arm, by 0 to 0.05; got 0.001 below, within the 0.02 of the rule but outside the predicted range.
- Cost at zero, reported only in stage 2's predictions: a ratio of root mean square errors of about 1.1 to 1.5 was expected there; in these binary fits it is 1.04.

What this means: under both truths the default prior's community average falls short by only 6% to 8% in binary fits of this size, well short of the quarter seen in the binary evidence. Under the narrower truth the shortfall is enough to cost coverage (39 of 50 against 48 of 50 with the constant), but not enough to cross the 0.45 line that the spec chose as the sign of the problem. The binary evidence was made with a different simulator, 4 latent traits and chains of 2,000 and 2,000, and something in that design other than the spread made the shortfall larger. The constant itself did everything the control asks under both truths, at no measurable cost at zero in binary fits.

## Stage 2 under the narrower truth

Launched under the spec's amendment of 5 December 2026 on the gate to stage 2, which was written after seeing the stage 1 result it lets through (the `plain` arm covered covariate 1 in 39 of 50). The amendment and revised stage 2 predictions were committed at 2026-12-05 11:30:42 GMT (a98243c). The run log's first line is 2026-12-05 11:55:32 UTC, so they came first.

Where it ran: a Claude cloud session, at Doug's request, from the branch at a98243c (library and scripts; tree clean). Linux, 4 virtual CPUs (Intel Xeon at 2.1 GHz), 15 GB, R 4.6.2, reference BLAS and LAPACK 3.12.0, 4 workers. 200 fits (occupancy and two-stage, both arms, replicates 1 to 50), 4 chains of 5,000 and 5,000; all 200 fitted in 602.9 minutes with no error, in one run with no restart. The records came back on the orphan branch `claude/bcm-stage2-narrow-results` (ead458a), by way of a private transfer repository, and were copied unchanged into `stage2-narrow/` in the results folder. Peak memory was not recorded, because the tool that reads it exists only on the Mac.

Data across machines: the simulated data's checksums differ from the laptop's for the four replicates compared (occupancy and two-stage, replicates 1 and 50). The cloud session compared them part by part (`md5-parts-cloud.txt` and `md5-parts-laptop.txt`, the latter run on the laptop): every simulated count is identical, and the traits and covariate values differ only from about the 15th significant digit, from the different machine's arithmetic. The brief said to stop on any checksum difference; the run went ahead after the part-by-part comparison. The fits are therefore on the same data up to rounding, not number for number. Re-running the summariser on the laptop over the same records gives the same summary, and per-fit values that differ by at most 1e-12.

Verdict: **passes**, in occupancy and in two-stage fits. Every part of the rule passes in both.

Occupancy fits, `mean` arm:

- Mixing: 50 of 50 fits with both community averages under an R-hat of 1.1.
- Gain, covariate 1 (truth 0.5): mean error -0.003, covered in 47 of 50.
- Honest at zero, covariate 2 (truth 0): mean error 0.009, covered in 48 of 50.
- No harm: pooled single-species coverage 0.953 against 0.945 for `plain`.

Two-stage fits, `mean` arm:

- Mixing: 50 of 50.
- Gain: mean error -0.013, covered in 47 of 50.
- Honest at zero: mean error -0.015, covered in 47 of 50.
- No harm: pooled single-species coverage 0.958 against 0.944 for `plain`.

Reported, not judged:

- The `plain` arm falls well short in both: covariate 1 estimated at 0.376 in occupancy fits (mean error -0.124) and 0.351 in two-stage fits (-0.149), about a quarter to 30% too small, covered in only 29 of 50 in each. This is the size of shortfall seen in the binary evidence. At zero it is honest: mean errors 0.005 and -0.010, covered in 47 of 50 in each.
- Cost at zero, paired by replicate: the `mean` arm's estimates for covariate 2 scatter more than the `plain` arm's. Root mean square error 0.070 against 0.061 in occupancy fits (ratio 1.13 in standard deviation) and 0.072 against 0.059 in two-stage fits (ratio 1.21); the `mean` arm was further from 0 in 32 and 33 of 50 pairs. Both arms' intervals cover at zero at about the nominal rate.
- R-hat of the constant: largest 1.007 and 1.008, all 50 fits of each type under 1.1 for both covariates.
- Largest R-hat over species' effects: medians 1.009 (`mean`) and 1.014 (`plain`) in occupancy fits, 1.010 and 1.015 in two-stage fits; the largest single value was 1.099 (`plain`, occupancy). No fit of either arm went over 1.1.
- Occupancy probability error (mean absolute): median 0.159 (`mean`) against 0.161 (`plain`) in occupancy fits, 0.175 against 0.177 in two-stage fits.
- Wall time per fit on the cloud machine: median about 590 s (occupancy) and 840 s (two-stage).

Against the predictions:

- Mixing: predicted at least 46 of 50 (occupancy) and 45 of 50 (two-stage); got 50 and 50. The part Claude was least sure of passed with room to spare.
- Gain: predicted an error under 0.04 and 44 to 49 covered; got -0.003 and 47, and -0.013 and 47.
- Honest at zero: predicted an error under 0.04 and 44 to 49 covered; got 0.009 and 48, and -0.015 and 47.
- No harm: predicted the `mean` arm at or above the `plain` arm; it was above by 0.008 and 0.014.
- The `plain` arm's estimate of covariate 1: the original prediction (0.28 to 0.42) held; the revision written after stage 1 under the narrower truth (0.42 to 0.47) fails, because the shortfall in occupancy fits was much larger than in binary fits. Its coverage (29 of 50 in each) is inside both the original (5 to 30) and the revised (25 to 42) ranges.
- Cost at zero: the revised ratio of 1.0 to 1.2 held for occupancy fits (1.13) and was just exceeded in two-stage fits (1.21); the original 1.1 to 1.5 held for both.
- Occupancy probabilities: predicted the `mean` arm lower by 0 to 0.01; it was lower by about 0.002.
- Verdict: predicted a pass, with about a three-in-five chance; it passes.

## Verdict

**Passes**, under the narrower truth: all four parts pass in occupancy and in two-stage fits. In the spec's words, the option is fit to be considered as a default, with the measured cost at zero in front of Doug and Alex. It is not made a default by this work.

How the verdict was reached, in order:

- Under the harness's standard truth (each covariate's effects spread across species with a standard deviation of about 1 to 2), stage 1 read **no shortfall to fix in this design**: the default prior's binary estimate of a true community average of 0.5 was 0.472. Stage 2 was not run under that truth, so how the default prior does in occupancy fits there is not known.
- Doug then chose a narrower truth (spread exactly 0.5, as in the binary evidence). Stage 1 under it again read no shortfall by the spec's line (0.461), but the default prior's intervals covered the truth in only 39 of 50 replicates.
- Doug amended the gate to stage 2 so that coverage under 44 of 50 also counts as the shortfall. **That amendment was written after seeing the result it let through.** Nothing in the pass rule itself changed.
- Stage 2 under the narrower truth, run in a cloud session on the same data up to rounding: passes in both model types.

Each prediction is set beside what happened in the section of its stage. In brief: the predictions for the option (mixing, gain, honest at zero, no harm, and the pass) held throughout; the predictions for the default prior's shortfall failed twice in binary fits, where it was smaller than Claude expected, and the revised one failed once in occupancy fits, where it was larger.

## What was reported and not judged

The cost at zero, in plain terms. When a covariate's true community average is zero, the option's estimate of it is a little noisier than the default prior's: off by about 0.07 on average (root mean square) against about 0.06, that is 15% to 22% more error in occupancy and two-stage fits, and about the same (0.036 against 0.035) in binary fits. Both are honest there, covering the truth in 47 or 48 of 50. When the true average is 0.5, the default prior is off by 0.12 to 0.15 in occupancy and two-stage fits and misses the truth in 21 of 50 replicates, while the option is off by under 0.015 and misses in 3. How much the extra noise at zero matters depends on how often real community averages are near zero, which is for Doug and Alex. No break-even point was computed from these fits.

The other numbers reported and not judged are in each stage's section: every number of the `plain` arm, the R-hat of the constant (never over 1.02 in any fit), the largest R-hat over species' effects (never over 1.1 in any fit of either arm), and the error of the occupancy probabilities (about 0.002 lower with the option).

## Limits

- **One design.** 200 sites, 30 species, 3 field samples, two covariates, no spatial term, ordinary communities in which no species has an occupancy probability under 0.1. Rare communities, where the intercepts' community mean was hardest to mix, are not covered, nor are spatial or count fits.
- **The truth was chosen to show the problem.** The pass is under a spread of 0.5, chosen to match the evidence in which the problem was seen. Under the harness's wider spread the default prior's shortfall in binary fits was small, and occupancy fits were not run there. The result says what the option does where the default prior falls short, not how often real communities are like that.
- **The gate was amended after a result.** See *Verdict*.
- **Fifty replicates.** A pass rules out bad undercoverage, not all of it (see the spec's *How fair the thresholds are*).
- **Latent traits.** The fits use 2 latent traits, the number simulated. The package would choose 1 for this design.
- **Two machines.** Both stage 1 runs and the timing run were on the laptop; stage 2 under the narrower truth ran on a Linux cloud machine with a different arithmetic library, on data equal to the laptop's up to about the 15th significant digit.

## Where the files are

- Fit records and summaries, in the main checkout's git-ignored results folder `dev/simstudy/results/b-community-mean-20261204/`: `timing/`, `stage1/` (standard truth), `stage1-narrow/` and `stage2-narrow/`. The orphan branch `claude/bcm-stage2-narrow-results` (ead458a) that brought the stage 2 records back was deleted from GitHub on 5 December 2026, at Doug's request, after every file was checked identical to the copy in the results folder.
- Libraries: `lib/` from bd78fa8 (timing and stage 1 under the standard truth), `lib-e5c17af/` (stage 1 under the narrower truth). Stage 2 used a library built in the cloud session from a98243c, whose package code equals e5c17af's.
