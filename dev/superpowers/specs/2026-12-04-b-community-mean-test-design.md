# A community mean for covariate effects under the default prior: the option and its test in occupancy fits

Date: 4 December 2026. Status: design written by Claude at Doug's request ("propose the design for the community-mean test", then "Yes, write it") on 4 December 2026. Approved by Doug on 4 December 2026, with the four choices below decided by him. Nothing is built or run.

## Purpose

Under the default prior, the effects of one covariate across species are regressed on the traits and the latent traits with no constant. Nothing lets the community-average effect of a covariate sit away from what the traits predict, so the average is pulled towards zero. This design adds the constant as an option that is off by default, and tests it in occupancy and two-stage fits. The test decides whether the option is fit to be considered as a default. It does not make it one.

## The evidence so far

All of it is from binary fits, run outside this repository on simulated species. `TODO.md` records it in the entry *A community mean for covariate effects under the default prior*.

- With a true community-average effect of 0.5 on the logit scale, the default prior read the average about a quarter too small, and its 95% intervals covered it in 27% to 62% of replicates. The grouped prior, which has the constant, read it at 0.99 of the truth.
- Where the true average is zero, the default prior has the smaller error. By a rough calculation the two break even at a true average of about 0.2.
- That evidence does not show what the constant alone does, because the grouped prior differs from the default in more than the constant.
- In that evidence the fits had four latent traits and the default prior still fell short, so latent traits did not stand in for the constant there.

## What Doug decided

Doug, 3 December 2026, answering in Alex's place: the constant stays out of the default prior until it has passed a test in occupancy fits. In occupancy fits a community mean reaches the data only through the hidden occupancy states. That is the structure that kept the intercepts' community mean, `mu_b0`, from mixing until a sampler step was added for it (`R/b0_shift.R`).

## Goals

- An option that adds the constant to the default prior, and changes nothing when it is off.
- A simulator setting that gives a covariate a known true community-average effect.
- A test, with its pass rule fixed before any fit, that says whether the option recovers a non-zero average, stays honest at zero, mixes, and does no harm, in occupancy and two-stage fits.
- A record that Doug and Alex can read to judge the cost at zero, which the test measures and does not judge.

## Not goals

- Making the constant the default. That is a later decision by Doug and Alex.
- A new sampler step for the constant. If it does not mix, the test says so and stops.
- Any change to the grouped prior, which already has the constant.
- Rare communities, spatial fits, and count fits. The test covers ordinary communities with no spatial term.
- Changes to the lessons.

## What must not happen

- A fit with the option off must draw exactly what it draws on `main` at the branch point (`6573422`), number for number.
- No pass rule, threshold or reading in this document may change after the first study fit has started.
- No study fit may start before the predictions file is committed.
- The laptop runs at most five fitting workers in total, across everything running on it.
- No script is edited while jobs started from it are running.

## Approaches

Three ways to get the constant were considered.

- **A. Add the switch to the default prior (chosen).** It is the only way to see what the constant alone does. The change is small: the constant is one more column in the regression that the sampler already runs.
- **B. Use the grouped prior with no embedding.** It needs no new code. But that prior differs from the default in its scales and in its sampler, and its extra sampler moves run only in binary fits. A bad result in an occupancy fit could not be pinned on the constant.
- **C. Both, as three arms.** It costs half as many fits again and answers a question (default against grouped) that this decision does not turn on.

Doug chose A when he approved the outline on 4 December 2026.

## The option

- **Setting.** `listPriors$b_mean`, with the values `"zero"` (the default, today's prior) and `"community"` (the constant is added). The name follows `b0_prior = "community"` for the intercepts. Doug confirmed the name (see *Choices that are Doug's*).
- **What it does.** With `"community"` under the default prior, the trait matrix used for the covariate effects gains a leading column of ones, as it already does under the grouped prior (`Tr_b` in `R/runOccJSDM.R`). The first row of the trait-effect matrix is then the constant for each covariate. Nothing else in the sampler changes. The spatial side keeps its own trait matrix without the constant.
- **Its prior.** Normal(0, 1), the prior the default already gives to every trait effect. No new prior setting.
- **Where it is allowed.** Every model type the default prior supports. It needs at least two species, and is an error with one. Under the grouped prior the constant is always there, so `"community"` is accepted and changes nothing, and `"zero"` given by name is an error.
- **The record.** `infos$coef_prior` says whether the fit has the constant.
- **Outputs.** No output function may mislabel or fail on such a fit. Two are known to depend on the leading row today, through `is_grouped_fit()` in `R/output.R`: the function that returns the trait effects must leave the constant's row out, and `returnCommunityResponse()` must work for a default-prior fit that has the constant. The others that call `is_grouped_fit()` concern the embedding and its scales and stay as they are.
- **Documentation.** One paragraph in the help for `listPriors` and one `NEWS.md` entry, both saying the option is experimental and off by default.

## The simulator change

`simulateOccJSDMData()` gains one optional entry in its JSDM parameter list, `b_mean`: one number per occupancy covariate. When it is given, each covariate's true effects are shifted so that their average across species is exactly that number. The spread between species is untouched. When it is absent the simulator draws nothing extra and returns exactly what it returns today for the same seed.

The average is set exactly, and not drawn around the number, so that every replicate has the same true community average. The thing being estimated is then the same in every replicate, which keeps the pass rule plain.

## The test

### What is compared

Two arms on the same data: the default prior as it is (`plain`), and the default prior with the constant (`mean`). Both fit 2 latent traits and 2 site factors, the numbers the data are simulated with, as the study harness does in `simstudy_fit()`. That is one latent trait more than the package would choose for this design, which makes it the harder test of the first risk below. Everything else is the package default, including the community mean for the intercepts. Doug decided the number of latent traits (see *Choices that are Doug's*).

### The truth

- 200 sites, 30 species, 2 occupancy covariates, 2 traits, no spatial term.
- Covariate 1 has a true community-average effect of exactly 0.5. Covariate 2 has exactly 0. One data set therefore shows both the gain and the cost.
- Everything else is the study harness's base setting (`SIMSTUDY_BASE` in `tests/testthat/helper-simstudy.R`), except 3 field samples per site in place of 2.
- Occupancy and two-stage data come from the same harness. Binary data are one row per site.

### The fits

- 4 chains of 5,000 burn-in and 5,000 kept sweeps. That is the package's default length, so the test is of what a user gets. The package's default is 2 chains, and 4 are used here so that R-hat is a sounder check.
- 50 replicates. The two arms of a replicate fit the same data, which is checked by a checksum of the response table.
- One thread per fit, chains run one after another inside a worker.

### Two stages

- **Stage 1, the binary control:** 2 arms by 50 replicates, 100 fits. Binary fits are where the evidence so far comes from, so this stage checks that the test is set up to see what has been seen.
- **Stage 2, the question:** occupancy and two-stage, 2 arms by 50 replicates each, 200 fits.

Stage 1 is read before stage 2 is launched. The readings of stage 1 are fixed here, before any fit:

- **The control holds** if the `mean` arm passes the mixing, gain and honest-at-zero rules below in binary fits. If it does not, the verdict is "the test is not valid as run". Stage 2 is not launched, and the cause is reported. No refit is made: a constant that does not mix in binary fits at the default length is a finding for Doug to see first.
- **The shortfall is shown** if the `plain` arm's average estimate for covariate 1 is under 0.45, that is under 0.9 of the truth. If it is not, the design does not reproduce the problem. Stage 2 is not launched, and Doug decides whether to change the truth (see *Risks and limits*).

### Timing first

Before stage 1, a timing run of six fits (one per model type and arm) on seeds that the study does not use. Only three things are read from it: the wall time, the peak memory, and that each fit wrote a complete record. If it shows that the 300 fits would take more than about a day on five workers, the work stops and Doug decides whether to cut replicates or chain length. Any such change is written into this document before stage 1 starts. If the chain length is cut, what happens when a part fails at the shorter length is written here too, since a failure there would not be a failure at the default length.

### What each fit saves

- For each covariate, the draws of the community average, which is the mean across species of that covariate's effects, by chain.
- For each species and covariate: the true effect, the posterior mean, and the 95% interval.
- The largest R-hat over the species' effects.
- The mean absolute error of the occupancy probabilities against the truth, in occupancy and two-stage fits. A binary fit returns none, so the entry is empty there.
- The seed, the checksum of the data, the commit, the wall time, and any error.

The quantity judged is the community average of the species' effects, which exists in both arms. The constant itself exists only in the `mean` arm and is saved for the record, not judged.

## The pass rule

The rule applies to the `mean` arm. It is judged separately for occupancy and for two-stage fits, and the option passes only if all four parts pass in both.

- **Mixing.** In at least 45 of the 50 fits, both community averages have R-hat under 1.1, by the package's `computeRhat()`.
- **Gain.** For covariate 1 (truth 0.5): the mean error over replicates is under 0.05 in size, and the 95% interval covers the truth in at least 44 of 50 replicates.
- **Honest at zero.** For covariate 2 (truth 0): the same two conditions.
- **No harm.** The share of single-species effects whose 95% interval covers the truth, pooled over species, covariates and replicates, is no more than 0.02 below the `plain` arm's.

A fit that ends in an error is handled as follows. In the two counts (45 of 50, and 44 of 50) it counts as not passing. The mean error and the pooled coverage are computed over the replicates in which both arms finished. If more than 2 of the 50 replicates of a model type have an errored fit in either arm, that model type is not judged: its verdict is "not valid as run", and the errors are fixed or reported before anything else.

### How fair the thresholds are

- An interval that truly covers 95% of the time falls under 44 of 50 about once in 85 tries. With four coverage checks the chance of at least one false failure is about 5%.
- An interval that truly covers 62% of the time, the best the default prior managed in the evidence so far, essentially never reaches 44 of 50.
- The rule is weak against mild trouble: an interval that truly covers 80% passes about one time in ten, and one that covers 90% passes about three times in four. A pass therefore rules out bad undercoverage, not all of it. The record gives the counts so that a reader can judge.
- The no-harm part is relative because single-species intervals under the default prior are known to undercover somewhat in the harness's designs, for reasons that are not this option's doing.

### What is reported and not judged

- The extra scatter of the `mean` arm at zero, against the `plain` arm, paired by replicate. Some extra scatter is expected. How much is acceptable depends on how often real community averages are near zero, which is a judgement for Doug and Alex.
- Every number of the `plain` arm, beside the `mean` arm's.
- The R-hat of the constant, and the largest R-hat over the species' effects, in both arms.
- The error of the occupancy probabilities, in both arms.

### If mixing fails

No refit at a longer length is made. The fits are already at the package's default length, so a mixing failure is a failure of the option as a user would meet it. The verdict for that model type is "fails", and the part named is mixing. Its other three parts are still reported, marked as not to be trusted, because intervals from chains that have not mixed are not. No sampler change is made or proposed inside this work.

## The verdict

- **Passes:** all four parts pass in occupancy and in two-stage fits. The option is then fit to be considered as a default, with the measured cost at zero in front of Doug and Alex.
- **Fails:** any part fails. The report names the part and the model type and uses the word "fails".
- **Not valid as run**, or **no shortfall to fix in this design:** the two stage 1 outcomes above.

## Predictions first

Before stage 1, a file `PREDICTIONS.md` in the study folder states what Claude expects for each part of the rule in each model type, and what would count as a surprise. It is committed before the first study fit starts, and the record shows the commit time against the first line of the run log. The timing run does not count as a study fit.

## Order of work

1. The option, with its tests, and the identity check against `main`.
2. The simulator setting, with its tests.
3. The study driver and the summariser, tried on the timing run.
4. Predictions committed.
5. Stage 1 launched, detached from the session, and read.
6. Stage 2 launched, if stage 1 allows it, and read.
7. The record, and a report to Doug.

Steps 1 to 3 are code and can be reviewed before any long run. The draft pull request is opened when they are done (see choice 3). Doug is told before each launch.

## Tests

- The option: the setting is validated; a fit with it has one more row of trait effects; the constant's row is left out of the trait effects that are returned; `returnCommunityResponse()` works on such a fit; one species is an error; the grouped prior's handling is as stated above.
- Identity: with the option off, fixture fits of each model type the package supports, with and without a spatial term, and grouped fits with and without an embedding, are identical to `main`.
- The simulator: without `b_mean` the output is identical to today's for the same seed; with it, each covariate's true effects average exactly the number given and their spread is unchanged.
- The whole suite passes, with the same expected skips as on `main`.

## Where it lives

- Branch `claude/b-community-mean`, in the worktree `.worktrees/b-community-mean`, cut from `main` at `6573422`.
- Study scripts, predictions and the record in `dev/simstudy/b-community-mean-20261204/` on the branch. The fits' output goes to the main checkout's git-ignored results folder, under `dev/simstudy/results/b-community-mean-20261204/`, and not into the worktree, so that removing the worktree cannot delete it.
- The study uses the harness's own random-number stream, so that its data can be reproduced by the harness.
- Long runs are started detached from the session, with the machine kept awake, on R 4.6.1, and the power mode is checked and written down first.

## Choices that are Doug's

All four are decided. The one thing still open is the wording of the title after its prefix, where Claude's suggestion stands until Doug changes it.

### Choice 1: the name of the setting

Decided: `b_mean = "community"` (Doug, 4 December 2026).

### Choice 2: chain length

Decided: 4 chains of 5,000 and 5,000 from the start (Doug, 4 December 2026). Claude's first pick was 2,000 and 2,000, the length of the binary evidence, with a refit at the default length if mixing failed. Claude withdrew it for two reasons. Earlier studies in this harness found that short chains lower the coverage of species' effects whatever the prior, and the refit would have been set off by R-hat alone, so a coverage failure caused by the chain length would have been read as a failure of the option. The cost is two and a half times the sweeps, which the timing run prices before any study fit.

### Choice 3: the pull request

Decided: a draft pull request is opened once steps 1 to 3 are done, so that the code can be read before any long run (Doug, 4 December 2026). The alternative set aside was to push nothing until the study is read. The two prefixes in use, "Count model:" and "Grouped prior:", do not fit. Doug chose the prefix "Default covariate prior:" (4 December 2026). With it Claude suggests the title "Default covariate prior: a community mean (option and test)", typed with two spaces after the colon as in the other titles.

### Choice 4: how many latent traits the fits use

Decided: 2, the number the data are simulated with (Doug, 4 December 2026). The model is then right apart from the constant, and it follows the harness. The alternatives set aside were the package's own choice for this design, which is 1 and is what a user who sets nothing would get, and 4 as in the binary evidence. It is fixed for all 300 fits.

## Risks and limits

- **Latent traits may compete with the constant.** A latent trait whose values lean one way across species acts like a constant. With both in the model the two can trade off, and mixing could suffer even in binary fits. The mixing rule and the binary control are there to catch this.
- **Species' effects are more spread out here than in the evidence so far.** The simulator's standard truth gives each covariate a spread across species of about 1 to 2 on the logit scale, against about 0.5 in the binary evidence. The default prior's shortfall may be smaller or larger here. Stage 1 shows which, before stage 2 is paid for. If no shortfall appears, the alternative is a truth with a narrower spread, which needs a larger change to the simulator and is Doug's decision at that point.
- **One design.** One size, one effect size, ordinary communities, no spatial term. A pass says the option is sound here, not everywhere. Rare communities are where the intercepts' community mean was hardest to mix, and they are not covered.
- **Fifty replicates.** Enough to catch the large failures seen so far, not mild ones. See *How fair the thresholds are*.
- **Longer chains than the evidence so far.** The binary evidence used 2,000 and 2,000, so stage 1 is not an exact repeat of it. The default prior's shortfall is expected at either length, because it comes from the prior and not from the chains. That is an expectation, and stage 1 tests it.
- **Species' effects may not be fully converged even at this length.** An earlier study in this harness found many of them still above an R-hat of 1.01 at 10,000 kept draws. This is why the no-harm part compares the two arms at the same length, and why the largest R-hat over species' effects is reported for both.

## Left to the builder

- How the option is carried inside `coef_prior` and how `is_grouped_fit()` is split into what concerns the constant and what concerns the embedding.
- Whether the study adds cells to the harness's scenario grid or uses a driver of its own, as long as both arms fit the same data and the data can be reproduced.
- The layout of the per-fit record and of the summary tables.
- The wording of the help paragraph and the `NEWS.md` entry.

## Amendment of 5 December 2026: a narrower truth

Written by Claude on 5 December 2026 after stage 1 under the first truth was read, at Doug's request ("go with option 1", choosing this over stopping the test). Nothing above this section is changed by it.

### Why

Stage 1 under the first truth read "no shortfall to fix in this design" (`RECORD.md`, section *Stage 1*): the `plain` arm's estimate of covariate 1 was 0.472, not under 0.45, while the `mean` arm passed every part of the control. That reading stands. The spec's *Risks and limits* named the cause in advance: the harness's standard truth spreads each covariate's effects across species with a standard deviation of about 1 to 2 on the logit scale, against about 0.5 in the binary evidence, and with a wide spread the default prior's pull of the community average towards zero is small. This amendment adds a second truth in which the spread is that of the evidence, so that the question the test was built for can be asked.

### The narrower truth

- Everything as in *The truth* above, and the same draws: the data are simulated from the same seeds, with the same seed label per model type, so a replicate's intercepts, traits, latent traits, covariates and detection settings are those of the first truth.
- After the effects are drawn, each covariate's effects across species are scaled about their average so that their standard deviation across the 30 species (`sd()`, divisor 29) is exactly 0.5. The community averages are then set to exactly 0.5 and 0 as before.
- Scaling a covariate's effects about their average is the same as scaling its trait effects, its latent-trait responses and its species leftovers by one factor and adding a constant, so the fitted model is still right in its structure apart from the constant. Its priors fit the narrower truth less well than the first: the scales of the trait effects, latent-trait responses and leftovers are the same for every covariate, while the truth's are scaled by a different factor for each. That is a property of this truth, not a fault in the fit.
- The intercepts, detection, latent site factors and everything else are unchanged. The intercepts keep their own spread.

### The simulator setting

`simulateOccJSDMData()` gains a second optional entry in its JSDM parameter list, `b_sd`: one positive number per occupancy design column, as for `b_mean`. When it is given, each covariate's true effects are scaled about their average so that their standard deviation across species is exactly that number; no random number is drawn. When it is absent the simulator returns exactly what it returns today. With both settings the scaling is done first and the shift second, so both numbers hold exactly. It needs more than one species. Embedding rows are not scaled. The name `b_sd` is Claude's suggestion and Doug may change it.

### The study under the narrower truth

- Two new stages, read exactly as stages 1 and 2 above: the same arms, fits, chain length, latent traits, replicates 1 to 50, pass rule, thresholds, handling of errored fits, and stage 1 readings (the control, and the shortfall line at 0.45).
- Output in new folders, `stage1-narrow/` and `stage2-narrow/` under the same results folder, so records of the two truths are never mixed. Each record names its truth, and the summariser refuses a folder whose records differ in truth.
- The library is installed again from the commit that adds `b_sd`, and the identity check is run again with it: with `b_sd` and `b_mean` both off, all sixteen configurations must still be identical to `main` at `6573422`.
- No new timing run: the fits are the same size and the chain length is unchanged, so the cost is the 4.8 hours already measured.
- Predictions for the narrower truth are added to `PREDICTIONS.md` and committed before the first fit under it.
- Doug is told before each launch.

### Limits this adds

- The spread is chosen to match the evidence in which the problem was seen. A result under this truth says what the constant does where the default prior falls short; it does not say how often real communities are like that.
- With a spread of 0.5, an intercept spread of 1 and the same detection settings, species differ less in their responses than in their prevalence. That is closer to the binary evidence and to ordinary communities with similar species, not to communities with strongly contrasting responses.

## Amendment of 5 December 2026, after stage 1 under the narrower truth: the gate to stage 2

Written by Claude on 5 December 2026 at Doug's request ("amend and run stage 2"), after stage 1 under the narrower truth had been read. **This amendment was written after seeing the result it lets through**, and the record must say so wherever stage 2 under the narrower truth is reported.

### What stage 1 showed

Under the narrower truth the `plain` arm's average estimate for covariate 1 was 0.461, not under the 0.45 line, so by the rule above stage 2 was not launched. But its 95% intervals covered the truth in only 39 of 50 replicates, against 48 of 50 for the `mean` arm, which passed every part of the control. The 0.45 line measures the size of the default prior's error; the harm that appeared is in coverage, which the line does not measure.

### The change

Under the narrower truth only, the shortfall counts as shown if the `plain` arm's average estimate for covariate 1 is under 0.45, **or** its 95% interval covers the truth in fewer than 44 of 50 replicates, the same count the pass rule asks of the `mean` arm. Under this reading stage 1 under the narrower truth shows the shortfall (39 of 50) and the control holds, so stage 2 under the narrower truth is launched.

Nothing else changes: stage 2's arms, fits, replicates, pass rule, thresholds, handling of errored fits and verdicts are those above. The reading of stage 1 under the first truth ("no shortfall to fix in this design", with coverage 48 of 50) stands, and this change would not alter it.

### Where stage 2 runs

In a Claude cloud session, at Doug's request, from the branch at the commit that adds this amendment, so that the laptop stays free. The machine differs from the laptop's (Linux, about 4 virtual CPUs, a different linear-algebra library), so fits are not number-for-number those the laptop would give; the simulated data are, and this is checked by comparing data checksums with ones computed on the laptop. The run uses at most 4 workers. The record states the machine, R version and linear-algebra library.
