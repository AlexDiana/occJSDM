# Simulation study of the grouped covariate prior: management criterion, version 3, draft

Drafted on 6 December 2026 by Claude, at Doug's request ("draft version 3"). It follows choice 4 of the ruling on the version 2 run (`simulation-grouped-prior-ruling-v2.md`), where version 3 of the management criterion was left open until the fixed prior's community mean had been tested. Nothing here is in force, and the contract files have not been changed. Doug has decided none of the five choices of section 4.

Parked on 6 December 2026, on Doug's say ("commit it as a parked draft"). It is kept so that the work is not lost, and it is not to be issued or run as it stands. What it would do is lift the stop on part 2 of the package design, so it has nothing to unblock until that part is wanted. Claude's suggestion, which Doug has not ruled on, is to take it up again when part 2 is to be started, and not before Alex has answered on PR 53 how the constant is to be carried, since his answer could change the comparison arms.

Results of this kind had been seen before this draft was written. Section 5 says exactly what, and how the proposed rule would score on them. Read it before weighing the rule.

## Why a new version is needed

- In the version 2 run the management criterion failed at one place: the community average, in the half of truth 4 where the true effect is zero. The grouped arm covered the truth in 94 of 100 replicates and both components arms in 100 of 100.
- Doug ruled on 3 December 2026 that the failure stands and that it is a limit of the criterion. The comparison arms use the fixed prior, which had no community mean for a covariate's effect, so it pulled the community average toward zero. Where the truth is zero that pull is toward the truth and the arms cover it too often. Where the truth is 0.5 they covered it in 27 and 32 of 100.
- The stop on part 2 of the package design (taxonomy) stays until the criterion is passed "in a form that can be failed fairly, on new fits and new seeds".
- The ruling named two ways to write that form. If the fixed prior gains the constant, the comparison arms are refitted with it and the relative rule stands. If it does not, the rule needs a clause for a comparison arm that covers above nominal.
- Since then the constant has been built as an option, `b_mean = "community"` in `listPriors`, off by default (draft PR 53). It was tested on 5 December 2026 and passed in occupancy and two-stage fits. Whether it becomes the default is with Alex and is not needed here: a comparison arm can set the option.

## 1. The proposed criterion

This is the text that would replace the management line of the design contract. Where a line depends on a choice of section 4, it is written as recommended and ends by naming the choice.

- Management effect, in truth 4, at three levels: each species' coefficient, the community average, and the trait slope. The true community average is the mean of the species' true effects. The community average and the trait slope are formed per draw from the species' coefficients, in every arm, as in the version 1 and version 2 runs.
- The comparison arms are the two components arms, fitted with the fixed prior and `b_mean = "community"` (choice 1).
- For each level and each half, coverage of the 95% interval under the grouped arm must be at least 0.93, and no more than 0.02 below each comparison arm. These are the thresholds of versions 1 and 2, unchanged.
- At the species level the rule must hold overall and in the lowest band of true prevalence, as in version 2.
- Under a true effect of zero, species' intervals under the grouped arm must exclude zero in no more than 7.5% of species-replicates, as in version 2.
- If a comparison arm itself falls below 0.93 at a level, that is reported as a finding about the fixed prior with the constant, and the grouped arm is judged against that arm on the relative rule alone, as in version 2.
- Each half has 200 replicates (choice 2).
- Confirmation (choice 2). If any management row fails in a half, that half is run once more: the same number of new replicates, on seeds no run has used, all arms. A row fails the criterion only if it fails in both runs. A row that passed the first run is not judged in the second. The second run's figures are reported in full, and so are the two runs pooled, which decide nothing.
- A row that fails is reported in the word "fails". If the criterion fails, the dataset owner reports to Doug and nothing further is built on the prior, as in version 2.

## 2. What changes against version 2, and what does not

Changes:

- The comparison arms gain the constant. This is the only change to any model that is fitted.
- The pin moves to a commit that holds the option (choice 3).
- Only truth 4 is fitted, in its two halves. Truths 1, 2 and 3 are not run again.
- Only the grouped arm and the two components arms are fitted, plus two kinds of fit that decide nothing: the two components arms without the constant (choice 4), and the measured-only arm as version 2 fitted it, which supplies the tolerance of the prediction score (choice 5). The raw arm is not fitted, since the management criterion does not use it and it would nearly double the run.
- The number of replicates, and the confirmation step (choice 2).
- New seeds throughout. None may have been used by the version 1 run, the version 2 run, the synthetic checks or any slice of them.

Unchanged, and taken from version 2 as issued:

- The design matrix (the real sites, measured covariates and embedding), the truth, its strengths and the number of species. Nothing is tuned.
- The blocked split, the rule for dropping species seen fewer than 3 times, and the pairing of arms on the same data.
- 4 chains of 5,000 burn-in and 5,000 kept iterations, and the number of latent traits the version 2 run used in every arm.
- The grouped arm: the grouped prior with the package defaults at the pin, including the staged start.
- The convergence rule, with its three fit sets. Parts (a) and (b) apply to the comparison arms, and the version 1 verdict is given first for every cell.
- What happens on failure, and the output contract's run record and tables, with the additions of section 8.

## 3. How often the rule fails by chance

The thresholds 0.93 and 0.02 were written on 17 November 2026 without working out how often an honest prior would fail them. With a fair comparison arm that question matters, so it is worked out here. These are calculations, not fits.

Assumptions: replicates are independent. Whether one arm's interval covers the truth is correlated at 0.3 with whether the other's does (a guess; figures for 0 and 0.6 are given where they differ much). A "row" is one level in one half. The four rows at the community level (the community average and the trait slope, in two halves) are treated as independent. The species-level rows pool thousands of species-replicates and are not counted here. The relative rule is worked out against one comparison arm. There are two, so the true chances of failing are somewhat higher than these.

One row, when both arms truly cover at 0.95 (an honest prior), chance that it fails:

- 100 replicates: 0.22 (0.13 from the absolute rule alone).
- 200 replicates: 0.15.
- 300 replicates: 0.10 (0.05 from the absolute rule alone).

One row, when the grouped arm truly covers at 0.90 and the comparison arm at 0.95, chance that it fails:

- 100 replicates: 0.88. 200 replicates: 0.95. 300 replicates: 0.98.

At least one of the four community-level rows fails, for an honest prior:

- 100 replicates: 0.63. 200 replicates: 0.47. 300 replicates: 0.34.

So the rule as written, run once, fails an honest prior more often than not at 100 replicates, and about one time in three at 300. A test like that cannot be passed fairly. Raising the replicates helps slowly, because 0.93 is close to 0.95.

With one confirmation run (a row fails only if it fails twice):

- One row, honest prior: 0.05 at 100 replicates, 0.02 at 200, 0.01 at 300.
- At least one of four rows, honest prior: 0.18 at 100, 0.08 at 200, 0.04 at 300.
- One row, grouped arm truly at 0.90: fails with chance 0.77 at 100, 0.91 at 200, 0.96 at 300.

The correlation guess moves the relative rule's figures: for an honest prior at 200 replicates, the relative rule alone fails with chance 0.15 at a correlation of 0, 0.11 at 0.3 and 0.05 at 0.6. A grouped arm that truly covers at 0.93 fails a row a little over half the time at any number of replicates, which is what a line at 0.93 means.

## 4. Choices that are Doug's

None is decided.

### Choice 1: the comparison arm

- Option A (recommended): the two components arms with `b_mean = "community"`, and the rule as section 1 has it. This is the ruling's first way. Both sides then have a community mean, and the comparison the contract always made is kept.
- Option B: the comparison arms as they were, and the grouped arm judged on the absolute rule alone at the community-average level. This is the ruling's second way. It drops the comparison at the level where the failure was, and it needs no new option. It was the way to go if the constant had failed its test.

### Choice 2: the replicates, and whether a failing row is confirmed

- Option A: the rule run once at 100 replicates per half, as in version 2. About 245 core-hours. By section 3 an honest prior fails at least one community-level row with chance about 0.63.
- Option B: the rule run once at 300 replicates per half. About 730 core-hours, the size of the version 2 run. An honest prior fails at least one row with chance about 0.34.
- Option C (recommended): 200 replicates per half, and one confirmation run of a half in which a row fails. About 490 core-hours, and as much again for each half that is confirmed. An honest prior fails at least one row with chance about 0.08. A grouped arm that truly covers at 0.90 fails a row with chance about 0.91.
- Option D: restate the rule as a test against 0.95 (for example, a row fails if the exact 95% interval for the grouped arm's coverage lies wholly under 0.95). Not recommended. The thresholds would then be new, written by a party that knows the grouped arm scored 94 and 91 of 100, and both of those would pass it.

The reason for C over B: both keep the thresholds of versions 1 and 2. C costs less when the prior is honest and is far less likely to fail it by chance. What it gives up is a little power against a prior whose intervals are too narrow (0.91 against 0.98 at a true coverage of 0.90). The confirmation step is new, and section 5 says it was chosen knowing the version 2 scores.

Core-hours are from the version 2 run's own mean times per fit on its cloud machines (grouped 59 minutes, 10 components 8, 5 components 6, measured only 5), to be replaced by the dataset owner's projection. They count the grouped arm and the two comparison arms only, 73 minutes a replicate. With the arms of choices 4 and 5 a replicate takes about 92 minutes, so option C comes to about 610 core-hours.

### Choice 3: the pin

- Option A (recommended): commit 8045c30, the head of draft PR 53's branch on 6 December 2026 (package 0.3.2). It is version 2's pin (140cf85) plus the two commits of 1 December 2026 that change no draw (39a62bb and 007376a), plus the option and the simulator's settings for it. It does not hold the separate latent traits (draft PR 52), the cap on the embedding scales (draft PR 49) or stage 2 of the count model. So the grouped arm is the model the version 2 run fitted, and only the comparison arms change.
- Option B: `main`, after PR 53 is merged. It would also hold stage 2 of the count model and anything else merged by then, and the identity checks would have to be made again against that commit.
- Option C: a commit that also holds the separate latent traits. This is choice 5 of the ruling, still open. The new fits would then test a grouped model that the version 2 run did not, and the other criteria's version 2 results would no longer describe it.

The evidence that the grouped arm draws the same at 8045c30 as at 140cf85 is in two links, and no single check joins them. Version 2's design contract records six fixtures identical between 140cf85 and 007376a. `R/` and `src/` do not differ between 007376a and 6573422, where PR 53's branch was cut. PR 53's record has sixteen configurations identical between 6573422 and the branch with the option off, three of them grouped fits. Before issue, one grouped binary fit should be compared directly between 140cf85 and the pin.

A risk to weigh: Alex has been asked on PR 53 whether he would carry the constant differently. If he changes it after the run, the comparison arms of version 3 will have used a form of the option that the package no longer has. The run would still be a test against a comparison arm with a community mean.

### Choice 4: the old comparison arms

- Option A (recommended): the two components arms are also fitted without the constant, on the same data. They are reported and decide nothing. They add 14 minutes to the 73 of each replicate. They put the ruling's reading to a test on new seeds: occJSDM states beforehand that these arms will again cover the community average too often where the truth is zero and too rarely where it is 0.5. The ruling's reading was formed after the version 2 results, and its only test so far is on a synthetic design.
- Option B: they are not fitted. The run is smaller, and the reading stays as it is.

### Choice 5: prediction and rarity against the new comparison arm

In the version 2 run the grouped arm passed prediction and rarity in truth 4 against the comparison arms without the constant. If those arms were held back at the community average, they were held back in what they predict too, by an unknown and probably small amount. The new fits can be scored on both. That needs the measured-only arm, fitted as in version 2, because the tolerance of the prediction score is 1% of that arm's mean log loss. It adds 5 minutes to each replicate.

- Option A: prediction and rarity are scored on the new fits of truth 4 against the new comparison arms, by version 2's rules, and they decide: a failure is reported to Doug as version 2 has it. This is the stricter course. It widens version 3 beyond the management criterion, which is all the ruling asked for, and it adds rows that can stop the work.
- Option B (recommended): they are scored the same way and reported in the result's first lines on truth 4, in the words "not worse" or "worse", and decide nothing. Version 2's verdicts on them stand. A reader then sees how the grouped arm predicts against the fairer arm, and Doug can rule on a loss if there is one.
- Option C: they are not scored, and the measured-only arm is not fitted.

Under A or B the gradients score against the two components arms is also reported and decides nothing. Its comparison with the raw arm cannot be made, since the raw arm is not fitted.

## 5. What had been seen before this draft, and how the rule would score on it

- The version 2 run, in full. At the community average the grouped arm covered in 94 of 100 replicates where the truth is zero and in 91 of 100 where it is 0.5. The components arms covered in 100 and 100, and in 27 and 32. Every other management row passed.
- **On the version 2 fits, the proposed rule could fail the grouped arm where version 2 passed it.** In the half where the effect is 0.5, 91 of 100 is under 0.93. It passed version 2 only because the comparison arms were under 0.93 themselves, which sent the grouped arm to the relative rule alone. If the comparison arms with the constant cover at 0.93 or more, that way out is closed. In that half version 3 is the harder test.
- The grouped arm's coverage of the community average over the run and the synthetic test together: 279 of 300 (0.93, exact interval 0.895 to 0.956). So its intervals may be a few percent too narrow, and are not shown to be. Section 3 says how the rule treats a prior at 0.93 and at 0.90.
- No components arm with the constant has been fitted on this design. How the new comparison arms score is not known.
- What is known about a prior with the constant, from other designs. In the test of 5 December 2026 (200 sites, 30 species, no embedding, the fitted model the true one) the fixed prior with the constant covered the community average in 46 to 49 of 50 replicates, in binary, occupancy and two-stage fits. In the synthetic check of 3 December 2026 the grouped prior without embedding columns, which has the constant and leaves out columns that drive occupancy, had intervals narrower than its scatter (a ratio of 0.74, on 50 replicates and short chains). The components arms keep 5 or 10 components of the embedding, so they sit between those two cases. The comparison arms may come out under 0.93. The rule has a clause for that, kept from version 2.
- That test does not show that the constant will bring the comparison arms down from 100 of 100 where the truth is zero. In its binary fits the constant changed little at a true average of zero: both arms covered in 47 to 49 of 50, and the scatter of the estimate rose by 4% at most. The expectation that it will rests on the ruling's reading and on the synthetic check, where the grouped prior without embedding columns scattered 0.083 and the measured-only arm 0.054. Those two arms differ in more than the constant. If the new comparison arms still cover in nearly every replicate, the grouped arm can fail against them again (section 7).
- The test of 5 December 2026 was itself changed after results: its first truth showed no shortfall, a truth with a narrower spread of species' effects was then chosen, and the gate to its second stage was amended after the binary result. Its pass rule did not change. Its record is on PR 53's branch.
- The thresholds 0.93, 0.02 and 7.5% are those of version 1, written on 17 November 2026 before any fit. The number of replicates and the confirmation step are new. They were chosen from the calculation of section 3, by a party that knew the scores of 94 and 91.
- This draft was written by a Claude session working for Doug, as were versions 1 and 2, the ruling, and the option the comparison arms now use. Nobody independent of the results chose any part of it.
- For these reasons version 3 would be a test only on fits made after it is issued, on new seeds.

## 6. Reported, and deciding nothing

- For every arm, level and half: the mean estimate over the truth, the scatter of the estimate about the truth, and the ratio of the interval's width (as a standard deviation) to that scatter. These are the figures of section 3.2 of the ruling. A ratio well over 1 marks an arm that covers too often.
- For every row, the number of replicates in which each arm covers and the other does not, so that the correlation assumed in section 3 can be checked.
- R-hat of the community average and of the trait slope, in every arm, on the quantity whose coverage is judged.
- In the comparison arms, the first row of `G_output` for the management covariate (the constant itself) beside the community average formed from the species' coefficients, with their R-hat.
- The two components arms without the constant, on every row (if choice 4 is taken as option A).
- Prediction and rarity against the new comparison arms (if choice 5 is taken as option B), and the gradients score against the two components arms.
- The shared-part counts for the grouped arm in each half, as in version 2. The shared-part criterion failed in both halves of truth 4 in the version 2 run, and its claims stay withdrawn whatever these counts are.

## 7. What the rule still cannot tell

- The relative rule still assumes the comparison arm's intervals are honest. If the arms with the constant cover in 99 or 100 of 100 again, for a reason not yet known, the grouped arm can fail against them as it did. That would be a failure. The ratios of section 6 are there so that it could be seen.
- The comparison is at weak signal only, on one set of sites, with one binary covariate and effects of zero and 0.5.
- A pass says the grouped arm's intervals are not shown to be worse than 0.93 and not worse than a fair comparison arm's by more than 0.02. It does not show that they are exactly honest: a prior at 0.93 passes a row nearly half the time in one run, and about two times in three with the confirmation step.
- The fits are binary. Nothing here bears on occupancy or two-stage fits.

## 8. What else would have to change

- The design contract is rewritten as version 3: the management line as section 1 has it, the arms, the pin, the truths fitted, the replicates and budget, and its Disclosure section, which takes in section 5 of this draft. Whether it is a whole new file or an amendment that names the version 2 sections it keeps is to be settled when it is written.
- The output contract gains: the run record's proof that every comparison fit was made with the option on (`infos$coef_prior$b_mean` is `"community"`) and every fit of the old comparison arms with it off; the figures of section 6; and, if there is a confirmation run, both runs and the pooled figures, each labelled.
- The harness: the two halves of truth 4 only, the option set in the comparison arms, new seeds, and the per-fit fields above. It still checks that the move on `sigma_b` ran in every grouped fit.
- Before issue, occJSDM compares one grouped binary fit between 140cf85 and the pin (choice 3).
- Before the first fit, occJSDM's predictions are committed in the dataset repository, as for the synthetic test: how the new comparison arms will cover in each half, and, if choice 4 is taken, how the old ones will.
- The dataset owner times one fit per arm and projects the run. Version 2's line of 48 wall-hours on five workers would be crossed by every option of choice 2, so how the run is spread over machines is Doug's decision before launch, as it was for the version 2 run.
- The README's list of contracts and its Status section.
- Version 3 comes into force only when the contract files are rewritten and Doug says it is issued.
