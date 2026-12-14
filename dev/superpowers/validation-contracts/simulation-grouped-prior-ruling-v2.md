# Simulation study of the grouped covariate prior: ruling on the version 2 run

Drafted on 3 December 2026 by Claude, at Doug's request. It is the step the output contract calls "What occJSDM does on receipt": deciding whether a failed criterion is a package defect, a default to change, or a limit of the design. Doug made the ruling of section 2 on 3 December 2026, taking the recommended option ("Limit of the criterion"), and decided the same day that the stop on part 2 stays ("Stop stays"). Section 6 records each choice, what he was told before making it, and which are still open. The contract files have not been changed.

This document was written after the results were seen, and so was the reading it rests on. Section 7 says what was fixed in advance and what was not. Read it before weighing the ruling.

## 1. The result being ruled on

AlphaEco ran version 2 of the simulation contract and reported on 3 December 2026. The run is 1,740 fits on the pinned commit (140cf85), with 100 replicates in truth 1 and in each half of truth 4, and 30 in truths 2 and 3. The report, the tables and the per-fit extracts are in the dataset repository (branch `claude/sim-v2`, folder `analysis/occjsdm_simulation/`). occJSDM read them there, recomputed the management figures from the per-fit extracts, and found the report's figures correct. None of it is copied here beyond the counts this ruling needs.

- Version 1 verdict, given first as the contract requires: by version 1's convergence rule the prior fails on mixing grounds in every cell.
- Version 2 verdict: the prior converged on the targets in every cell.
- Prediction, rarity and gradients pass, on all three fit sets. The false-positive rule under a true effect of zero passes.
- The shared-part criterion fails in truth 1 and in both halves of truth 4. Under the contract this does not stop the work. The claims that the shared part finds the gradients are withdrawn for those cells, and `returnEmbeddingBlends()` keeps its warning.
- **The management criterion fails.** In the half of truth 4 where the true effect is zero, at the community-average level, the grouped arm's interval covers the truth in 94 of 100 replicates and both components arms cover it in 100 of 100. That is 0.06 below the components arms, where 0.02 is allowed. It fails on all three fit sets. The absolute rule (at least 0.93) is met.
- Every other management row passes: the species level and the trait slope in both halves, and the community average in the half where the effect is not zero.
- One of those passes needs saying in full. In the half where the effect is not zero, the grouped arm covers the community average in 91 of 100 replicates, which is under 0.93. It passes because the components arms cover it in 27 and 32 of 100, and the contract then judges the grouped arm on the relative rule alone.

Under the design contract ("What happens on failure") and the package spec, a failure of the management criterion at 100 replicates means that nothing further is built on the prior and part 2 of the package design (taxonomy) is not started.

## 2. The ruling

Doug's ruling, 3 December 2026.

The management criterion failed as issued, and the failure stands on the record as a failure.

It is ruled a limit of the criterion: "a limit of the design" in the output contract's words. It is not ruled a defect of the grouped prior, and not a default of the grouped prior to change.

The stop on part 2 of the package design (taxonomy) stays. It is lifted only when the management criterion is passed in a form that can be failed fairly, on new fits and new seeds.

The reason, in one paragraph. The relative rule assumes that the components arms have honest intervals, so that falling below them means the grouped arm is worse. They do not. At the pinned commit the fixed prior has no community-mean term for a covariate's effect, so it pulls the community average toward zero. Where the true average is zero that pull is toward the truth, and the fixed-prior arms cover it more often than a 95% interval should. Where the true average is not zero the same pull makes them cover it in about a third of replicates. The criterion has a clause for a comparison arm that falls below 0.93 and none for one that sits above nominal for a wrong reason. The zero half of truth 4 is that second case.

What the ruling does not say is in section 5. The choices behind it, and those still open, are in section 6.

## 3. The evidence

### 3.1 The code

In `R/runOccJSDM.R` at the pinned commit, the trait matrix used for the covariate effects gains a column of ones only under the grouped prior (`Tr_b`, with its comment, about line 1126). Under the fixed prior a species' effect of a covariate is shrunk toward what the traits predict, with no constant. The intercepts were in the same position until 4 November 2026, when they gained a community mean (1b4a2cd).

### 3.2 The two halves of truth 4 in the run itself

These figures are occJSDM's recomputation from the per-fit extracts, read in place. A scatter is the standard deviation across replicates of the estimate about the truth. A ratio is the mean interval width, as a standard deviation, over the scatter: 1 means the intervals are as wide as the estimates scatter.

- True effect zero. The components arms cover in 100 and 100 of 100 and the raw arm in 99. Their ratios are 1.19, 1.30 and 1.60, so their estimates sit closer to zero than their own intervals claim. The grouped arm covers in 94, with a ratio of 0.95.
- True effect not zero (community average about 0.5). The measured-only and components arms estimate 0.73 to 0.75 of the truth and cover it in 27 to 32 of 100. The raw arm estimates 0.82 of it and covers in 73. The grouped arm estimates 0.99 of it and covers in 91, with a ratio of 0.97.
- The confounding with the embedding is the same in both halves, and the bias appears only where the truth is not zero. So the bias is not from the confounding.
- The scatter of the grouped arm is the same in both halves (0.049 and 0.052). The scatter of the 10-component arm is 0.024 where the truth is zero and 0.067 where it is not. The grouped arm is not noisier than the components arms in general. The fixed-prior arms are quieter when the truth sits at the centre of their prior.

### 3.3 A synthetic test, with predictions fixed first

AlphaEco wrote a standalone script with no dataset content (200 sites, 30 species, 32 embedding columns, 4 chains of 2,000 + 2,000, 50 replicates, the pinned commit). occJSDM asked for two additions: a run with a non-zero management effect, and an arm with the grouped prior on the measured covariates and no embedding columns. occJSDM's predictions were committed in the dataset repository (2f489e3) before those runs started, and the results are at 52bb498. occJSDM reproduced the summaries from the 500 per-fit files.

- Predicted: with a non-zero effect, the measured-only and components arms estimate the community average about a quarter too small and cover it well under 0.93. Result: they estimate 0.72, 0.72 and 0.74 of the truth and cover it in 0.42, 0.56 and 0.62 of replicates. The prediction holds.
- Predicted: the grouped arm is not biased. Result: it estimates 0.99 of the truth and covers it in 0.96 of replicates. The prediction holds.
- Predicted: the grouped arm with no embedding columns is not biased. Result: it estimates 0.94 of the truth, a bias of -0.029 that is distinguishable from zero (t of -2.7). **The prediction fails**, by a small amount: 6% low, against 26 to 28% for the fixed prior.
- Fixed beforehand as the test of where the grouped arm's scatter comes from, with a true effect of zero: if the grouped arm with no embedding columns scatters about as much as the grouped arm (0.08), the free community mean is the source; if about as little as measured only (0.054), the embedding block is. Result: 0.083 against 0.082, and 0.054 for measured only. The free community mean is the source.
- As in the run itself, the grouped arm is not noisier where the effect is not zero: its scatter is 0.066, against 0.064 and 0.068 for the components arms.

## 4. What is not explained, and what is not accepted

- **The failed prediction.** The grouped prior without the embedding reads the community average 6% low on the synthetic design. That arm leaves out columns that drive occupancy there, which may be the cause. It has not been tested.
- **Whether the grouped arm's intervals are slightly too narrow.** AlphaEco's report concludes that they are too narrow when the true community mean is zero, from a ratio of 0.82 on the synthetic design. occJSDM does not accept that as a finding. A bootstrap interval for that ratio is 0.66 to 1.13. The same quantity in the run itself, on twice the replicates and chains two and a half times as long, is 0.95. The ratio of 0.74 for the grouped arm without the embedding comes from an arm that leaves out columns that drive occupancy, and measured only, which leaves out the same columns, has 0.89. It stays a lead. Over the run and the synthetic test together the grouped arm covers the community average in 279 of 300 replicates (0.93, exact interval 0.895 to 0.956), so its intervals may be a few percent narrow, and are not shown to be.
- **Estimates that rise less than one for one with the truth.** On the synthetic design the slope of the estimate on the truth across replicates is 0.78 to 0.86 in every arm. Each has a standard error of about 0.10, and the arms share the same 50 data sets, so this is one observation and not five. In the run itself the grouped arm's slope is 0.94 (standard error 0.07). It stays a lead.
- **The grouped arm's 91 of 100** where the effect is not zero. It is under 0.93 and within what 100 replicates allow around 0.95. With the 94 of 100 of the zero half it gives 185 of 200 (0.925, exact interval 0.879 to 0.957).

## 5. What the ruling does not say

- It does not say the management criterion passed. It failed. The ruling says what the failure is, and so what it stops.
- It does not say the grouped prior's community-average intervals have been shown to be honest. The evidence is in section 4, and it is consistent with honest intervals and with intervals a few percent narrow.
- It does not touch the shared-part failure. The shared-part claims stay withdrawn for truth 1 and both halves of truth 4.
- It does not touch the version 1 verdict, which stands.

## 6. The choices, and what Doug decided

Choices 1, 2 and 3 are decided. Choices 4 and 5 are open.

### Choice 1: what the failure is

Decided by Doug on 3 December 2026: option A.

- Option A (recommended): a limit of the criterion, as section 2 has it.
- Option B: a default to change. This would fit if the grouped arm's intervals were shown to be too narrow. Section 4 says why occJSDM does not think that is shown.
- Option C: a package defect of the grouped prior. Nothing found points to one.

### Choice 2: whether the stop on part 2 stays

Decided by Doug on 3 December 2026: option A. He was told that merging the grouped prior's existing pull requests (41, 44, 45 and 46) is not building further on the prior and is not affected by the stop.

A ruling made after the results is weaker than a test passed, so the options differ in what they ask of the reader.

- Option A (recommended): the stop stays until the management criterion is passed in a form that can be failed fairly, on new fits and new seeds. That needs version 3 of the criterion (choice 4) and new fits of the two halves of truth 4 only.
- Option B: the ruling lifts the stop, on the strength of sections 3.2 and 3.3. Part 2 could start now. Anyone reading the record would see a stopping criterion failed and then set aside by the party that wrote it.

### Choice 3: the finding about the fixed prior

This is the finding with the widest reach. The fixed prior is the default for every fit without embedding columns, so it is the prior of every lesson and of every user so far. The recommendation was to ask Alex, with this question:

> Under the fixed prior, a covariate's effects across species are regressed on the traits with no constant term (`Tr_b` is `Tr`; under the grouped prior it is `cbind(1, Tr)`). In simulation, at 200 to 256 sites and 30 to 48 species, the fixed prior then reads a true community-average effect of 0.5 about a quarter too small, and its 95% interval covers the truth in 27 to 62% of replicates. The grouped prior, which has the constant, reads it at 0.99 of the truth. Should the fixed prior gain a constant term for covariate effects, as the intercepts gained a community mean on 4 November 2026? It would change the numbers of every existing fit.

Decided by Doug on 3 December 2026, answering in Alex's place: the question is not sent. A community mean for covariate effects under the fixed prior is to be tested in occupancy fits before it becomes a default. Before deciding he was told what argues against it:

- The evidence is from binary fits only. In occupancy fits a community mean reaches the data only through the latent occupancy states, the structure that kept the intercepts' community mean from mixing until the collapsed shift was added.
- Where the true average is near zero the fixed prior without the constant has the smaller error and the better coverage. By a rough calculation from the synthetic figures the two break even at a true average of about 0.2 on the logit scale.
- The evidence is from two designs of similar size, one binary covariate and one effect size.
- The grouped prior with no embedding columns differs from the fixed prior in more than the constant, so no fit yet shows what the constant alone does.
- Every existing fit would change.

Where the constant is built, and the design of the test, are not yet decided.

### Choice 4: version 3 of the management criterion

Open. The comparison arm of a fair test depends on whether the fixed prior gains the constant, so the recommendation is to wait for the test of choice 3.

- If the fixed prior gains the constant: the comparison arms are refitted with it, and the relative rule can stand as written.
- If it does not: the rule needs a clause for a comparison arm that covers above nominal, for example judging the grouped arm on the absolute rule alone at the community-average level. The 91 of 100 of section 1 would be judged by that clause too.
- Either way the rule is written before the new fits, and its disclosure says that the version 2 result had been seen.

### Choice 5: the pin

Open. Draft PR 52 (separate latent traits) changes the latent traits of every grouped fit. If it is merged before the new fits, version 3 would be pinned to a commit that holds it, and the new fits would test a model that the version 2 run did not. The contract's other criteria would then need a view too. This is noted here and not recommended on.

## 7. Disclosure

- The version 2 run was read on 3 December 2026. The reading in section 2 was formed that day, after the failure was known, from the per-fit extracts and the code. The code fact of section 3.1 was found while looking for a cause.
- The figures of section 3.2 come from the same run that failed. They are a description of it, not a test.
- The synthetic predictions of section 3.3 were written after two things had been seen: the run itself, including the non-zero half where the fixed-prior arms read about a quarter too small, and the first synthetic run (true effect zero, four arms), which gave the anchors 0.08 and 0.054. So "about a quarter" was not a blind guess. What section 3.3 adds is that the same pattern appears on a second design, with no dataset content, in fits made after the predictions were committed.
- The predictions were written by occJSDM, the party whose reading they test, and the runs were made by AlphaEco.
- The observation that the grouped arm is not noisier where the effect is not zero, and everything in section 4, were worked out after the synthetic results were seen.
- occJSDM's own guess before the synthetic test was that the grouped arm's scatter came partly from the free community mean and partly from the embedding block. The result gave the free community mean alone.
- Nothing in the run, the tables or the criteria was changed on account of any of this.
