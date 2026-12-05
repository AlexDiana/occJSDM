# Community mean for covariate effects (b_mean): predictions

Written by Claude on 5 December 2026, after the timing run and before any study fit. The timing run's estimates, intervals and R-hats were not read: only its wall times, peak memories and whether each record was complete. Before writing, Claude simulated the true effects of the study's first six replicates for binary and occupancy data (no fit) to see their spread. Each covariate's true effects have a standard deviation across species of about 1.0 to 2.0 on the logit scale, against about 0.5 in the binary evidence, and the median occupancy probability of a species is about 0.5, with no species under 0.1.

## The reasoning

Without the constant, the species' effects of a covariate are pulled towards what the traits and latent traits predict, which averages about zero. How far they move depends on how wide the spread across species is against how precisely each species' effect is known from 200 sites. With a spread of 0.5, as in the binary evidence, the pull is strong, which fits the shortfall of about a quarter seen there. With a spread of 1 to 2, each species' effect should move only a few per cent of the way, so the `plain` arm's community average should fall short of 0.5 by much less. Two latent traits that are free to lean one way across species can also take up part of the average. With the constant, nothing pulls the average towards zero, so the `mean` arm should be close to unbiased at both 0.5 and 0. The community average is the mean of 30 effects that the data inform directly, so it should mix well in both arms even where the constant itself trades off against the latent traits.

## Stage 1, binary fits

- **Shortfall of the `plain` arm.** Expected: the average estimate for covariate 1 is about 0.46 to 0.49, so at or above the 0.45 line. Claude thinks it more likely than not (about 60%) that stage 1 ends with "no shortfall to fix in this design". The `plain` arm's 95% coverage for covariate 1 is expected to be about 40 to 48 of 50, far better than the 27% to 62% of the binary evidence. Surprise: an average under 0.42, or coverage under 35 of 50.
- **Mixing of the `mean` arm.** Expected: at least 48 of 50 fits with both community averages under an R-hat of 1.1. Surprise: fewer than 45.
- **Gain of the `mean` arm.** Expected: mean error for covariate 1 under 0.02 in size, coverage 45 to 49 of 50. Surprise: an error of 0.05 or more, or coverage under 44.
- **Honest at zero, `mean` arm.** Expected: mean error for covariate 2 under 0.02 in size, coverage 45 to 49 of 50. Surprise: as for the gain.
- **No harm** (reported in stage 1, judged only in stage 2). Expected: the two arms' pooled single-species coverage within 0.01 of each other, both somewhat under 0.95 (about 0.90 to 0.94). Surprise: the `mean` arm more than 0.02 below.
- **Reading of stage 1.** If the shortfall is shown, the control is expected to hold and stage 2 to be launched.

## Stage 2, occupancy and two-stage fits (if launched)

The same reasoning applies, with each species' effect known less precisely because occupancy is seen only through detections. That makes the `plain` arm's pull towards zero somewhat stronger than in binary fits, and mixing somewhat slower.

- **Mixing.** Expected: at least 46 of 50 in occupancy fits and at least 45 of 50 in two-stage fits. This is the part Claude is least sure of, because a community mean reaches the data here only through the hidden occupancy states, the structure that kept the intercepts' community mean from mixing before a sampler step was added for it. Surprise: under 45 in occupancy fits. The constant's own R-hat is expected to be worse than the community averages', often over 1.1, since it can trade off against the latent traits; that is reported, not judged, and is not a surprise.
- **Gain.** Expected: mean error for covariate 1 under 0.03 in size, coverage 44 to 49 of 50, in both model types. Surprise: an error of 0.05 or more, or coverage under 44.
- **Honest at zero.** Expected: mean error for covariate 2 under 0.03 in size, coverage 44 to 49 of 50. Surprise: as for the gain.
- **No harm.** Expected: the `mean` arm's pooled single-species coverage within 0.01 of the `plain` arm's, in both model types. Surprise: more than 0.02 below.
- **The `plain` arm**, reported: average estimate for covariate 1 about 0.44 to 0.48. Surprise: under 0.40.
- **Verdict.** Expected, if stage 2 runs: passes. Claude puts the chance of a pass at about two in three, with mixing in occupancy or two-stage fits the most likely part to fail, and a coverage count falling just under 44 by chance the next most likely (the spec puts that at about 5% for honest intervals).

## Reported and not judged

- **Cost at zero.** Expected: the `mean` arm's estimates for covariate 2 scatter a little more than the `plain` arm's, paired by replicate, by less than 0.02 in root mean square, because the `plain` arm's pull towards zero is weak with this spread.
- **Occupancy probabilities.** Expected: the two arms' mean absolute errors within 0.002 of each other.
- **Largest R-hat over species' effects.** Expected: often above 1.01 and occasionally above 1.1 in both arms, about equally.
