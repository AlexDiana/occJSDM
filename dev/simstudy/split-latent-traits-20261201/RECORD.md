# Separate latent traits: the check on simulated data

Started 1 December 2026 by Claude, on branch `claude/split-latent-traits`. The design is `dev/superpowers/specs/2026-12-01-split-latent-traits-design.md` and the plan `dev/superpowers/plans/2026-12-01-split-latent-traits.md` (Task 6). Every data set is simulated by `simulateOccJSDMData()`; no dataset content is read.

## What is checked

The design gives the measured covariates and the embedding latent traits of their own, with `floor(sqrt(min(S, p)))` of each, `p` being that block's number of design columns. In the simulation of `dev/simstudy/sigma-b-move-20261122` (256 sites, 48 species, 5 measured covariates making 6 design columns, 64 embedding columns) that is 2 measured and 6 embedding latent traits. The question is what those defaults do to recovery, to the stays of `sigma_b` near zero, and to the convergence of the measured coefficients, against the shared latent traits the fits had before. Nothing here says whether the split helps in general: it is one simulation design, two truths and five data sets each.

## What is run

All with the `sigma_b` move, 4 chains of 5,000 + 20,000 sweeps, data seeds 1000 + k and fit seeds 2000 + k for data sets k = 1 to 5, 5 workers, `n_factors = 2`, as in `lattrait.R` of the earlier record. `split.R` is that script with the changes its header lists.

- Arm `small-split`: the small truth (1 latent trait and 1 blend), `split.R --lattrait default --truth small --move yes`, with the library built from this branch (`lib`). The comparison is arm `small-gt2` of the folder `small-move` of `dev/simstudy/results/sigma-b-move-20261122/` in the worktree `sigma-b-move`: the same data sets and seeds, the move and 2 shared latent traits, library built from a03a1b8, run 26 November 2026. Those five files are read and not changed.
- Arm `split`: the first truth (4 latent traits and 3 blends), `split.R --lattrait default --truth default --move yes`, with `lib`.
- Arm `gt4`: the control for the first truth, `split.R --lattrait 4 --truth default --move yes`, with the library built from a03a1b8 (`lib-shared`): the move and 4 shared latent traits. It is run again because the files of `repro.R` with the move hold no recovery.

The three arms run one after the other, so their times are not a fair comparison.

## Reading rules

Fixed on 1 December 2026 at 10:00 GMT, before any run of `split.R` with more than 200 sweeps. They are applied per truth, new arm against its comparison: `small-split` against `small-gt2`, and `split` against `gt4`.

1. Recovery. Per data set, the root mean squared error of the posterior mean with the new arm over that with the old, for (a) the embedding's contribution to the linear predictor and (b) the measured coefficients. Each reads "no harm" if the ratio is at most 1.10 in at least 4 of the 5 data sets, and "harm" otherwise.
2. Stays. A kept sweep is low when `sigma_b` is under 0.02, and a stay is long at 500 sweeps or more. "Stays are short" if no chain of the five fits of the new arm has a long stay, and "long stays remain" otherwise. The share of low sweeps is given beside it for both arms, with no reading.
3. Measured coefficients. A fit fails if any measured coefficient has an R-hat over 1.1 at the first 5,000 kept sweeps. "No worse" if the new arm has at most as many failing fits as the old, and "worse" otherwise.

Beside the rules, with no reading: the chain medians of `sigma_b` (truth 0.1), the coverage of the measured coefficients' 95% intervals, the median of `sigma_emb`, and the package's own verdict (`returnGroupedConvergence()`).

On the first truth the new default gives the measured covariates 2 latent traits against a truth of 4. A difference there may come from fitting fewer latent traits than the truth has, not from the split itself.

## What the comparison cannot separate

- The new arms use a library built from this branch, and the old ones a library built from a03a1b8. Between the two the package gained the Polya-Gamma fix of 27 November 2026 (`ccf9a2e`, merged into the stack at 646a473): the occupancy draw of a cell whose linear predictor is beyond 12 in absolute value is now an inverse Gaussian, with a different number of random draws, so from the first such cell the two arms' chains also differ for that reason. The other changes between the two (the count model's pieces and a renamed model type) do not reach a binary fit. Whether such cells occur in these fits is not recorded.
- On the small truth the old arm has 2 shared latent traits and the new one 2 measured and 6 embedding: the new arm differs in the number of latent traits of the embedding as well as in the split.

## What was run, as it happened

The rules above were written at about 10:00 GMT on 1 December 2026 and this file was not changed again until the runs were over (its sha256 at the end of the runs began 6ef3684155160433, as when the rules were written).

Before the long runs, short runs of 100 + 200 sweeps on data set 1 (09:58 to 09:59 GMT, one worker each) saved `small-split` and `split` with 2 measured and 6 embedding latent traits (A of 48 by 8) and `gt4` on `lib-shared` with A of 48 by 4. `split.R --lattrait default` with `lib-shared` stopped before any fit, as it should, since that library has no separate latent traits. `split_summarise.R` ran end to end on those files.

The three arms were started at 10:00 GMT by `run-arms.sh` (under nohup), one after the other, 5 workers each, on AC power with Low Power Mode off at the start and end of every fit. `lib` was built from the tree of abf5c0d, `lib-shared` from a03a1b8. The sha256 of `split.R` was 75880f35b0d87fe1 at the start and at the end, and that of `split_summarise.R` c605fcaa53d17f09 at the start and when the summaries were run. Every arm exited 0.

- `small-split`: 10:00 to 13:24 GMT, 201 to 202 minutes per fit.
- `split`: 13:24 to 17:21 GMT, 234 to 235 minutes per fit.
- `gt4`: 17:21 to 19:28 GMT, 125 to 127 minutes per fit.

The times are not a fair comparison. The laptop has 4 performance cores and 6 efficiency cores, and the arms shared it. A BioDivAbove fit ran with 4 workers beside `small-split` from about 10:48 to 10:56 GMT (9 fitting processes; mine fell to about 11% of a core each), then with 1 worker until some time between 16:37 and 18:10 GMT, so `small-split` and most of `split` ran as 6 fitting processes on 4 performance cores. Around 13:00 GMT the load average over 15 minutes was about 27, from processes not identified. `gt4` had the machine to itself from 18:10 at the latest. The old arm `small-gt2` took 110 minutes per fit on 26 November.

All ten pairs of files hold the same true coefficients and the same data and fit seeds.

### Readings: the small truth, `small-split` against `small-gt2`

1a. Recovery of the embedding's contribution: no harm. The ratios, new over old, are 1.015, 0.996, 1.070, 0.974 and 1.045, all five at most 1.10.

1b. Recovery of the measured coefficients: no harm. The ratios are 1.003, 0.923, 0.981, 0.991 and 0.980, all five at most 1.10.

2. Stays: stays are short. No chain of either arm has a stay of 500 sweeps or more; the longest stays of the new arm by data set are 51, 78, 55, 67 and 56 sweeps. But the new arm spends twice the share of kept sweeps with `sigma_b` under 0.02: 0.158 against 0.072.

3. Measured coefficients: worse. Three fits of the new arm fail (d2, d4, d5) against two of the old (d2, d4). The largest R-hats at the first 5,000 kept sweeps are 1.217 (15 coefficients over 1.1), 1.111 (2) and 1.103 (1) in the new arm, against 1.129 (2) and 1.100 (1) in the old; d5 fails by 0.003 and d2 is clearly worse. Over all 20,000 kept sweeps no fit of either arm has a measured coefficient over 1.1, and the package's verdict is "ok" for all ten.

Beside the rules: the new arm puts `sigma_b` lower (chain medians 0.035 to 0.098, against 0.041 to 0.139, truth 0.1) and `sigma_emb` much lower (medians 0.07 to 0.25 against 0.16 to 0.67). Coverage of the measured coefficients is 0.924 to 0.969 against 0.872 to 0.972.

### Readings: the first truth, `split` against `gt4`

1a. Recovery of the embedding's contribution: no harm. The ratios are 0.942, 0.878, 1.043, 0.911 and 0.991, all five at most 1.10.

1b. Recovery of the measured coefficients: no harm. The ratios are 0.986, 0.952, 1.012, 1.187 and 0.977, four of five at most 1.10. The one over is d4, where one chain of the old arm differs from the other three (its median `sigma_emb` 0.73 against about 5.4, and `sigma_b` 0.64 against about 0.1) and the old fit's own verdict is "review".

2. Stays: stays are short. No kept sweep of the new arm has `sigma_b` under 0.02; the old arm has 0.014 of its sweeps there, all in d4, the longest stay 87 sweeps.

3. Measured coefficients: no worse. Two fits fail in each arm: d2 and d5 in the new (largest R-hat 1.106 with 1 coefficient over 1.1, and 1.242 with 8), d4 and d5 in the old (1.272 with 22, and 1.261 with 20). The package's verdict is "ok" for all five new fits and "review" for old d4 and d5.

Beside the rules: both arms put `sigma_b` far above its true value of 0.1 (chain medians 0.63 to 1.01 new, 0.62 to 1.46 old, apart from old d4). The new arm puts `sigma_emb` much lower (medians 0.05 to 0.15 against 0.05 to 4.9). Coverage of the measured coefficients is 0.889 to 0.955 new, 0.927 to 0.951 old; d4 is the lowest of the new arm.

### What the run does not show

- Five data sets per truth decide each reading; one data set more or less would change reading 3 on the small truth, and d5 there fails by 0.003.
- Neither comparison isolates the split. On the small truth the new arm also fits 8 latent traits where the old fits 2; on the first truth it fits 2 measured latent traits where the truth has 4 and the old fit 4 shared. Both also differ by the Polya-Gamma fix.
- Why the new arm puts `sigma_b` and `sigma_emb` lower, and whether the extra low sweeps on the small truth matter for anything a user reads, is not examined.
- Speed is not measured fairly (see above).

### The summaries in full

The small truth, `Rscript --vanilla split_summarise.R --new dev/simstudy/results/split-latent-traits-20261201 --old <sigma-b-move worktree>/dev/simstudy/results/sigma-b-move-20261122/small-move --new-prefix small-split --old-prefix small-gt2`:

```
new (small-split) d1: latent traits 2 measured + 6 embedding (A has 8 columns)
new (small-split) d1: low share by chain 0.037 0.054 0.042 0.029; longest low stay 31 40 33 51; long stays 0; median sigma_b 0.096 0.093 0.096 0.098
new (small-split) d1: measured R-hat max 1.064 (0 over 1.1) at 5,000 kept; 1.017 (0 over 1.1) at all 20000; verdict ok; RMSE embedding 0.4277, measured 0.1888; coverage 0.965, width 0.797; median sigma_emb by chain 0.07 0.07 0.08 0.08; 202 minutes
new (small-split) d2: latent traits 2 measured + 6 embedding (A has 8 columns)
new (small-split) d2: low share by chain 0.296 0.301 0.293 0.255; longest low stay 61 78 46 51; long stays 0; median sigma_b 0.035 0.035 0.036 0.039
new (small-split) d2: measured R-hat max 1.217 (15 over 1.1) at 5,000 kept; 1.049 (0 over 1.1) at all 20000; verdict ok; RMSE embedding 0.4842, measured 0.2120; coverage 0.924, width 0.772; median sigma_emb by chain 0.19 0.21 0.16 0.26; 202 minutes
new (small-split) d3: latent traits 2 measured + 6 embedding (A has 8 columns)
new (small-split) d3: low share by chain 0.149 0.085 0.141 0.134; longest low stay 47 44 50 55; long stays 0; median sigma_b 0.062 0.077 0.066 0.065
new (small-split) d3: measured R-hat max 1.096 (0 over 1.1) at 5,000 kept; 1.020 (0 over 1.1) at all 20000; verdict ok; RMSE embedding 0.3823, measured 0.2331; coverage 0.962, width 0.893; median sigma_emb by chain 0.29 0.28 0.25 0.21; 201 minutes
new (small-split) d4: latent traits 2 measured + 6 embedding (A has 8 columns)
new (small-split) d4: low share by chain 0.189 0.170 0.166 0.190; longest low stay 67 51 51 56; long stays 0; median sigma_b 0.053 0.054 0.054 0.055
new (small-split) d4: measured R-hat max 1.111 (2 over 1.1) at 5,000 kept; 1.080 (0 over 1.1) at all 20000; verdict ok; RMSE embedding 0.4185, measured 0.1864; coverage 0.969, width 0.792; median sigma_emb by chain 0.08 0.08 0.07 0.06; 202 minutes
new (small-split) d5: latent traits 2 measured + 6 embedding (A has 8 columns)
new (small-split) d5: low share by chain 0.171 0.156 0.164 0.135; longest low stay 54 41 42 56; long stays 0; median sigma_b 0.056 0.059 0.059 0.063
new (small-split) d5: measured R-hat max 1.103 (1 over 1.1) at 5,000 kept; 1.034 (0 over 1.1) at all 20000; verdict ok; RMSE embedding 0.4360, measured 0.1944; coverage 0.948, width 0.763; median sigma_emb by chain 0.07 0.07 0.07 0.07; 202 minutes
old (small-gt2) d1: latent traits 2 shared
old (small-gt2) d1: low share by chain 0.001 0.000 0.000 0.000; longest low stay 8 0 1 6; long stays 0; median sigma_b 0.135 0.138 0.138 0.139
old (small-gt2) d1: measured R-hat max 1.041 (0 over 1.1) at 5,000 kept; 1.014 (0 over 1.1) at all 20000; verdict ok; RMSE embedding 0.4215, measured 0.1883; coverage 0.972, width 0.770; median sigma_emb by chain 0.18 0.18 0.19 0.17; 110 minutes
old (small-gt2) d2: latent traits 2 shared
old (small-gt2) d2: low share by chain 0.257 0.222 0.211 0.236; longest low stay 75 61 45 70; long stays 0; median sigma_b 0.041 0.046 0.048 0.044
old (small-gt2) d2: measured R-hat max 1.129 (2 over 1.1) at 5,000 kept; 1.038 (0 over 1.1) at all 20000; verdict ok; RMSE embedding 0.4864, measured 0.2296; coverage 0.872, width 0.715; median sigma_emb by chain 0.57 0.60 0.53 0.54; 110 minutes
old (small-gt2) d3: latent traits 2 shared
old (small-gt2) d3: low share by chain 0.060 0.074 0.062 0.073; longest low stay 64 65 51 41; long stays 0; median sigma_b 0.083 0.082 0.085 0.082
old (small-gt2) d3: measured R-hat max 1.062 (0 over 1.1) at 5,000 kept; 1.016 (0 over 1.1) at all 20000; verdict ok; RMSE embedding 0.3574, measured 0.2376; coverage 0.938, width 0.864; median sigma_emb by chain 0.70 0.62 0.69 0.67; 110 minutes
old (small-gt2) d4: latent traits 2 shared
old (small-gt2) d4: low share by chain 0.027 0.046 0.029 0.053; longest low stay 27 41 48 64; long stays 0; median sigma_b 0.097 0.096 0.101 0.096
old (small-gt2) d4: measured R-hat max 1.100 (1 over 1.1) at 5,000 kept; 1.031 (0 over 1.1) at all 20000; verdict ok; RMSE embedding 0.4296, measured 0.1880; coverage 0.958, width 0.763; median sigma_emb by chain 0.15 0.15 0.16 0.17; 110 minutes
old (small-gt2) d5: latent traits 2 shared
old (small-gt2) d5: low share by chain 0.014 0.022 0.019 0.025; longest low stay 36 28 32 49; long stays 0; median sigma_b 0.105 0.106 0.104 0.105
old (small-gt2) d5: measured R-hat max 1.066 (0 over 1.1) at 5,000 kept; 1.011 (0 over 1.1) at all 20000; verdict ok; RMSE embedding 0.4173, measured 0.1983; coverage 0.941, width 0.738; median sigma_emb by chain 0.22 0.24 0.23 0.24; 110 minutes

Same true coefficients and seeds in both arms, by data set: TRUE, TRUE, TRUE, TRUE, TRUE

Ratio of root mean squared errors, new over old, by data set
d1: embedding's contribution 1.0147; measured coefficients 1.0028
d2: embedding's contribution 0.9955; measured coefficients 0.9231
d3: embedding's contribution 1.0696; measured coefficients 0.9807
d4: embedding's contribution 0.9742; measured coefficients 0.9912
d5: embedding's contribution 1.0448; measured coefficients 0.9802

Readings, by the rules in RECORD.md
1a. Recovery of the embedding's contribution: ratios 1.0147, 0.9955, 1.0696, 0.9742, 1.0448; 5 of 5 at most 1.10 -> no harm
1b. Recovery of the measured coefficients: ratios 1.0028, 0.9231, 0.9807, 0.9912, 0.9802; 5 of 5 at most 1.10 -> no harm
2. Stays: long stays new 0 (longest by data set 51, 78, 55, 67, 56), old 0 (longest 8, 75, 65, 64, 49) -> stays are short
   Share of kept sweeps with sigma_b under 0.02: new 0.158, old 0.072 (no reading)
3. Measured coefficients: failing fits new 3 (d2,d4,d5), old 2 (d2,d4) -> worse

Beside the rules, with no reading
Chain medians of sigma_b (truth 0.1), by data set: new 0.096 0.093 0.096 0.098 | 0.035 0.035 0.036 0.039 | 0.062 0.077 0.066 0.065 | 0.053 0.054 0.054 0.055 | 0.056 0.059 0.059 0.063; old 0.135 0.138 0.138 0.139 | 0.041 0.046 0.048 0.044 | 0.083 0.082 0.085 0.082 | 0.097 0.096 0.101 0.096 | 0.105 0.106 0.104 0.105
Coverage of the measured coefficients' 95% intervals: new 0.9653, 0.9236, 0.9618, 0.9688, 0.9479; old 0.9722, 0.8715, 0.9375, 0.9583, 0.9410
Median of sigma_emb, all chains, by data set: new 0.0765, 0.1997, 0.2542, 0.0704, 0.0709; old 0.1789, 0.5552, 0.6721, 0.1573, 0.2336
The package's verdict, by data set: new ok, ok, ok, ok, ok; old ok, ok, ok, ok, ok
```

The first truth, `Rscript --vanilla split_summarise.R --new dev/simstudy/results/split-latent-traits-20261201 --old dev/simstudy/results/split-latent-traits-20261201 --new-prefix split --old-prefix gt4`:

```
new (split) d1: latent traits 2 measured + 6 embedding (A has 8 columns)
new (split) d1: low share by chain 0.000 0.000 0.000 0.000; longest low stay 0 0 0 0; long stays 0; median sigma_b 0.631 0.632 0.629 0.631
new (split) d1: measured R-hat max 1.089 (0 over 1.1) at 5,000 kept; 1.022 (0 over 1.1) at all 20000; verdict ok; RMSE embedding 0.6343, measured 0.3424; coverage 0.951, width 1.343; median sigma_emb by chain 0.10 0.08 0.09 0.09; 235 minutes
new (split) d2: latent traits 2 measured + 6 embedding (A has 8 columns)
new (split) d2: low share by chain 0.000 0.000 0.000 0.000; longest low stay 0 0 0 0; long stays 0; median sigma_b 0.659 0.658 0.662 0.656
new (split) d2: measured R-hat max 1.106 (1 over 1.1) at 5,000 kept; 1.024 (0 over 1.1) at all 20000; verdict ok; RMSE embedding 0.5721, measured 0.4473; coverage 0.941, width 1.574; median sigma_emb by chain 0.06 0.07 0.06 0.07; 235 minutes
new (split) d3: latent traits 2 measured + 6 embedding (A has 8 columns)
new (split) d3: low share by chain 0.000 0.000 0.000 0.000; longest low stay 0 0 0 0; long stays 0; median sigma_b 0.998 1.000 1.006 0.999
new (split) d3: measured R-hat max 1.056 (0 over 1.1) at 5,000 kept; 1.025 (0 over 1.1) at all 20000; verdict ok; RMSE embedding 0.7518, measured 0.4714; coverage 0.955, width 1.621; median sigma_emb by chain 0.11 0.09 0.07 0.06; 234 minutes
new (split) d4: latent traits 2 measured + 6 embedding (A has 8 columns)
new (split) d4: low share by chain 0.000 0.000 0.000 0.000; longest low stay 0 0 0 0; long stays 0; median sigma_b 0.648 0.650 0.654 0.649
new (split) d4: measured R-hat max 1.069 (0 over 1.1) at 5,000 kept; 1.015 (0 over 1.1) at all 20000; verdict ok; RMSE embedding 0.6908, measured 0.4873; coverage 0.889, width 1.436; median sigma_emb by chain 0.15 0.13 0.17 0.16; 234 minutes
new (split) d5: latent traits 2 measured + 6 embedding (A has 8 columns)
new (split) d5: low share by chain 0.000 0.000 0.000 0.000; longest low stay 0 0 0 0; long stays 0; median sigma_b 0.810 0.803 0.813 0.814
new (split) d5: measured R-hat max 1.242 (8 over 1.1) at 5,000 kept; 1.071 (0 over 1.1) at all 20000; verdict ok; RMSE embedding 0.6985, measured 0.4245; coverage 0.938, width 1.548; median sigma_emb by chain 0.04 0.05 0.05 0.05; 234 minutes
old (gt4) d1: latent traits 4 shared
old (gt4) d1: low share by chain 0.000 0.000 0.000 0.000; longest low stay 0 0 0 0; long stays 0; median sigma_b 0.625 0.625 0.622 0.625
old (gt4) d1: measured R-hat max 1.021 (0 over 1.1) at 5,000 kept; 1.004 (0 over 1.1) at all 20000; verdict ok; RMSE embedding 0.6735, measured 0.3472; coverage 0.951, width 1.355; median sigma_emb by chain 0.52 0.53 0.53 0.48; 126 minutes
old (gt4) d2: latent traits 4 shared
old (gt4) d2: low share by chain 0.000 0.000 0.000 0.000; longest low stay 0 0 0 0; long stays 0; median sigma_b 0.629 0.632 0.634 0.636
old (gt4) d2: measured R-hat max 1.017 (0 over 1.1) at 5,000 kept; 1.005 (0 over 1.1) at all 20000; verdict ok; RMSE embedding 0.6515, measured 0.4697; coverage 0.934, width 1.566; median sigma_emb by chain 0.31 0.32 0.32 0.32; 127 minutes
old (gt4) d3: latent traits 4 shared
old (gt4) d3: low share by chain 0.000 0.000 0.000 0.000; longest low stay 0 0 0 0; long stays 0; median sigma_b 1.460 1.462 1.453 1.459
old (gt4) d3: measured R-hat max 1.044 (0 over 1.1) at 5,000 kept; 1.015 (0 over 1.1) at all 20000; verdict ok; RMSE embedding 0.7206, measured 0.4657; coverage 0.951, width 1.689; median sigma_emb by chain 0.18 0.21 0.20 0.20; 126 minutes
old (gt4) d4: latent traits 4 shared
old (gt4) d4: low share by chain 0.126 0.002 0.053 0.092; longest low stay 87 12 36 52; long stays 0; median sigma_b 0.093 0.635 0.120 0.085
old (gt4) d4: measured R-hat max 1.272 (22 over 1.1) at 5,000 kept; 1.313 (35 over 1.1) at all 20000; verdict review; RMSE embedding 0.7585, measured 0.4107; coverage 0.927, width 1.427; median sigma_emb by chain 5.50 0.73 5.19 5.69; 126 minutes
old (gt4) d5: latent traits 4 shared
old (gt4) d5: low share by chain 0.000 0.000 0.000 0.000; longest low stay 0 0 0 0; long stays 0; median sigma_b 1.088 1.058 1.085 1.083
old (gt4) d5: measured R-hat max 1.261 (20 over 1.1) at 5,000 kept; 1.071 (0 over 1.1) at all 20000; verdict review; RMSE embedding 0.7046, measured 0.4346; coverage 0.951, width 1.603; median sigma_emb by chain 0.05 0.06 0.05 0.04; 125 minutes

Same true coefficients and seeds in both arms, by data set: TRUE, TRUE, TRUE, TRUE, TRUE

Ratio of root mean squared errors, new over old, by data set
d1: embedding's contribution 0.9418; measured coefficients 0.9862
d2: embedding's contribution 0.8782; measured coefficients 0.9523
d3: embedding's contribution 1.0432; measured coefficients 1.0123
d4: embedding's contribution 0.9106; measured coefficients 1.1865
d5: embedding's contribution 0.9913; measured coefficients 0.9766

Readings, by the rules in RECORD.md
1a. Recovery of the embedding's contribution: ratios 0.9418, 0.8782, 1.0432, 0.9106, 0.9913; 5 of 5 at most 1.10 -> no harm
1b. Recovery of the measured coefficients: ratios 0.9862, 0.9523, 1.0123, 1.1865, 0.9766; 4 of 5 at most 1.10 -> no harm
2. Stays: long stays new 0 (longest by data set 0, 0, 0, 0, 0), old 0 (longest 0, 0, 0, 87, 0) -> stays are short
   Share of kept sweeps with sigma_b under 0.02: new 0.000, old 0.014 (no reading)
3. Measured coefficients: failing fits new 2 (d2,d5), old 2 (d4,d5) -> no worse

Beside the rules, with no reading
Chain medians of sigma_b (truth 0.1), by data set: new 0.631 0.632 0.629 0.631 | 0.659 0.658 0.662 0.656 | 0.998 1.000 1.006 0.999 | 0.648 0.650 0.654 0.649 | 0.810 0.803 0.813 0.814; old 0.625 0.625 0.622 0.625 | 0.629 0.632 0.634 0.636 | 1.460 1.462 1.453 1.459 | 0.093 0.635 0.120 0.085 | 1.088 1.058 1.085 1.083
Coverage of the measured coefficients' 95% intervals: new 0.9514, 0.9410, 0.9549, 0.8889, 0.9375; old 0.9514, 0.9340, 0.9514, 0.9271, 0.9514
Median of sigma_emb, all chains, by data set: new 0.0904, 0.0651, 0.0779, 0.1544, 0.0489; old 0.5171, 0.3169, 0.1977, 4.9335, 0.0477
The package's verdict, by data set: new ok, ok, ok, ok, ok; old ok, ok, ok, review, review
```
