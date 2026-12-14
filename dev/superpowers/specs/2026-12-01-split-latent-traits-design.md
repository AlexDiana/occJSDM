# Separate latent traits for the measured covariates and the embedding

Date: 1 December 2026. Status: short design written by Claude at Doug's request ("Yes, write it") on 1 December 2026. Approved by Doug the same day ("Approve, write plan"). The plan is `dev/superpowers/plans/2026-12-01-split-latent-traits.md`. Nothing is built.

## Purpose

Under the grouped prior a fit has one set of latent traits per species, and every occupancy covariate, measured or embedding, responds to it. The default number of latent traits counts the embedding columns, so a fit with 6 measured columns and 64 embedding columns gets 6. For the measured covariates that is too many: the latent-trait part can then carry what the leftovers should carry, and `sigma_b` sits near zero for long stretches.

This design gives each block its own latent traits and its own number of them. The measured covariates get a number that suits a small block, and the embedding keeps a number that suits a large one.

## Who decided what

- Alex Diana proposed two numbers of latent traits, one for each block, on PR 46 on 29 November 2026. Told that the fit shares one set between the blocks, so that two numbers mean two separate sets, he chose that on 30 November ("Let's go for b) on both").
- Alex also asked for the option to set the number by hand to be removed or hidden. Doug deferred to him on that on 29 November. Of the two forms offered, Alex chose the second: keep the option as an override that the documentation no longer mentions.
- Alex did not answer whether `floor(sqrt(min(S, p)))` for each block is the rule for the two numbers. This design uses it and says so in the pull request for him to correct.
- Doug approved this design, and so the change to the model, on 1 December 2026.

## The evidence

All from `dev/simstudy/sigma-b-move-20261122/RECORD.md` on PR 46: 256 sites, 48 species, 64 embedding columns, 4 chains of 5,000 + 20,000, five data sets per arm.

- With 4 shared latent traits in place of 2, on a truth that has 1 latent trait and 1 blend, the share of kept sweeps with `sigma_b` under 0.02 rises from 9% to 22%, all 5 fits fail the convergence rule for the measured coefficients against 3, and recovery is slightly worse.
- More measured covariates make the low state rarer (long stays in 3, 1 and 1 data sets of 5 with 5, 10 and 20 covariates), which fits Alex's account that the trouble is too many latent traits for a small block.
- No arm has been run with the default of 6. Every fit in that record set the number by hand, to 2 or 4.

## The model

Now, for species s and covariate column k:

``` math
B_{ks} = \mu_k + t_s^\top g_k + a_s^\top c_k + e_{ks}
```

with one vector of latent traits for each species, used by every column.

After the change a species has two vectors, one for each block:

``` math
B_{ks} = \mu_k + t_s^\top g_k + a_s^{\mathrm{meas}\top} c_k + e_{ks} \quad \text{(k measured)}
```

``` math
B_{ks} = \mu_k + t_s^\top g_k + a_s^{\mathrm{emb}\top} c_k + e_{ks} \quad \text{(k embedding)}
```

Nothing else in the prior changes: the trait part, the leftovers, `sigma_b`, `sigma_emb`, the axis scales and their priors are as they are.

What is given up: the two blocks no longer share latent traits. A species' unmeasured trait that shapes its response to a measured covariate can no longer also shape its response to the embedding through this term. Alex chose the split knowing that.

## Goals

- In a fit with embedding columns, the measured columns respond to `q_meas` latent traits and the embedding columns to `q_emb` others.
- The defaults are `floor(sqrt(min(S, p)))` with `p` the number of design columns of that block: 2 and 6 in the simulation above.
- Any fit with no embedding columns draws exactly the random numbers it drew before, and has the same default.
- `n_lattrait` still works as an override, and the documentation no longer mentions it.

## Not goals

- Changing the default or the behaviour of any fit without embedding columns. That covers every lesson, the Quickstart and the workshop material.
- Rewriting the lessons. Lessons 0 and 2 to 6 set and explain `n_lattrait`. They still run. Whether they should stop teaching it is a separate question for Doug.
- A third, shared set of latent traits beside the two separate ones. Not asked for.
- Making `sigma_b` well determined, or removing the low state. The move of PR 46 stays, and this change is expected to make the low state rarer, not to end it.
- Deciding whether the cap of PR 49 stays the default.

## What must not happen

- A change in any seeded fit that has no embedding columns, under either prior.
- A saved latent-trait response that is not exactly zero where the design says a column does not respond.
- A claim that the split helps before fits on the same seeds show it.

## Approaches

Three were considered.

1. One matrix of latent traits with `q_meas + q_emb` columns, and a fixed pattern of zeros in `C` that says which column responds to which latent trait. Chosen. The two draws involved (`sample_GC()` and `sample_A()` in `R/jsdmfun.R`) are plain regressions in R. The first needs only to regress each column on its own block's latent traits, and the second needs no change, because a zero in `C` already removes that latent trait from that column. The product `A C` is used everywhere else as it is.
2. Two separate pairs of matrices, one for each block, each with its own draws, storage and outputs. Rejected. It is the same model with more code paths, and every place that uses `A C` (the joint draw of the coefficients, the scale draws, the three scale moves) would need a second term.
3. One shared set in which the measured columns respond only to the first few latent traits and the embedding columns to all of them. Rejected. It keeps the sharing, but it is not what Alex chose, and the embedding's extra latent traits could still take up measured signal through the shared ones.

## The design

### The numbers

- `q_meas` is `floor(sqrt(min(S, p_meas)))` and `q_emb` is `floor(sqrt(min(S, p_emb)))`, where `p_meas` and `p_emb` count the design columns of the measured covariates and of the embedding.
- With no embedding columns there is one number, `floor(sqrt(min(S, ncov_psi)))`, as now.
- `listParams$n_lattrait` overrides `q_meas`. With no embedding columns that is what it does today. `listParams$n_lattrait_emb` overrides `q_emb`. Either may be 0, which turns that block's term off. `n_lattrait_emb` is read as `n_lattrait` is now, with `get_param()` and no further check. (The meaning of the override in a fit with embedding columns is Claude's call.)
- The spatial coefficients have latent traits of their own, and today they take the same number. In a fit with embedding columns they take `q_meas`. (Claude's call.)

### The pattern of zeros

- `read_coef_prior()` in `R/coef-prior.R` builds a logical matrix with one row per latent trait and one column per covariate column: TRUE where the column responds. Rows 1 to `q_meas` are TRUE on the measured columns and the rest are TRUE on the embedding columns. It is carried in `coef_prior`.
- `sample_GC()` gains an argument for it. For each column it regresses on the traits and on that column's latent traits only, and leaves the other entries of `C` at zero. When the argument is absent the function runs the code it runs now, line for line, so the spatial call and every fit without embedding columns are untouched.
- `sample_A()` is not changed.

### The pieces that count latent traits

- The prior scale of an embedding column's responses is `1 / sqrt(gt)` (`c_base` in `read_coef_prior()`). It becomes `1 / sqrt(q_emb)`. At the defaults of the simulation above both are `1 / sqrt(6)`, so the embedding's prior is the same as today's default.
- The draw of an axis scale in `sample_coef_scales()` counts `nrow(C)` terms from `C`. It must count `q_emb`.
- The starting value of `C` (ones on and above the diagonal, in `R/jsdmfun.R`, then `coef_C_start()`) is built for each block as it is now built for the whole, and is zero elsewhere.
- The acceptance ratios of the three scale moves have no count of the rows of `C` (read at 140cf85), and a move that multiplies a column of `C` leaves its zeros at zero. They are not changed.

### What is saved

- `A_output` has `q_meas + q_emb` columns and `C_output` as many rows, with exact zeros where a column does not respond.
- After the fit, `reparamFactorModel()` rotates the saved `A` and `C`. A rotation over all rows would mix the blocks and destroy the zeros. In a fit with embedding columns it is applied to each block on its own.
- The fit records which latent trait belongs to which block, beside the record of covariate groups that it already keeps.
- The convergence summary already skips `A_output` and `C_output` under the grouped prior, so the constant zeros do not reach it.
- `returnEmbeddingBlends()` reads the blends from the product of the saved `A` and the embedding columns of `C`. The product is still right, because the measured latent traits have zeros there. Its limit on the number of blends becomes `q_emb`.

### Documentation

- The item for `n_lattrait` is removed from the documentation of `runOccJSDM()`, and the sentence "The number of blends is `listParams$n_lattrait`" from the help page of the grouped prior. In their place the help says how many latent traits a fit gets.
- `NEWS.md` says that fits with embedding columns now have separate latent traits for the two blocks, and that their draws differ from earlier fits of the same seed.

### Where it goes

A branch `claude/split-latent-traits` from `claude/sigma-b-move` at 140cf85, in the worktree `.worktrees/split-latent-traits`, and a draft pull request stacked on PR 46 with a title that starts "Grouped prior:". It is not stacked on PR 49, because whether the cap stays the default is still open. (Claude's call.)

## Tests

- A fit with no embedding columns is identical draw for draw to the same fit before the change. A unit test cannot see the earlier build, so this is a check script: the package is built at 140cf85 and at the branch head, the same seeded fits are run with each (fixed prior, with and without spatial terms and traits), and every saved draw is compared. The earlier pull requests of this stack were checked the same way.
- `sample_GC()` without the pattern and with a pattern that is TRUE everywhere make the same draws from one seed.
- In a fit with embedding columns, every saved entry of `C` that the pattern forbids is exactly zero in every sweep and chain, before and after the rotation.
- The defaults: 6 measured columns, 64 embedding columns and 48 species give 2 and 6. One measured column gives 1. Fewer species than columns caps both.
- The overrides: `n_lattrait` and `n_lattrait_emb` each set their block, 0 turns a block's term off, and a fit with `n_lattrait_emb = 0` and no measured latent traits runs.
- `sample_GC()` with the pattern draws a column's responses from the known conjugate posterior (checked against its mean).
- The scale draws, `sample_GC()` and `sample_A()` together leave the half-Cauchy priors of the scales unchanged with the pattern in place. The package has this test for the shared model; it fails if the count in the axis scale's draw is wrong.
- `returnEmbeddingBlends()` bounds the number of blends by `q_emb`, and still reads a fit saved before this change.

## The check on simulated data

After the tests pass, and before any claim:

- The small truth (1 latent trait and 1 blend, 5 measured covariates) and the first truth (4 latent traits and 3 blends), five data sets each, on the data and fit seeds of the record above, with the move, at the new defaults (2 and 6).
- The comparison for the small truth is the arm with the move and 2 shared latent traits (`small-move/small-gt2`). For the first truth it is an arm with the move and 4 shared latent traits. The files of `repro.R` with the move hold no recovery, so that arm is run again with `lattrait.R` and the library built from a03a1b8.
- The reading rules are written into the record and fixed before the run, as before. They cover recovery of the measured coefficients and of the embedding's contribution, the stays of `sigma_b` under 0.02, and the convergence rule for the measured coefficients.
- That is three arms of five fits, about 2 to 2.5 hours each on the laptop with five workers, one after the other.

## Open points

- Alex has not confirmed the rule for the two numbers.
- The version 2 validation contract is pinned to an earlier head of the stack. This change alters the model that the contract validates, so the pin and the contract's description of the model would need to move. That is Doug's decision.
- The lessons, as above.
