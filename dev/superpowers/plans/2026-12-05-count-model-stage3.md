# Count Model Stage 3 Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Fit the shared-predictor count model through `runOccJSDM()`, asked for with `countModel = list(occupancy = TRUE)`: a latent occupancy state for each site and species, and one JSDM predictor that is the logit of occupancy and, through two parameters per species, the log of the expected count where the species is present. Then measure the model at 1, 3 and 5 samples per site. Every other fit stays identical draw for draw.

**Architecture:** As in stage 2, the likelihood enters the sampler only through the two inputs of the existing Gaussian block, `k` and `Omega`, which now add an occupancy term to the count term of the occupied cells. Three things are new around that block: a draw of the occupancy state, a truncated bivariate normal draw of `tau_0` and `tau` for each species from the same Polya-Gamma weights, and two kinds of Metropolis move made with the occupancy state summed out (Alex's interweaving step and the intercept shift moves). A second setting, `countModel$zeros = "absence"`, makes every site with no positive count an absence (Alex's proposal; Task 12a), with the counts of a present site conditioned on at least one being positive and a geometric augmentation that keeps the Polya-Gamma form. All new sampler code is R, in two new files; the only C++ additions are one site-level likelihood for `computeSiteWAIC()` and four prediction quantities.

**Tech Stack:** R 4.6.1 (`/usr/local/bin/Rscript`), Rcpp and RcppArmadillo, testthat 3e, devtools, roxygen2, MASS for one test.

**Spec:** `dev/superpowers/specs/2026-11-12-count-model-design.md`: *The model*, *How it is fitted*, *The interweaving step*, *The collapsed intercept shift in count fits*, *Cautions*, *A check from species-richness estimators*, *Proposed interface*, *Staged plan* (stage 3), and questions 11, 12, 17, 18 and 19. Stage 2's plan and report: `dev/superpowers/plans/2026-11-26-count-model-stage2.md` and `dev/count-model/stage2-report.md`.

## Global Constraints

- With `countModel = NULL`, and with `countModel = list(occupancy = FALSE)`, every fit is identical draw for draw to the same fit before this stage, and its stored output has the same elements. Task 1 saves reference fits before any edit and later tasks check against them.
- By default the count part is not truncated (Doug, 5 December 2026). A count at an occupied site can be zero, and a count at an unoccupied site is exactly zero. The setting `zeros = "absence"` of Task 12a is the one exception (Doug, 13 December 2026).
- `tau_0` and `tau` are per species, with independent priors and no pooling (question 17). `tau` is positive.
- The size keeps stage 2's prior, update and flag: `listPriors$size_prior_sd`, `count_size_step()`, `returnSizeSummary()` and the message at the end of a fit.
- The intercepts of a shared-predictor fit get the community prior by default when there is more than one species (question 8).
- `collCovariates` stay an error for both count models. No Poisson family, no taxonomic structure, no sample-level covariates beyond the offset.
- In code, `tau` is already the residual standard deviation of the continuous model (`list_params$tau`, `tau_output`). The shared-predictor parameters are `count_tau0` and `count_tau` everywhere in code and stored output. Prose and help pages may write `tau_0` and `tau`.
- Do not edit `sample_BBsL_cpp()`, `sample_U_cpp()`, `spatial_range_logweights()`, `samplepg_fast()` or `R/b0_shift.R`. New sampler code goes in `R/count_occupancy.R` and `R/count_moves.R`. Edits to `R/jsdmfun.R`, `R/chains.R` and `R/runOccJSDM.R` are additive branches.
- Read every sampled value from the chain's current state (`list_jSDMparams`), never from a local set once at the start of the chain. Stage 2's plan records the defect this avoids.
- Never run `R CMD build`, `R CMD check`, `devtools::check()` or `devtools::build()` on a checkout. Test with `devtools::load_all()` and `devtools::test()`.
- After changing any `// [[Rcpp::export]]` signature run `Rscript -e 'Rcpp::compileAttributes()'`. After changing roxygen run `Rscript -e 'roxygen2::roxygenise()'`. Never edit the generated files by hand.
- Do not edit an R script while an `Rscript` process is running it. Runs longer than two minutes go in the background. The measurements run detached with `nohup`, with at most 5 fitting processes on the laptop in total, counting those of other sessions, and with the power state printed in the log.
- `test-parallel-chains.R` has interrupt tests that fail in a background process. Run that file in the foreground when its result matters.
- `dev/count-model/` falls under the `/dev/*` rule of `.gitignore`, so a new file there is added with `git add -f`. Files already tracked there need no flag.
- No em-dashes anywhere, including commit messages and code comments. Markdown follows the project `CLAUDE.md`: one line per paragraph, no pipe tables.
- Commit messages end with `Co-Authored-By: Claude Fable 5.2 <noreply@anthropic.com>`. Do not push or open a pull request until Doug says so. A pull request title starts "Count model:".
- **Branch.** Cut `claude/count-model-stage3` from `origin/main` if this plan has merged, otherwise from `origin/claude/count-model-stage3-plan`. Work in its own worktree under `.worktrees/` and never switch branches in the main checkout.

## Decisions made in this plan

Each of these goes beyond the design. Those marked decided are settled. The rest are Claude's proposals, each marked with who should confirm it.

- **No truncation (decided, Doug, 5 December 2026).** Alex asked on pull request 51 whether the count part should be truncated to positive counts, because zeros are otherwise shared between absence and the count distribution. Doug decided to keep zeros possible at occupied sites and to have stage 3 measure the indeterminacy. Truncation would make every zero an absence, would give a site with counts of 0 and 3 a likelihood of zero, would stop effort from explaining a zero, and would break the Polya-Gamma form. Alex raised it again on 12 December 2026, on pull request 54: for a species with a very low count only the occupancy part should contribute, whatever the size, and making every zero a confirmed absence would make the occupancy part independent of the size. Doug kept the decision on 12 December 2026. Making every zero an absence removes the dependence on the size by fixing the probability of a zero at an occupied site at 0, so the occupancy probability would become the probability of counting at least one individual, biased low for exactly the rare species. What the size decides with one sample per site is measured instead, by Task 14 and by Task 15, which Doug chose to build for this reason. On 13 December 2026 Alex explained the proposal further (to Doug): for species with low counts the variance of the counts ends up deciding whether a zero is a true absence, which is fine in theory but in practice leads to indeterminacy, and nothing is lost because every zero still contributes to the presence process. Doug then chose to build it as a second setting, below.
- **Zeros as absences, a second setting (decided, Doug, 13 December 2026).** `countModel$zeros` is "mixed" (the default) or "absence" (Task 12a). Under "absence" a site and species with no positive count is absent, and the counts of a present site follow the negative binomial conditioned on at least one being positive. Alex proposed it per zero; with replicate samples it has to apply per site, because a zero beside a positive count at the same site cannot be an absence. It removes the size from the split of zeros, at the price that the occupancy probability becomes the probability of counting the species at least once: it depends on effort, and missed species are not estimated. Which costs more depends on how often a present species goes uncounted, so Task 14 fits both settings on data where that happens and on data where it does not, and the default is set from that comparison. Truncation was earlier said to break the Polya-Gamma form; a geometric augmentation (Task 12a) avoids that.
- **How the indeterminacy is measured (decided, Doug, 5 December 2026).** By what a user of the model would read: the error and 95% interval coverage of each species' number of occupied sites, a calibration table for the all-zero cells (the posterior probability of presence against the share truly occupied), and the expected number of missed species per plot against the truth and against Chao1. All at 1, 3 and 5 samples per site, by rarity band. Task 14.
- **The priors on `tau_0` and `tau` (Claude; confirmed by Alex on 12 December 2026, question 17).** `tau_0` is Normal with mean 0 and standard deviation 2. `tau` is Normal with mean 0 and standard deviation 1, truncated to positive values. They are `listPriors$count_tau0_sd` and `listPriors$count_tau_sd`. `tau_0` is the log of the expected count per unit of effort at a site where occupancy is 0.5, so its prior covers 0.02 to 50 individuals. A `tau` of 1 means that one more unit on the logit scale of occupancy multiplies abundance by 2.7; the prior's median is 0.67 and its 97.5% point is 2.2. With one sample per site the prior on `tau` helps to set the scale of the predictor, so Task 14 reports how far the data move `tau` from it.
- **Names in code (Claude).** The data model stays "counts". The JSDM model, `jsdmModel`, is "counts" for the plain count JSDM and `"counts_occupancy"` for the shared-predictor model, so every existing test of `jsdmModel == "counts"` keeps meaning "the predictor is a log expected count". `infos$count$occupancy` is `TRUE`.
- **The order of one iteration (Claude; confirmed by Alex on 12 December 2026).** (1) The interweaving step and the shift moves, with the occupancy state and the weights summed out. (2) The occupancy state. (3) `update_jSDMcoef()`: the weights, `k` and `Omega`, the unchanged JSDM block, then `tau_0` and `tau` from the same weights at the new predictor. (4) The size, with the weights summed out, over the occupied cells. A prototype of steps 2 to 4 and the interweaving step, with covariates only (`dev/count-model/stage3-prototype.R`, run 5 December 2026: 300 sites, 6 species, 2 covariates, one dataset), gave 95% intervals that covered all 18 coefficients, every `tau_0` and every `tau` at 3 samples per site. At 1 sample per site they covered 17 of 18 coefficients, every `tau_0`, and 5 of the 6 values of `tau` (4 of 6 with the interweaving step). The posterior means of `tau` with and without the interweaving step agreed to within about 0.1 for every species. Asked whether `tau_0` and `tau` may be drawn from weights drawn before the coefficients moved, Alex answered that drawing them given the weights after the coefficients are drawn is still a valid move, and that the recovery of the coefficients is a strong hint of it.
- **The interweaving step (Claude; Alex confirmed the working on 25 November 2026).** One Metropolis proposal per species per iteration, on by default, switched by `MCMCparams$count_interweave`. It multiplies `tau` by a factor and divides the species' intercept, coefficients, loadings and spatial coefficients by it. The trait regression's `G`, `A` and `C` and the community mean are held, and enter through the prior means. In the prototype the smallest effective sample size of `tau` over the 6 species rose from 20 to 320 of 2,000 draws at 3 samples per site, and from 42 to 275 at 1.
- **The shift moves (Claude; question 19).** `MCMCparams$count_shift` is "none", "compensated" (option 3) or "both" (options 3 and 1). The default is "compensated" until Task 14 has compared the three; the default is then set from that comparison in one line. The moves need the community prior; with the fixed prior the setting is "none".
- **The stored WAIC has one term per site and species,** with the occupancy state summed out, for every site and species with at least one count that is not missing. Stage 2's plain count fit has one term per sample row.
- **Variation partitioning (decided, Doug, 5 December 2026; question 12).** The partition is on the standard deviation across sites of the expected count with absences included, the occupancy probability times the expected count where present. That was Claude's recommendation, because it is the mean of the data. Alex preferred the expected count where present and called it a matter of preference; that alternative is one line in `SD()` (Task 5). `tau_0` cancels from the shares either way.
- **`predictNewSites()` gains `quantity` and `effort`.** For a shared-predictor fit the default quantity is "occupancy", so the function's default result means what it means for an occupancy fit. The others are `"count_present"`, "count" and "detection" (the probability of counting at least one individual at `effort`).
- **Count fits refuse the grouped coefficient prior (decided, Doug, 5 December 2026).** The design gave this error to the embedding work, which merged on 3 December 2026 without it. Stage 3 adds it for both count models: `embeddingVars`, or `b_prior = "grouped"`, with `countModel` stops. The first use needs embeddings in the shared-predictor model. That is the first follow-up after this stage, kept apart so that a problem in stage 3's measurements cannot be confused with one in the embedding block. The interweaving step already takes one prior standard deviation per covariate, so what is missing is the scale-expansion moves, which `axis_move_start()` gives to binary fits only, and a recovery run with an embedding block.
- **The simulator** draws the shared-predictor model when `list_jsdmParams` holds both `count_tau0` and `count_tau`.
- **Chao1 is computed in the measurement script,** in its bias-corrected form, so no package is added.
- **`returnLatentPresences()` is not extended.** It is written around the two-stage data layout. The occupancy state of a shared-predictor fit is read with `computeConditionalOccupancyProbs()`.
- **No comparison with another package.** None fits this model. The checks are tests that pin each conditional against a direct calculation, tests that pin each Metropolis ratio against a joint density coded separately, a recovery test, and Task 14.
- **A community prior on the log size (Task 15; decided, Doug, 12 December 2026).** Built. Alex's reply of 12 December 2026 did not answer the question directly but raised how the size sets the split of a rare species' zeros between absence and the count distribution, so Doug chose to build the comparison as the measurement of that. The fixed half-normal stays the default. The rest of the plan does not depend on this task.

## Review Focus

- **A species never counted, and a species counted at every site.** The first has nothing to set `tau_0`, `tau` or the size; the second has an occupancy state that is 1 everywhere, so only the priors set the scale of its predictor. Both must fit with finite draws. Pinned in Task 6.
- **A site with no count for a species, and a site with no counts at all.** The occupancy state there is drawn from the occupancy probability alone. Pinned in Tasks 4 and 6.
- **A conditional for `tau` that lies far below zero.** The truncated draw must stay finite and positive. Pinned in Task 4.
- **Replicate samples with different efforts.** A zero from a long exposure is stronger evidence of absence than a zero from a short one. Pinned in Task 4.
- **One species, or the fixed intercept prior.** The shift moves need the community prior; the fit must run without them and say so if they were asked for. Pinned in Tasks 2 and 6.
- **A user who sets a count-only entry in another fit.** `count_tau_sd`, `count_interweave` or `count_shift` without the shared-predictor model is an error that names the entry. Pinned in Task 2.

---

### Task 1: Reference fits and the baseline

**Files:**
- Create: `dev/count-model/stage3-unchanged.R`

**Interfaces:**
- Produces: `Rscript dev/count-model/stage3-unchanged.R save <dir>` and `... check <dir>`, with `<dir>` outside the repository. `check` prints one line per fit and exits with status 1 if any differs.

- [ ] **Step 1: Write the script** as a copy of `dev/count-model/stage2-unchanged.R` with two plain count fits added to its four, saved as `counts.rds` and `counts_spatial.rds`. Each fit is preceded by `set.seed(77)`. The first is below; the second is the same with `useSpatField = TRUE` and `spatial = TRUE`.

```r
fit_fixture(simulate_fixture("counts", useSpatField = FALSE, seed = 11), spatial = FALSE,
            countModel = list(occupancy = FALSE, offset = "Effort"))
```

- [ ] **Step 2: Save the references before any other edit, and check them.**

Run: `Rscript dev/count-model/stage3-unchanged.R save /tmp/occjsdm-stage3-reference`, then the same with `check`.
Expected: six `.rds` files, then six lines ending "identical".

- [ ] **Step 3: Record the baseline of the whole suite.**

Run: `Rscript -e 'devtools::test()' 2>&1 | tail -n 8`
Expected: note the FAIL, WARN, SKIP and PASS counts. Later tasks compare with them.

- [ ] **Step 4: Commit**

```bash
git add -f dev/count-model/stage3-unchanged.R
git commit -m "Add the before-and-after check for count model stage 3"
```

### Task 2: Read the shared-predictor settings

**Files:**
- Modify: `R/count_model.R` (`read_count_model()`, and three new functions)
- Modify: `R/runOccJSDM.R` (near lines 740, 770, 1174 to 1200 and 1572)
- Modify: `tests/testthat/helper-fixtures.R` (move `count_setup()` here from `test-count-model.R`, unchanged)
- Modify: `tests/testthat/test-count-model.R` (drop the "not available yet" expectation)
- Create: `tests/testthat/test-count-occupancy.R`

**Interfaces:**
- Produces: `read_count_model()` returns `occupancy = TRUE` instead of stopping.
- Produces: `read_count_tau_prior(priors, count_model)` returns `NULL` unless `count_model$occupancy` is `TRUE`, and then `list(tau0_sd = , tau_sd = )` from `priors$count_tau0_sd` (default 2) and `priors$count_tau_sd` (default 1).
- Produces: `read_count_moves(MCMCparams, count_model, intercept_prior)` returns `NULL` unless `count_model$occupancy` is `TRUE`, and then `list(interweave = , shift = )` from `MCMCparams$count_interweave` (default `TRUE`) and `MCMCparams$count_shift` (default "compensated" with the community prior, "none" otherwise).
- Produces: in `runOccJSDM()`, `jsdmModel` is `"counts_occupancy"` for the shared-predictor model; `list_data$count` gains `occupancy`, `tau0_sd`, `tau_sd` and `moves`; the setup returned under `options(occJSDM.return_count_setup = TRUE)` gains `jsdmModel`.

- [ ] **Step 1: Write the failing tests** in `tests/testthat/test-count-occupancy.R`.

```r
info <- data.frame(Site = c("a", "a", "b"), days = c(1, 2, 4))
shared <- list(occupancy = TRUE)
plain <- list(occupancy = FALSE)

test_that("countModel accepts the shared-predictor model", {
  got <- occJSDM:::read_count_model(list(occupancy = TRUE, offset = "days"), info)
  expect_true(got$occupancy)
  expect_equal(got$log_effort, log(c(1, 2, 4)))
})

test_that("the priors on tau_0 and tau belong to the shared-predictor model", {
  f <- occJSDM:::read_count_tau_prior
  expect_identical(f(list(), shared), list(tau0_sd = 2, tau_sd = 1))
  expect_identical(f(list(count_tau0_sd = 3, count_tau_sd = 0.5), shared), list(tau0_sd = 3, tau_sd = 0.5))
  expect_null(f(list(), plain))
  expect_null(f(list(), NULL))
  expect_error(f(list(count_tau_sd = 1), plain), "count_tau_sd requires countModel with occupancy = TRUE")
  expect_error(f(list(count_tau0_sd = 1), NULL), "count_tau0_sd requires countModel with occupancy = TRUE")
  expect_error(f(list(count_tau0_sd = 0), shared), "count_tau0_sd must be a finite positive number")
  expect_error(f(list(count_tau_sd = c(1, 2)), shared), "count_tau_sd must be a finite positive number")
})

test_that("the extra moves are read with their defaults", {
  f <- occJSDM:::read_count_moves
  community <- list(type = "community")
  expect_identical(f(list(), shared, community), list(interweave = TRUE, shift = "compensated"))
  expect_identical(f(list(), shared, list()), list(interweave = TRUE, shift = "none"))
  expect_identical(f(list(count_interweave = FALSE, count_shift = "both"), shared, community),
                   list(interweave = FALSE, shift = "both"))
  expect_null(f(list(), plain, community))
  expect_error(f(list(count_shift = "none"), plain, community), "count_shift requires countModel with occupancy = TRUE")
  expect_error(f(list(count_interweave = TRUE), NULL, community), "count_interweave requires countModel with occupancy = TRUE")
  expect_error(f(list(count_shift = "compensated"), shared, list()), "count_shift requires b0_prior = 'community'")
  expect_error(f(list(count_shift = "option3"), shared, community), "count_shift must be \"none\", \"compensated\" or \"both\"")
  expect_error(f(list(count_interweave = NA), shared, community), "count_interweave must be TRUE or FALSE")
})

test_that("a shared-predictor fit is set up as a count fit with its own JSDM name", {
  info <- data.frame(Site = c("b", "a", "b", "c", "a"), elev = c(20, 10, 20, 30, 10), days = c(1, 2, 3, 4, 5))
  y <- matrix(c(5, 0, 7, 2, 1, 0, 0, 3, 9, 4), 5, 2, dimnames = list(NULL, c("s1", "s2")))
  got <- count_setup(list(info = info, OTU = y), occCovariates = "elev",
                     countModel = list(occupancy = TRUE, offset = "days"))
  expect_identical(got$model, "counts")
  expect_identical(got$jsdmModel, "counts_occupancy")
  expect_true(got$count$occupancy)
  expect_identical(got$count$site_index, c(1L, 1L, 2L, 2L, 3L))
  expect_identical(got$count[c("tau0_sd", "tau_sd")], list(tau0_sd = 2, tau_sd = 1))
  expect_identical(got$count$moves, list(interweave = TRUE, shift = "compensated"))
  expect_identical(got$intercept_prior$type, "community")
  plain_setup <- count_setup(list(info = info, OTU = y), occCovariates = "elev", countModel = list(occupancy = FALSE))
  expect_identical(plain_setup$jsdmModel, "counts")
  expect_false(plain_setup$count$occupancy)
})

test_that("count fits refuse the grouped coefficient prior and collCovariates", {
  info <- data.frame(Site = 1:6, elev = c(1, 3, 2, 5, 4, 6), emb = c(2, 1, 4, 3, 6, 5))
  y <- cbind(s1 = c(3, 0, 12, 1, 0, 2), s2 = c(0, 4, 1, 0, 7, 2))
  for (occupancy in c(TRUE, FALSE)) {
    expect_error(count_setup(list(info = info, OTU = y), occCovariates = c("elev", "emb"),
                             listParams = list(embeddingVars = "emb"), countModel = list(occupancy = occupancy)),
                 "cannot be fitted with the grouped coefficient prior")
    expect_error(count_setup(list(info = info, OTU = y), occCovariates = "elev",
                             listPriors = list(b_prior = "grouped"), countModel = list(occupancy = occupancy)),
                 "cannot be fitted with the grouped coefficient prior")
  }
  expect_error(count_setup(list(info = info, OTU = y), collCovariates = "elev", countModel = list(occupancy = TRUE)),
               "collCovariates are not used")
})
```

- [ ] **Step 2: Run them and see them fail.**

Run: `Rscript -e 'devtools::test(filter = "count-occupancy")'`
Expected: FAIL, first with "not available yet".

- [ ] **Step 3: Implement.** In `read_count_model()` remove the stop for `occupancy = TRUE`. Add `read_count_tau_prior()` and `read_count_moves()` to `R/count_model.R`, written as `read_size_prior()` and `read_b0_shift()` are. In `runOccJSDM()`: set `jsdmModel`; call the two readers for every fit, so that a count-only entry in another fit is an error; stop with "a count model cannot be fitted with the grouped coefficient prior yet (embeddingVars or b_prior = 'grouped')" when `countModel` is set and the coefficient prior read by `read_coef_prior()` has type "grouped"; add the new entries to `list_data$count` and to `infos$count`.

- [ ] **Step 4: Run the tests and the unchanged check.**

Run: `Rscript -e 'devtools::test(filter = "count")'` and `Rscript dev/count-model/stage3-unchanged.R check /tmp/occjsdm-stage3-reference`
Expected: PASS, and six lines ending "identical".

- [ ] **Step 5: Commit**

```bash
git add R/count_model.R R/runOccJSDM.R tests/testthat
git commit -m "Read the settings of the shared-predictor count model"
```

### Task 3: Simulate the shared-predictor model

**Files:**
- Modify: `R/simulateData.R` (the checks near line 261, the count draw near line 423, `true_params` near line 495, and the roxygen)
- Modify: `tests/testthat/helper-fixtures.R` (`simulate_fixture()` gains `count_occupancy = FALSE`)
- Test: `tests/testthat/test-count-occupancy.R`

**Interfaces:**
- Produces: `simulateOccJSDMData(..., model = "counts")` with `list_jsdmParams$count_tau0` and `list_jsdmParams$count_tau`, each one value per species, draws `z` from `plogis(eta)` and then counts that are zero where `z` is 0 and negative binomial with mean `effort * exp(count_tau0 + count_tau * eta)` where it is 1. `true_params` gains `z_true` (sites by species, with dimnames), `count_tau0_true` and `count_tau_true`.
- Produces: `simulate_fixture(model = "counts", count_occupancy = TRUE)` sets `count_tau0 = rep(1, S)` and `count_tau = rep(0.7, S)`.

- [ ] **Step 1: Write the failing test.**

```r
test_that("the simulator draws the shared-predictor model", {
  sim <- simulate_fixture(model = "counts", n = 60, S = 3, M = 2, seed = 4, count_occupancy = TRUE)
  truth <- sim$true_params
  y <- sim$data_list$OTU
  site <- sim$data_list$info$Site
  expect_identical(dim(truth$z_true), c(60L, 3L))
  expect_true(all(truth$z_true %in% c(0, 1)))
  expect_true(all(y[truth$z_true[site, ] == 0] == 0))
  expect_true(any(y[truth$z_true[site, ] == 1] > 0))
  expect_equal(truth$count_tau0_true, rep(1, 3))
  expect_equal(truth$count_tau_true, rep(0.7, 3))
  expect_identical(simulate_fixture(model = "counts", n = 60, S = 3, M = 2, seed = 4, count_occupancy = TRUE), sim)
  expect_null(simulate_fixture(model = "counts", n = 60, S = 3, M = 2, seed = 4)$true_params$z_true)
})

test_that("the simulator needs tau_0 and tau together, and tau positive", {
  settings <- list(n = 5, S = 2, g = 1, M = rep(1, 5), P = 1, K = 1, ncov_psi = 1, ncov_theta = 1)
  jsdm <- list(gt = 1, d = 0, ds = 0, sigma_b = 1, sigma_bs = 1, sigma_ts = 1, sigma_h = 1,
               sigma_s = 1, l_s = 1, tau = rep(1, 2), rnb = c(1, 1), useSpatField = FALSE)
  expect_error(simulateOccJSDMData(settings, list(), c(jsdm, list(count_tau = c(1, 1))), "counts"),
               "count_tau0 and count_tau must be given together")
  expect_error(simulateOccJSDMData(settings, list(), c(jsdm, list(count_tau0 = c(0, 0), count_tau = c(1, -1))), "counts"),
               "count_tau must give one positive value per species")
})
```

- [ ] **Step 2: Run and see it fail** (`unused argument (count_occupancy = TRUE)`).

- [ ] **Step 3: Implement.** The occupancy draw is `stats::rbinom(n * S, 1, stats::plogis(eta))`, made after every other random draw and just before the counts, so that no existing simulation moves. Document the two entries and the three new `true_params` elements in the roxygen, and run `roxygen2::roxygenise()`.

- [ ] **Step 4: Run the tests and the unchanged check** (which compares the simulated data of all six fits).

Expected: PASS, and six lines ending "identical".

- [ ] **Step 5: Commit**

```bash
git add R/simulateData.R man tests/testthat
git commit -m "Simulate the shared-predictor count model"
```

### Task 4: The likelihood pieces

**Files:**
- Create: `R/count_occupancy.R`
- Create: `tests/testthat/test-count-occupancy-pieces.R`

**Interfaces:**
- Consumes: `count_log_mean()`, `count_working_response()`, `nbLogPmf_cpp()`, `samplePGvariables_parallel()` and `samplePGcount_cpp()`, unchanged.
- Produces, with `n` sites, `N` sample rows and `S` species:
  - `count_abundance_predictor(eta, tau0, tau)`: `n` by `S`, `tau0[s] + tau[s] * eta[i, s]`.
  - `count_occupancy_loglik(y, log_mean, size, site_index, n)`: a list of two `n` by `S` matrices. `l1` is the sum over a site's rows of the negative-binomial log probability of each count that is not missing. `l0` is 0 where no count of the site is positive and `-Inf` where one is.
  - `count_occupancy_marginal(eta, l1, l0)`: `n` by `S`, the log of `psi * exp(l1) + (1 - psi) * exp(l0)` with `psi = plogis(eta)`, computed on the log scale as `b0_shift_loglik()` computes its terms.
  - `count_occupancy_z(eta, l1, l0)`: `n` by `S` of 0 and 1, each 1 with probability `plogis(eta + l1 - l0)`, from one call of `stats::runif(n * S)`.
  - `count_occupancy_working_response(y, z, eta, tau0, tau, size, site_index, log_effort)`: a list of `k`, `Omega`, `S0` and `S1`, each `n` by `S`.
  - `count_tau_draw(eta, S0, S1, tau0_sd, tau_sd)`: a list of `tau0` and `tau`, each of length `S`.

The algebra these implement, per site and species, with `o = log_effort - log(size)` per sample row and sums over the site's rows that are occupied and not missing:

```
omega1 from PG(1, eta)
omega2 from PG(y + size, tau0 + tau * eta + o)        one per sample row
S0 = sum(omega2)
S1 = sum((y - size) / 2 - omega2 * o)
k     = (z - 1/2) + tau * (S1 - tau0 * S0)
Omega = omega1 + tau^2 * S0

tau0 and tau, per species, sums over sites:
Q = [ sum(S0)        sum(S0 * eta)   ]  +  diag(1 / tau0_sd^2, 1 / tau_sd^2)
    [ sum(S0 * eta)  sum(S0 * eta^2) ]
b = ( sum(S1), sum(S1 * eta) )
V = solve(Q),  m = V b
tau         from Normal(m[2], V[2,2]) truncated to tau > 0
tau0 | tau  from Normal(m[1] + V[1,2] / V[2,2] * (tau - m[2]),  V[1,1] - V[1,2]^2 / V[2,2])
```

- [ ] **Step 1: Write the failing tests.**

```r
site_index <- c(1L, 1L, 2L, 3L, 3L, 3L)
log_effort <- log(c(1, 2, 1, 0.5, 1, 4))
size <- c(0.7, 3)
tau0 <- c(0.4, -0.2)
tau <- c(0.8, 1.3)
set.seed(3)
eta <- matrix(stats::rnorm(6), 3, 2)
y <- cbind(c(0, 0, 4, 0, NA, 0), c(2, 0, 0, NA, NA, NA))

test_that("the site log-likelihoods sum a site's observed counts", {
  a <- occJSDM:::count_abundance_predictor(eta, tau0, tau)
  expect_equal(a, sweep(sweep(eta, 2, tau, "*"), 2, tau0, "+"))
  log_mean <- occJSDM:::count_log_mean(a, site_index, log_effort)
  got <- occJSDM:::count_occupancy_loglik(y, log_mean, size, site_index, 3L)
  direct <- stats::dnbinom(y, size = rep(size, each = 6), mu = exp(log_mean), log = TRUE)
  direct[is.na(direct)] <- 0
  expect_equal(got$l1, unname(rowsum(direct, site_index)))
  expect_equal(unname(got$l0), cbind(c(0, -Inf, 0), c(-Inf, 0, 0)))
  expect_identical(got$l1[3, 2], 0)   # no count of species 2 at site 3
  marginal <- occJSDM:::count_occupancy_marginal(eta, got$l1, got$l0)
  expect_equal(marginal, log(stats::plogis(eta) * exp(got$l1) + stats::plogis(-eta) * exp(got$l0)))
})

test_that("the occupancy state follows its conditional", {
  set.seed(1)
  draw <- function(l1, l0) mean(occJSDM:::count_occupancy_z(matrix(0.3, 20000, 1), matrix(l1, 20000, 1), matrix(l0, 20000, 1)))
  expect_identical(draw(-5, -Inf), 1)                          # a positive count
  expect_lt(abs(draw(0, 0) - stats::plogis(0.3)), 0.015)       # no count at the site
  expect_lt(abs(draw(log(0.2), 0) - stats::plogis(0.3 + log(0.2))), 0.015)
})

test_that("a zero count from more effort is stronger evidence of absence", {
  # two sites with one zero count each, the same predictor, efforts 1 and 4
  log_mean <- occJSDM:::count_log_mean(matrix(0.4, 2, 1), 1:2, log(c(1, 4)))
  ll <- occJSDM:::count_occupancy_loglik(matrix(0, 2, 1), log_mean, 2, 1:2, 2L)
  expect_lt(ll$l1[2, 1], ll$l1[1, 1])
  expect_equal(ll$l1[2, 1], stats::dnbinom(0, size = 2, mu = 4 * exp(0.4), log = TRUE))
  present <- stats::plogis(0.3 + ll$l1[, 1])     # the probability count_occupancy_z() uses
  expect_lt(present[2], present[1])
  expect_lt(present[1], stats::plogis(0.3))
})

test_that("k and Omega add the occupancy term to the count term of occupied cells", {
  z <- cbind(c(0, 1, 1), c(1, 0, 1))
  setOccJSDMSeed(5L)
  got <- occJSDM:::count_occupancy_working_response(y, z, eta, tau0, tau, size, site_index, log_effort)
  a <- occJSDM:::count_abundance_predictor(eta, tau0, tau)
  occupied <- z[site_index, ] == 1 & !is.na(y)
  y0 <- replace(y, is.na(y), 0)
  o <- outer(log_effort, log(size), "-")
  setOccJSDMSeed(5L)
  omega1 <- samplePGvariables_parallel(eta)
  omega2 <- samplePGcount_cpp(sweep(y0, 2, size, "+"), a[site_index, ] + o) * occupied
  S0 <- unname(rowsum(omega2, site_index))
  S1 <- unname(rowsum((sweep(y0, 2, size, "-") / 2 - omega2 * o) * occupied, site_index))
  expect_equal(got$S0, S0)
  expect_equal(got$S1, S1)
  expect_equal(got$Omega, omega1 + sweep(S0, 2, tau^2, "*"))
  expect_equal(got$k, (z - 0.5) + sweep(S1 - sweep(S0, 2, tau0, "*"), 2, tau, "*"))
  expect_identical(got$S0[1, 1], 0)   # unoccupied: no count term
  # the Gaussian form in eta equals the sum of the augmented terms, up to a constant
  augmented <- function(e) {
    phi <- sweep(sweep(e, 2, tau, "*"), 2, tau0, "+")[site_index, ] + o
    (z - 0.5) * e - omega1 * e^2 / 2 +
      unname(rowsum((sweep(y0, 2, size, "-") / 2 * phi - omega2 * phi^2 / 2) * occupied, site_index))
  }
  gaussian <- function(e) got$k * e - got$Omega * e^2 / 2
  other <- eta + 0.7
  expect_equal(augmented(other) - augmented(eta), gaussian(other) - gaussian(eta))
})

test_that("tau_0 and tau are drawn from their truncated bivariate normal", {
  skip_if_not_installed("MASS")
  set.seed(8)
  n <- 40
  e <- matrix(stats::rnorm(n), n, 1)
  S0 <- matrix(stats::rexp(n, 2), n, 1)
  S1 <- matrix(stats::rnorm(n, 0.02, 0.3), n, 1)   # small, so that tau's untruncated mean is within reach of zero
  draws <- replicate(20000, unlist(occJSDM:::count_tau_draw(e, S0, S1, 2, 1)))
  D <- cbind(1, e)
  V <- solve(crossprod(D * S0[, 1], D) + diag(c(1 / 4, 1)))
  m <- V %*% crossprod(D, S1)
  ref <- MASS::mvrnorm(400000, m, V)
  ref <- ref[ref[, 2] > 0, ]
  expect_true(all(draws["tau", ] > 0))
  expect_lt(max(abs(rowMeans(draws) - colMeans(ref))), 0.02)
  expect_lt(max(abs(apply(draws, 1, stats::sd) - apply(ref, 2, stats::sd))), 0.02)
  expect_lt(abs(stats::cor(draws[1, ], draws[2, ]) - stats::cor(ref[, 1], ref[, 2])), 0.03)
})

test_that("tau is drawn from its prior with no occupied cell, and stays positive far below zero", {
  set.seed(9)
  nothing <- matrix(0, 10, 4000)
  prior <- occJSDM:::count_tau_draw(matrix(stats::rnorm(40000), 10, 4000), nothing, nothing, 2, 1)
  expect_lt(abs(stats::sd(prior$tau0) - 2), 0.1)
  expect_lt(abs(mean(prior$tau) - sqrt(2 / pi)), 0.04)
  e <- matrix(seq(1, 3, length.out = 50), 50, 1)
  far <- occJSDM:::count_tau_draw(e, matrix(20, 50, 1), -400 * e, 2, 1)   # tau's mean is about 370 sd below zero
  expect_true(is.finite(far$tau) && far$tau > 0 && is.finite(far$tau0))
})
```

- [ ] **Step 2: Run and see them fail** (the functions do not exist).

Run: `Rscript -e 'devtools::test(filter = "count-occupancy-pieces")'`

- [ ] **Step 3: Implement the six functions in `R/count_occupancy.R`.** `count_occupancy_working_response()` draws `omega1` with `samplePGvariables_parallel(eta)` first, then calls `count_working_response()` on the counts with the unoccupied cells set to `NA` and the predictor `count_abundance_predictor(eta, tau0, tau)`; that call's `Omega` is `S0` and its `k` is `S1`. The truncated draw of `tau` works in the upper tail on the log scale, so that it stays finite when the mean is many standard deviations below zero:

```r
log_tail <- stats::pnorm(0, mean, sd, lower.tail = FALSE, log.p = TRUE)
tau <- stats::qnorm(log(stats::runif(S)) + log_tail, mean, sd, lower.tail = FALSE, log.p = TRUE)
```

- [ ] **Step 4: Run the tests.** Expected: PASS.

- [ ] **Step 5: Commit**

```bash
git add R/count_occupancy.R tests/testthat/test-count-occupancy-pieces.R
git commit -m "Add the likelihood pieces of the shared-predictor count model"
```

### Task 5: The scale of the variation partitioning

**Files:**
- Modify: `R/jsdmfun.R` (`SD()` near line 1948 and `computeVariancePartitioning_stdevs()` near line 1965)
- Test: `tests/testthat/test-count-occupancy-pieces.R`

**Interfaces:**
- Produces: `SD(eta, model, tau = NULL)` and `computeVariancePartitioning_stdevs(XB, SE, UL, model, tau = NULL)`. For `"counts_occupancy"`, `SD()` is the standard deviation across sites of `plogis(eta) * exp(tau * eta)`, with `tau` one value per species (column). Every other model ignores `tau`.

- [ ] **Step 1: Write the failing test.**

```r
test_that("the shared-predictor partition is on the expected count with absences included", {
  set.seed(2)
  e <- matrix(stats::rnorm(60), 20, 3)
  tau <- c(0.5, 1, 1.5)
  direct <- apply(stats::plogis(e) * exp(sweep(e, 2, tau, "*")), 2, stats::sd)
  expect_equal(occJSDM:::SD(e, "counts_occupancy", tau), direct)
  expect_identical(occJSDM:::SD(e, "binary"), occJSDM:::SD(e, "binary", tau))
  expect_identical(occJSDM:::SD(e, "counts"), occJSDM:::SD(e, "counts", tau))
  shares <- occJSDM:::computeVariancePartitioning_stdevs(e, 0.5 * e[, 3:1], 0 * e, "counts_occupancy", tau)
  expect_equal(rowSums(shares), rep(1, 3), ignore_attr = TRUE)
  expect_error(occJSDM:::SD(e, "counts_occupancy"), "tau")
})
```

- [ ] **Step 2: Run and see it fail** ("Using unavailable model").

- [ ] **Step 3: Implement.** One new branch in `SD()`, which stops with a message naming `tau` when it is `NULL`, and `tau` passed through by `computeVariancePartitioning_stdevs()`. Put a comment on the branch: Doug chose this quantity on 5 December 2026 (question 12), and the alternative, the expected count where present, is `exp(sweep(eta, 2, tau, "*"))`.

- [ ] **Step 4: Run the tests and the unchanged check.** Expected: PASS, and six lines ending "identical".

- [ ] **Step 5: Commit**

```bash
git add R/jsdmfun.R tests/testthat/test-count-occupancy-pieces.R
git commit -m "Partition variation on the expected count in the shared-predictor model"
```

### Task 6: The sampler, storage and the first fit

**Files:**
- Modify: `R/jsdmfun.R` (`update_jSDMcoef()`: line 1425, the branch near 1464, the outputs near 1684 and the returned list)
- Modify: `R/chains.R` (`run_one_chain()`: the output arrays near 465 and 502, the latent sums near 519, the WAIC setup near 528, the state near 671, the occupancy draw near 731, the size step near 769, the storage near 832 and 867, the WAIC near 887, the chain's returned list near 921 to 964)
- Modify: `R/runOccJSDM.R` (the output arrays near 1224 and 1276, the chain results near 1361 and 1392, the latent means near 1422, `results_output` near 1500 and 1517, `infos$count` near 1572)
- Create: `tests/testthat/helper-count-occupancy.R` (holds `shared_fit()`, which several test files use)
- Test: `tests/testthat/test-count-occupancy.R`

**Interfaces:**
- Consumes: Task 4's six functions; Task 5's `tau` argument; `count_size_step()`.
- Produces: `update_jSDMcoef()` accepts `model = "counts_occupancy"`, reads `list_params$count_tau0` and `list_params$count_tau`, and returns them updated, with `psi = logistic(eta)`.
- Produces: a fit with `results_output$jsdm_output$count_tau0_output` and `count_tau_output` (species by kept iterations by chains), `size_output` and `zeros_output` as in stage 2, and `results_output$z_output` and `psi_output` exactly as an occupancy fit stores them (posterior means when `summarisedLatentPresences` is `TRUE`, draws otherwise). `results_output$count_present_output` is the expected count where present per unit of effort, `exp(count_tau0 + count_tau * eta)`, stored in the same two forms as `psi_output`.

One iteration of a shared-predictor fit, in order:

```
log_mean <- count_log_mean(count_abundance_predictor(eta, count_tau0, count_tau), site_index, log_effort)
ll       <- count_occupancy_loglik(y, log_mean, size, site_index, n)
(Tasks 7 and 8 put their moves here; they change eta, and one of them changes ll)
z        <- count_occupancy_z(eta, ll$l1, ll$l0)
update_jSDMcoef(model = "counts_occupancy"):
    working <- count_occupancy_working_response(y, z, eta, count_tau0, count_tau, size, site_index, log_effort)
    the unchanged block, given working$k and working$Omega under the name "binary"
    count_tau_draw(the new eta, working$S0, working$S1, tau0_sd, tau_sd)
size step: count_size_step() at the new log mean, with include = (z[site_index, ] == 1)
```

- [ ] **Step 1: Write the helper and the failing tests.** In `tests/testthat/helper-count-occupancy.R`:

```r
shared_fit <- function(sim, spatial = FALSE, MCMCparams = FIXTURE_MCMC)
  fit_fixture(sim, spatial = spatial, MCMCparams = MCMCparams,
              countModel = list(occupancy = TRUE, offset = "Effort"))
```

In `tests/testthat/test-count-occupancy.R`:

```r
test_that("a shared-predictor fit runs, stores its parameters and reproduces from its seed", {
  sim <- simulate_fixture(model = "counts", n = 40, S = 4, M = 2, useSpatField = FALSE, seed = 8, count_occupancy = TRUE)
  sim$data_list$OTU[, 1] <- 0                             # a species never counted
  sim$data_list$OTU[, 2] <- sim$data_list$OTU[, 2] + 1    # a species counted in every sample
  set.seed(21); fit <- shared_fit(sim)
  jsdm <- fit$results_output$jsdm_output
  expect_identical(fit$infos$model, "counts")
  expect_identical(fit$infos$jsdmModel, "counts_occupancy")
  expect_true(fit$infos$count$occupancy)
  for (name in c("count_tau0_output", "count_tau_output", "size_output")) {
    expect_equal(dim(jsdm[[name]]), c(4L, FIXTURE_MCMC$niter, FIXTURE_MCMC$nchain))
    expect_true(all(is.finite(jsdm[[name]])))
  }
  expect_true(all(jsdm$count_tau_output > 0) && all(jsdm$size_output > 0))
  expect_true(all(is.finite(jsdm$B0_output)))
  psi <- fit$results_output$psi_output
  z <- fit$results_output$z_output
  expect_equal(dim(psi), c(40L, 4L))
  expect_true(all(psi > 0 & psi < 1))
  expect_true(all(z[, 2] == 1))        # a positive count fixes the site as occupied
  expect_lt(mean(z[, 1]), 1)
  present <- fit$results_output$count_present_output
  expect_equal(dim(present), c(40L, 4L))
  expect_true(all(is.finite(present) & present > 0))
  expect_true(is.finite(fit$results_output$WAIC))
  expect_true(all(jsdm$zeros_output <= 80))
  set.seed(21); again <- shared_fit(sim)
  expect_identical(again$results_output, fit$results_output)
  set.seed(21); plain <- fit_fixture(sim, spatial = FALSE, countModel = list(occupancy = FALSE, offset = "Effort"))
  expect_null(plain$results_output$jsdm_output$count_tau_output)
  expect_null(plain$results_output$psi_output)
  expect_null(plain$results_output$count_present_output)
})

test_that("a shared-predictor fit with missing counts runs, with and without a spatial field", {
  for (spatial in c(FALSE, TRUE)) {
    sim <- simulate_fixture(model = "counts", n = 40, S = 4, M = 2, useSpatField = spatial, seed = 8, count_occupancy = TRUE)
    y <- sim$data_list$OTU
    sites <- unique(sim$data_list$info$Site)
    set.seed(4); y[sample(length(y), 60)] <- NA
    y[sim$data_list$info$Site %in% sites[1:5], 1] <- NA   # species 1 not counted at five sites
    y[sim$data_list$info$Site == sites[6], ] <- NA        # one site with no counts at all
    sim$data_list$OTU <- y
    set.seed(21); fit <- shared_fit(sim, spatial = spatial)
    jsdm <- fit$results_output$jsdm_output
    expect_true(all(is.finite(jsdm$count_tau0_output)) && all(is.finite(jsdm$count_tau_output)))
    expect_true(all(is.finite(jsdm$size_output)) && all(is.finite(jsdm$B0_output)))
    expect_true(is.finite(fit$results_output$WAIC))
    expect_true(all(jsdm$zeros_output <= colSums(!is.na(y))))
  }
})

test_that("one species uses the fixed intercept prior and no shift move", {
  set.seed(3)
  info <- data.frame(Site = rep(1:30, each = 2), elev = rep(stats::rnorm(30), each = 2))
  occupied <- rep(stats::rbinom(30, 1, 0.6), each = 2)
  y <- matrix(occupied * stats::rnbinom(60, size = 2, mu = 4), 60, 1, dimnames = list(NULL, "s1"))
  fit <- suppressMessages(suppressWarnings(runOccJSDM(list(info = info, OTU = y), occCovariates = "elev",
    countModel = list(occupancy = TRUE), MCMCparams = FIXTURE_MCMC)))
  expect_null(fit$infos$intercept_prior$type)
  expect_identical(fit$infos$count$moves$shift, "none")
  expect_true(all(is.finite(fit$results_output$jsdm_output$count_tau_output)))
})

test_that("the occupancy state is stored as draws when asked", {
  sim <- simulate_fixture(model = "counts", n = 40, S = 3, M = 2, useSpatField = FALSE, seed = 5, count_occupancy = TRUE)
  fit <- suppressMessages(suppressWarnings(runOccJSDM(sim$data_list, occCovariates = fixture_occ_covariates(),
    listParams = list(n_factors = 2L), countModel = list(occupancy = TRUE, offset = "Effort"),
    MCMCparams = FIXTURE_MCMC, summarisedLatentPresences = FALSE)))
  expect_equal(dim(fit$results_output$z_output), c(40L, 3L, FIXTURE_MCMC$niter, FIXTURE_MCMC$nchain))
  expect_true(all(fit$results_output$z_output %in% c(0, 1)))
})
```

- [ ] **Step 2: Run and see them fail.**

- [ ] **Step 3: Implement the branch of `update_jSDMcoef()`.** `gaussian_model` is "binary" for both count models. The new branch forms `k` and `Omega` from `count_occupancy_working_response()`, reading `z` from `list_data$z`. After the function's last change to the predictor, and before the variation partitioning, it draws `count_tau_draw()` from the recomputed predictor and the same `S0` and `S1`, and passes the new `count_tau` to `computeVariancePartitioning_stdevs()`.

- [ ] **Step 4: Implement the chain.** Start values: `count_tau0 = rep(0, S)`, `count_tau = rep(1, S)`, size 1. The occupancy draw goes where the occupancy model draws `z`. Storage at kept iterations:
  - `count_tau0`, `count_tau` and the size;
  - `z` and `psi`, through the code that stores them for an occupancy fit, with its conditions widened to this model, and the expected count where present beside `psi`;
  - one replicate number of zeros per species: a cell that is not missing is a zero when a fresh `z` drawn from `psi` for its site is 0, or when a fresh negative-binomial draw at the cell is 0;
  - the WAIC term `count_occupancy_marginal()` at the stored state, for every site and species with at least one count that is not missing.

- [ ] **Step 5: Implement the output in `runOccJSDM()`**: the two new arrays in `jsdm_output`; `z_output`, `psi_output` and `count_present_output`; and the size message as for a plain count fit.

- [ ] **Step 6: Run the count tests and the unchanged check.**

Run: `Rscript -e 'devtools::test(filter = "count")'` and the `check` command of Task 1.
Expected: PASS, and six lines ending "identical".

- [ ] **Step 7: Commit**

```bash
git add R/jsdmfun.R R/chains.R R/runOccJSDM.R tests/testthat/test-count-occupancy.R
git commit -m "Fit the shared-predictor count model"
```

### Task 7: The interweaving step

**Files:**
- Create: `R/count_moves.R`
- Modify: `tests/testthat/helper-count-occupancy.R` (add `shared_log_joint()`)
- Create: `tests/testthat/test-count-moves.R`
- Modify: `R/chains.R` (the marked place in Task 6's iteration; the counters), `R/runOccJSDM.R` (`infos$count$interweave`)

**Interfaces:**
- Consumes: `count_occupancy_marginal()`.
- Produces: `count_interweave_logratio(scale, eta, l1, l0, own, own_mean, own_sd, tau, tau_sd)` returns one log acceptance ratio per species. `own` is `q` by `S`: each species' intercept, its `p` coefficients, its `d` loadings and its `ps` spatial coefficients, so `q = 1 + p + d + ps`. `own_mean` (`q` by `S`) and `own_sd` (length `q`) are the prior means and standard deviations that `sample_BBsL_cpp()` uses for the same rows: `mu_b0`, `M_B`, 0 and `M_Bs`; `sigma_b0`, the per-covariate standard deviations of `B`, 1 and `sigma_bs`. `scale` is one positive factor per species.
- Produces: `count_interweave_step(own, tau, eta, l1, l0, own_mean, own_sd, tau_sd, step, adapt, t)` returns a list of `own`, `tau`, `eta`, `accepted` (logical, per species), `step` (per species) and `t`.
- Produces: the test helper `shared_log_joint()`, the log joint density of the model with the occupancy state summed out, for use here and in Task 8. Its signature is in Step 1.
- Produces: `infos$count$interweave`, a list of `enabled`, `step` and `acceptance` (each species by chains; the acceptance is over kept iterations).

The move, for each species, with `c` the proposed factor:

```
c = exp(step * Normal(0, 1));   tau' = c * tau;   own' = own / c;   eta' = eta / c
log ratio = sum over sites of [ marginal(eta', l1, l0) - marginal(eta, l1, l0) ]
          + sum over the q rows of [ log Normal(own' | own_mean, own_sd) - log Normal(own | own_mean, own_sd) ]
          - (tau'^2 - tau^2) / (2 * tau_sd^2)
          + (1 - q) * log(c)
```

`l1` does not change, because `tau * eta` does not. The last term is the Jacobian: with `tau * own` held fixed and a symmetric walk on `log(tau)`, the density of the new variables is the density of the old ones times `tau^(1 - q)`.

- [ ] **Step 1: Write the helper.**

```r
shared_log_joint <- function(y, site_index, effort, design, own, tau0, tau, size,
                             own_mean, own_sd, tau0_sd, tau_sd, mu_b0 = NULL, hyper = NULL)
```

It is written straight from *The model* in the design, with `stats::dnbinom()`, `stats::dnorm()` and `stats::plogis()` only and no function of the package: the predictor is `design %*% own`; each site and species adds `log(psi * prod(NB of its counts) + (1 - psi) * (all its counts are zero))`; then the Normal log densities of `own`, `tau0` and `tau` (the half-normal's constant may be left out). With `mu_b0` and `hyper` given, the first row of `own_mean` is `mu_b0`, and the Normal log density of `mu_b0` under `hyper$mu_b0_mean` and `hyper$mu_b0_sd` is added.

- [ ] **Step 2: Write the failing tests.**

```r
moves_case <- function() {
  set.seed(12)
  n <- 8; S <- 2
  site_index <- rep(seq_len(n), each = 2)
  effort <- stats::runif(2 * n, 0.5, 3)
  design <- cbind(1, stats::rnorm(n), stats::rnorm(n))       # intercept, one covariate, one factor score
  own <- matrix(stats::rnorm(3 * S, 0, 0.8), 3, S)
  y <- matrix(stats::rnbinom(2 * n * S, size = 2, mu = 2), 2 * n, S)
  y[site_index %in% c(1, 2, 5), 1] <- 0
  y[site_index %in% c(3, 4), 2] <- 0
  list(n = n, S = S, site_index = site_index, effort = effort, design = design, own = own, y = y,
       tau0 = c(0.3, -0.4), tau = c(0.7, 1.2), size = c(1.5, 4),
       own_mean = rbind(rep(-0.5, S), c(0.2, -0.1), 0), own_sd = c(1, 0.5, 1), tau0_sd = 2, tau_sd = 1)
}
case_loglik <- function(case, eta, tau0 = case$tau0, tau = case$tau) {
  log_mean <- occJSDM:::count_log_mean(occJSDM:::count_abundance_predictor(eta, tau0, tau),
                                       case$site_index, log(case$effort))
  occJSDM:::count_occupancy_loglik(case$y, log_mean, case$size, case$site_index, case$n)
}

test_that("the interweaving log ratio is the joint density ratio times the Jacobian", {
  case <- moves_case()
  eta <- case$design %*% case$own
  ll <- case_loglik(case, eta)
  scale <- c(1.4, 0.6)
  got <- occJSDM:::count_interweave_logratio(scale, eta, ll$l1, ll$l0, case$own, case$own_mean, case$own_sd,
                                             case$tau, case$tau_sd)
  joint <- function(own, tau) shared_log_joint(case$y, case$site_index, case$effort, case$design, own, case$tau0, tau,
                                               case$size, case$own_mean, case$own_sd, case$tau0_sd, case$tau_sd)
  for (s in 1:2) {
    own_new <- case$own; own_new[, s] <- case$own[, s] / scale[s]
    tau_new <- case$tau; tau_new[s] <- case$tau[s] * scale[s]
    expect_equal(got[s], joint(own_new, tau_new) - joint(case$own, case$tau) + (1 - 3) * log(scale[s]))
  }
})

test_that("the interweaving step leaves the prior unchanged when there are no data", {
  set.seed(14)
  S <- 4000; n <- 5
  own_mean <- rbind(rep(-0.5, S), rep(0.3, S), 0)
  own_sd <- c(1, 0.5, 1)
  own <- own_mean + own_sd * matrix(stats::rnorm(3 * S), 3, S)
  tau <- abs(stats::rnorm(S))
  design <- cbind(1, stats::rnorm(n), stats::rnorm(n))
  nothing <- matrix(0, n, S)                                  # no counts: l1 and l0 are both 0
  state <- list(own = own, tau = tau, eta = design %*% own)
  for (i in 1:200) {
    state <- occJSDM:::count_interweave_step(state$own, state$tau, state$eta, nothing, nothing,
                                             own_mean, own_sd, 1, step = rep(0.4, S), adapt = FALSE, t = 0L)
  }
  expect_equal(state$eta, design %*% state$own)
  expect_lt(abs(mean(state$tau) - sqrt(2 / pi)), 0.04)
  expect_lt(abs(stats::sd(state$tau) - sqrt(1 - 2 / pi)), 0.04)
  expect_lt(max(abs(apply(state$own - own_mean, 1, stats::sd) - own_sd)), 0.05)
  expect_lt(max(abs(rowMeans(state$own - own_mean))), 0.06)
})

test_that("the interweaving step can be switched off and its acceptance is recorded", {
  sim <- simulate_fixture(model = "counts", n = 40, S = 4, M = 1, useSpatField = FALSE, seed = 8, count_occupancy = TRUE)
  set.seed(21); on <- shared_fit(sim)
  set.seed(21); off <- shared_fit(sim, MCMCparams = c(FIXTURE_MCMC, list(count_interweave = FALSE)))
  expect_true(on$infos$count$interweave$enabled)
  expect_equal(dim(on$infos$count$interweave$acceptance), c(4L, FIXTURE_MCMC$nchain))
  expect_false(off$infos$count$interweave$enabled)
  expect_false(identical(on$results_output$jsdm_output$count_tau_output, off$results_output$jsdm_output$count_tau_output))
  expect_true(all(is.finite(off$results_output$jsdm_output$count_tau_output)))
  set.seed(21); spatial <- shared_fit(simulate_fixture(model = "counts", n = 40, S = 4, M = 1, seed = 8, count_occupancy = TRUE), spatial = TRUE)
  expect_true(all(is.finite(spatial$results_output$jsdm_output$count_tau_output)))
})
```

- [ ] **Step 3: Run and see them fail.**

- [ ] **Step 4: Implement the two functions.** The step proposes for all species at once, since species are independent given the shared quantities; it draws `stats::rnorm(S)` and then `stats::runif(S)`. The step size starts at 0.3 per species and adapts during burn-in towards an acceptance rate of 0.44, as `count_size_step()` adapts its step.

- [ ] **Step 5: Wire it into the chain,** at the marked place and before the occupancy draw. Build `own` from the current `B0`, `B`, `L` and `Bs`. Build `own_mean` and `own_sd` as `spatial_range_logweights()` lays out the same prior at lines 1231 and 1232 of `R/jsdmfun.R`: the means are `mu_b0` (read from `list_jSDMparams`, which holds 0 under the fixed prior), `M_B`, zeros and `M_Bs`, with `M_B` and `M_Bs` computed as at lines 1476 and 1477; the standard deviations are the intercept prior's, the per-covariate values from `coef_prior_sds()` as `update_jSDMcoef()` calls it, ones, and `sigma_bs`. After the step, write back `B0`, `L`, `count_tau`, `eta` and `psi`, and the residuals: `Bt` is `t(B)` minus the trait regression's mean, as line 1076 computes it, and `Bst` the same on the spatial side.

- [ ] **Step 6: Run the count tests and the unchanged check.** Expected: PASS, and six lines ending "identical".

- [ ] **Step 7: Commit**

```bash
git add R/count_moves.R R/chains.R R/runOccJSDM.R tests/testthat
git commit -m "Add the interweaving step for tau"
```

### Task 8: The intercept shift moves

**Files:**
- Modify: `R/count_moves.R`, `R/chains.R`, `R/runOccJSDM.R` (`infos$count$shift`)
- Test: `tests/testthat/test-count-moves.R`

**Interfaces:**
- Consumes: `b0_shift_logratio()`, `b0_shift_initial_sd()` and `b0_shift_target_acceptance` from `R/b0_shift.R`, unchanged; `count_occupancy_marginal()`.
- Produces: `count_shift_compensated_logratio(delta, eta, l1, l0, mu_b0, hyper, tau0, tau, tau0_sd)` and `count_shift_recompute_logratio(delta, eta, loglik, mu_b0, hyper)`, each one number: the log acceptance ratio of one proposed shift `delta`.
- Produces: `count_shift_compensated(B0, mu_b0, tau0, tau, eta, l1, l0, hyper, tau0_sd, sd, proposals, adapt, t)` returns a list of `B0`, `mu_b0`, `tau0`, `eta`, `accepted`, `sd` and `t`.
- Produces: `count_shift_recompute(B0, mu_b0, eta, loglik, hyper, sd, proposals, adapt, t)`, where `loglik` is a function of a predictor that returns `list(l1, l0)` at it; returns a list of `B0`, `mu_b0`, `eta`, `l1`, `accepted`, `sd` and `t`.
- Produces: `infos$count$shift`, a list of `mode` and, for each move that ran, its proposal standard deviation and its acceptance rates in burn-in and in the kept iterations, per chain.

```
compensated (option 3):  B0' = B0 + delta;  mu_b0' = mu_b0 + delta;  tau0' = tau0 - tau * delta;  eta' = eta + delta
  log ratio = b0_shift_logratio(delta, eta, l1, l0, mu_b0, hyper)$logratio
            + sum over species of [ log Normal(tau0' | 0, tau0_sd) - log Normal(tau0 | 0, tau0_sd) ]
recompute (option 1):    B0' = B0 + delta;  mu_b0' = mu_b0 + delta;  eta' = eta + delta;  tau0 unchanged
  log ratio = sum(marginal(eta', loglik(eta')$l1, l0)) - sum(marginal(eta, l1, l0))
            + log Normal(mu_b0' | hyper) - log Normal(mu_b0 | hyper)
```

Each move makes 5 proposals per iteration with `delta` drawn from a Normal with standard deviation `sd`, which starts at `b0_shift_initial_sd(S)` and adapts during burn-in as `b0_shift_step()` adapts its own. The priors of the intercepts do not appear because `B0 - mu_b0` does not change.

- [ ] **Step 1: Write the failing tests.**

```r
test_that("the compensated shift leaves the expected counts alone and matches the joint density", {
  case <- moves_case()
  hyper <- list(mu_b0_mean = 0, mu_b0_sd = 2)
  mu_b0 <- -0.5
  eta <- case$design %*% case$own
  ll <- case_loglik(case, eta)
  joint <- function(own, tau0, mu) shared_log_joint(case$y, case$site_index, case$effort, case$design, own, tau0, case$tau,
                                                    case$size, case$own_mean, case$own_sd, case$tau0_sd, case$tau_sd,
                                                    mu_b0 = mu, hyper = hyper)
  delta <- 0.37
  shifted <- case$own; shifted[1, ] <- shifted[1, ] + delta
  expected <- joint(shifted, case$tau0 - case$tau * delta, mu_b0 + delta) - joint(case$own, case$tau0, mu_b0)
  got <- occJSDM:::count_shift_compensated_logratio(delta, eta, ll$l1, ll$l0, mu_b0, hyper, case$tau0, case$tau, case$tau0_sd)
  expect_equal(got, expected)
  before <- occJSDM:::count_abundance_predictor(eta, case$tau0, case$tau)
  after <- occJSDM:::count_abundance_predictor(eta + delta, case$tau0 - case$tau * delta, case$tau)
  expect_equal(after, before)
})

test_that("the recomputing shift matches the joint density", {
  case <- moves_case()
  hyper <- list(mu_b0_mean = 0, mu_b0_sd = 2)
  mu_b0 <- -0.5
  eta <- case$design %*% case$own
  joint <- function(own, mu) shared_log_joint(case$y, case$site_index, case$effort, case$design, own, case$tau0, case$tau,
                                              case$size, case$own_mean, case$own_sd, case$tau0_sd, case$tau_sd,
                                              mu_b0 = mu, hyper = hyper)
  delta <- -0.21
  shifted <- case$own; shifted[1, ] <- shifted[1, ] + delta
  got <- occJSDM:::count_shift_recompute_logratio(delta, eta, function(e) case_loglik(case, e), mu_b0, hyper)
  expect_equal(got, joint(shifted, mu_b0 + delta) - joint(case$own, mu_b0))
})

test_that("the three shift settings run and are recorded", {
  sim <- simulate_fixture(model = "counts", n = 40, S = 4, M = 1, useSpatField = FALSE, seed = 8, count_occupancy = TRUE)
  fits <- lapply(c("none", "compensated", "both"), function(mode) {
    set.seed(21); shared_fit(sim, MCMCparams = c(FIXTURE_MCMC, list(count_shift = mode)))
  })
  for (fit in fits) expect_true(all(is.finite(fit$results_output$jsdm_output$mu_b0_output)))
  expect_identical(vapply(fits, function(f) f$infos$count$shift$mode, ""), c("none", "compensated", "both"))
  expect_null(fits[[1]]$infos$count$shift$compensated)
  expect_false(is.null(fits[[2]]$infos$count$shift$compensated$acceptance))
  expect_false(is.null(fits[[3]]$infos$count$shift$recompute$acceptance))
  expect_false(identical(fits[[1]]$results_output$jsdm_output$B0_output, fits[[2]]$results_output$jsdm_output$B0_output))
  expect_false(identical(fits[[2]]$results_output$jsdm_output$B0_output, fits[[3]]$results_output$jsdm_output$B0_output))
})
```

- [ ] **Step 2: Run and see them fail.**

- [ ] **Step 3: Implement** the two log-ratio functions and the two step functions around them.

- [ ] **Step 4: Wire them into the chain,** after the interweaving step and before the occupancy draw: the compensated move first, then the recomputing move, whose returned `l1` replaces the iteration's `l1` for the occupancy draw. `mu_b0` and `B0` are read from and written to `list_jSDMparams`.

- [ ] **Step 5: Run the count tests, `test-b0-shift.R` and the unchanged check.** Expected: PASS, and six lines ending "identical".

- [ ] **Step 6: Commit**

```bash
git add R/count_moves.R R/chains.R R/runOccJSDM.R tests/testthat/test-count-moves.R
git commit -m "Add the two intercept shift moves for count fits"
```

### Task 9: Recovery

**Files:**
- Create: `tests/testthat/test-count-occupancy-recovery.R`

- [ ] **Step 1: Write the test.** It is skipped on CRAN and builds its own data, so that the truth is gentle and known: 150 sites, 6 species, 3 samples per site, two standardised covariates, no latent factors (`listParams = list(n_factors = 0L)`), effort uniform on 0.5 to 2.

```r
test_that("a shared-predictor fit recovers occupancy, tau_0, tau and the share of occupied sites", {
  skip_on_cran()
  set.seed(41)
  n <- 150; S <- 6; M <- 3
  X <- scale(matrix(stats::rnorm(2 * n), n, 2))
  b0 <- c(-1, -0.5, 0, 0, 0.5, 1)
  B <- rbind(c(0.8, -0.8, 0.8, -0.8, 0.8, -0.8), c(-0.5, 0.5, 0.5, -0.5, 0.5, -0.5))
  eta <- matrix(b0, n, S, byrow = TRUE) + X %*% B
  tau0 <- rep(1, S); tau <- c(0.5, 0.8, 1.1, 0.5, 0.8, 1.1)
  site <- rep(seq_len(n), each = M)
  effort <- stats::runif(n * M, 0.5, 2)
  z <- matrix(stats::rbinom(n * S, 1, stats::plogis(eta)), n, S)
  mu <- effort * exp(sweep(sweep(eta, 2, tau, "*"), 2, tau0, "+"))[site, ]
  y <- matrix(stats::rnbinom(n * M * S, size = 2, mu = as.vector(mu)), n * M, S) * z[site, ]
  colnames(y) <- paste0("sp", 1:S)
  info <- data.frame(Site = site, days = effort, x1 = X[site, 1], x2 = X[site, 2])
  set.seed(42)
  fit <- suppressMessages(runOccJSDM(list(info = info, OTU = y), occCovariates = c("x1", "x2"),
    listParams = list(n_factors = 0L), countModel = list(occupancy = TRUE, offset = "days"),
    MCMCparams = list(nchain = 2, nburn = 1500, niter = 1500, nthin = 1)))
  jsdm <- fit$results_output$jsdm_output
  psi <- fit$results_output$psi_output
  expect_gt(stats::cor(as.vector(psi), as.vector(stats::plogis(eta))), 0.9)
  expect_lt(mean(abs(psi - stats::plogis(eta))), 0.08)
  expect_lt(abs(mean(fit$results_output$z_output) - mean(z)), 0.05)
  tau0_mean <- apply(jsdm$count_tau0_output, 1, mean)
  expect_lt(max(abs(tau0_mean - tau0)), 0.6)
  tau_q <- apply(jsdm$count_tau_output, 1, stats::quantile, c(0.025, 0.975))
  expect_gte(sum(tau >= tau_q[1, ] & tau <= tau_q[2, ]), 4)
})
```

- [ ] **Step 2: Run it.**

Run: `Rscript -e 'devtools::test(filter = "count-occupancy-recovery")'`
Expected: PASS. If an expectation fails, find out why before changing a threshold; a changed threshold is reported to Doug with the numbers.

- [ ] **Step 3: Commit**

```bash
git add tests/testthat/test-count-occupancy-recovery.R
git commit -m "Test recovery in the shared-predictor count model"
```

### Task 10: Post-fit functions

**Files:**
- Modify: `R/posterior-draws.R`, `R/diagnostics.R`, `R/count_model.R` (`returnZeroCheck()`, `returnSizeSummary()`), `R/output.R` (only where a function fails for this fit)
- Create: `tests/testthat/test-count-occupancy-output.R`

**Interfaces:**
- Produces: `"count_tau0"` and `"count_tau"` as parameters of `returnPosteriorDraws()`; `count_tau0` and `count_tau` blocks, one row per species, in `returnConvergenceDiagnostics()`; `returnZeroCheck()` and `returnSizeSummary()` accept any fit with `infos$count`.
- Produces: for a shared-predictor fit the six functions that stop for a plain count fit (`returnOccupancyRates()`, `plotOccupancyRates()`, `computePredictiveOccupancyProbs()`, `computeConditionalOccupancyProbs()`, `returnOccupancyGradient()`, `plotOccupancyGradient()`) return what they return for an occupancy fit, and `returnCovariateEffect()` is on the scale of the occupancy probability.

- [ ] **Step 1: Write the failing tests.** The file starts with the objects below, which Task 11 also uses.

```r
shared_sim <- simulate_fixture(model = "counts", n = 40, S = 4, M = 2, useSpatField = FALSE, seed = 8,
                               count_occupancy = TRUE)
set.seed(21)
shared_fit_obj <- shared_fit(shared_sim)
set.seed(21)
plain_fit_obj <- fit_fixture(shared_sim, spatial = FALSE, countModel = list(occupancy = FALSE, offset = "Effort"))
binary_fit_obj <- fit_fixture(simulate_fixture(model = "binary", seed = 2))
```

The expectations, with `fit` standing for `shared_fit_obj`:

- `returnPosteriorDraws(fit, "count_tau")` holds only positive values, `returnPosteriorDraws(fit, "count_tau0")` only finite ones, and both stop for a binary fit and for a plain count fit with an error that names the parameter;
- `returnConvergenceDiagnostics(fit)` has 4 rows with `param == "count_tau0"`, 4 with `param == "count_tau"` and 4 with `param == "log_size"`, and the mean of the first `count_tau` row equals `mean(count_tau_output[1, , ])`;
- `computePredictiveOccupancyProbs(fit)` and `computeConditionalOccupancyProbs(fit)` are 40 by 4 with every value in 0 to 1, and the second is exactly 1 wherever the site has a positive count of the species;
- `returnOccupancyRates(fit)` and `returnOccupancyGradient(fit, covName = "X_psi.EnvCov.1")` return without error, and the two plot functions return a ggplot;
- every numeric column of `returnCovariateEffect(fit, covName = "X_psi.EnvCov.1", idx_species = 1:2)` other than `x` lies in 0 to 1;
- `returnZeroCheck(fit)` has 4 rows with `p_more_zeros` in 0 to 1 and `observed` equal to `infos$count$observed_zeros`; `returnSizeSummary(fit)` has 4 rows;
- `plain_fit_obj` still stops in all six occupancy functions with "not defined for a count fit".

- [ ] **Step 2: Run and see them fail.**

- [ ] **Step 3: Implement,** following stage 2's `size` entries in `R/posterior-draws.R` and `R/diagnostics.R`. In `R/output.R` change only what a failing test points to: the six functions read `z_output` and `psi_output`, which this fit stores as an occupancy fit does.

- [ ] **Step 4: Run the tests.** Expected: PASS, and `test-count-output.R` still passes.

- [ ] **Step 5: Commit**

```bash
git add R tests/testthat/test-count-occupancy-output.R
git commit -m "Post-fit functions for the shared-predictor count model"
```

### Task 11: Predictions at new sites

**Files:**
- Modify: `src/jsdm.cpp` (`computeNewOutputs()` only), `R/output.R` (`predictNewSites()`), `tests/testthat/test-count-output.R` (its direct call gains `count = list()`)
- Test: `tests/testthat/test-count-occupancy-output.R`

**Interfaces:**
- Produces: `computeNewOutputs()` gains one trailing argument, `const Rcpp::List& count`, empty for every model but `"counts_occupancy"`. For that model it holds `tau0`, `tau` and `size` (species by draws, ordered as `B0_output` is), `quantity` and `effort`.
- Produces: `predictNewSites(..., quantity = NULL, effort = 1)`. For a shared-predictor fit `quantity` is one of "occupancy" (the default), `"count_present"`, "count" and "detection". For any other fit a `quantity` that is not `NULL` is an error.

Per draw, with `lp` the predictor at a new site, `psi = plogis(lp)` and `mu = exp(tau0 + tau * lp)`:

```
"occupancy"      psi
"count_present"  mu                                              per unit of effort
"count"          psi * mu                                        per unit of effort
"detection"      psi * (1 - (size / (size + effort * mu))^size)
```

- [ ] **Step 1: Write the failing tests.**

```r
test_that("the four prediction quantities are computed per draw", {
  X <- matrix(c(-1, 0.5), 2, 1)
  draws <- 3L; S <- 2L
  B0 <- matrix(c(0.2, -0.4), S, draws)
  B <- array(rep(c(0.8, -0.3), draws), c(1, S, draws))
  tau0 <- matrix(c(0.5, 1), S, draws); tau <- matrix(c(0.7, 1.2), S, draws); size <- matrix(c(2, 0.8), S, draws)
  lp <- cbind(B0[1, 1] + X * 0.8, B0[2, 1] + X * -0.3)
  psi <- stats::plogis(lp)
  mu <- exp(sweep(sweep(lp, 2, tau[, 1], "*"), 2, tau0[, 1], "+"))
  r <- matrix(size[, 1], 2, S, byrow = TRUE)
  expected <- list(occupancy = psi, count_present = mu, count = psi * mu,
                   detection = psi * (1 - (r / (r + 5 * mu))^r))
  for (quantity in names(expected)) {
    got <- computeNewOutputs(X = X, B0_output = B0, B_output = B, Ks_all = array(0, c(0, 0, 0)),
      Bs_output = array(0, c(0, 0, 0)), L_output = array(0, c(0, S, draws)), sigmah_output = rep(1, draws),
      idx_ls_output = rep(1, draws), conflevels = c(0.025, 0.5, 0.975), useEnvCov = TRUE, useSpatial = FALSE,
      useBiotic = FALSE, model = "counts_occupancy", verbose = FALSE,
      count = list(tau0 = tau0, tau = tau, size = size, quantity = quantity, effort = 5))
    expect_equal(got[2, , ], expected[[quantity]], ignore_attr = TRUE)   # identical draws: the median is the value
  }
})

test_that("predictNewSites() gives the shared-predictor quantities", {
  X_psi <- shared_sim$data_list$info[1:5, fixture_occ_covariates(), drop = FALSE]
  predict <- function(...) { set.seed(6); suppressMessages(predictNewSites(shared_fit_obj, X_psi = X_psi, verbose = FALSE, ...)) }
  occupancy <- predict()
  expect_identical(occupancy, predict(quantity = "occupancy"))
  expect_true(all(occupancy >= 0 & occupancy <= 1))
  expect_true(all(predict(quantity = "count_present") >= 0))
  expect_true(all(predict(quantity = "count") <= predict(quantity = "count_present")))
  short <- predict(quantity = "detection")
  long <- predict(quantity = "detection", effort = 10)
  expect_true(all(short >= 0 & long <= 1 & long >= short))
  expect_true(all(long <= occupancy + 1e-12))
  expect_error(predict(quantity = "abundance"), "quantity must be one of")
  expect_error(predict(quantity = "detection", effort = 0), "effort must be a finite positive number")
  expect_error(suppressMessages(predictNewSites(binary_fit_obj, X_psi = X_psi, quantity = "occupancy")),
               "quantity applies only to a shared-predictor count fit")
})
```

`shared_sim`, `shared_fit_obj` and `binary_fit_obj` are the objects at the top of the file, from Task 10.

- [ ] **Step 2: Run and see them fail.**

- [ ] **Step 3: Implement.** In C++ add the argument and one branch beside the existing three; nothing else in `src/jsdm.cpp` changes. Run `Rcpp::compileAttributes()`. In `predictNewSites()` read and check the two arguments, pass `count = list()` for every other fit, and document them; run `roxygen2::roxygenise()`.

- [ ] **Step 4: Run the tests and the unchanged check.** Expected: PASS, and six lines ending "identical".

- [ ] **Step 5: Commit**

```bash
git add src R man tests/testthat
git commit -m "Predict occupancy, counts and detection from a shared-predictor fit"
```

### Task 12: Site-level WAIC

**Files:**
- Modify: `src/site_waic.cpp`, `R/site-waic.R`, `tests/testthat/test-site-waic.R` (`waic_count_fit()` gains `occupancy`, `tau0` and `tau`)

**Interfaces:**
- Produces: `site_loglik_count_occupancy_cpp(eta, y, row_site, log_effort, size, tau0, tau, loadings, nodes, log_weights)`, with the arguments of `site_loglik_count_cpp()` and the two new vectors. For each site it returns the log of the sum over quadrature nodes of the node's weight times the product over species of `psi * prod(NB of the site's observed counts) + (1 - psi) * (no observed count is positive)`, with `psi` and the negative-binomial mean both taken at the node's predictor.
- Produces: `computeSiteWAIC()` uses it when `infos$count$occupancy` is `TRUE`. A spatial shared-predictor fit is refused as a spatial count fit is now.

- [ ] **Step 1: Write the failing tests** beside the two count tests near line 284 of `test-site-waic.R`, with the same three sample rows (sites 1, 1 and 2; efforts 1, 2 and 0.5), two species, counts that leave one site and species all zero, and one count missing:
  - with no factors, the site log-likelihoods equal the sum over species of `log(psi * prod(dnbinom(...)) + (1 - psi) * all_zero)` computed in R;
  - with one factor, they equal the same expression summed over the fit's quadrature nodes with their weights, computed in R as the existing count test does;
  - a real shared-predictor fit (`n = 30`, `S = 3`, `M = 2`, no spatial field) is scored with a finite result, and the spatial one stops with the message a spatial count fit gets.

- [ ] **Step 2: Run and see them fail.**

- [ ] **Step 3: Implement,** as a sibling of `site_loglik_count_cpp()`, on the log scale throughout. Run `Rcpp::compileAttributes()`.

- [ ] **Step 4: Run `test-site-waic.R`.** Expected: PASS.

- [ ] **Step 5: Commit**

```bash
git add src R tests/testthat/test-site-waic.R
git commit -m "Site-level WAIC for the shared-predictor count model"
```

### Task 12a: Zeros as absences, a second setting

**Added 13 December 2026 (Doug).** Alex proposed on 12 and 13 December 2026 that every zero be a confirmed absence, so that for a species with low counts the size no longer decides whether a zero is an absence or a zero of the count process. Doug chose to build it as a second setting beside the default and to let Task 14 compare the two. With one sample per site the setting is exactly Alex's proposal. With replicate samples a zero at a site where another sample counted the species cannot be an absence, so the setting applies at the site: a site and species is absent when every observed count there is zero, and present otherwise, and the counts of a present site follow the negative binomial conditioned on at least one being positive.

**Files:**
- Modify: `R/count_model.R` (`read_count_model()` reads `zeros`), `R/count_occupancy.R` (`count_occupancy_loglik()` gains `zeros`; one new function), `R/count_pieces.R` (`count_size_step()` gains `site_index = NULL`), `R/jsdmfun.R` and `R/chains.R` (the branch of Task 6), `R/simulateData.R`, `src/site_waic.cpp` and `R/site-waic.R`, `R/output.R` (`predictNewSites()`), `R/runOccJSDM.R` (`infos$count$zeros`)
- Test: `tests/testthat/test-count-occupancy-pieces.R`, `tests/testthat/test-count-occupancy.R`, `tests/testthat/test-site-waic.R`, `tests/testthat/test-count-occupancy-output.R`

**Interfaces:**
- Produces: `countModel$zeros`, "mixed" (the default: a zero at an occupied site can come from the count process) or "absence" (Alex's setting). Only with `occupancy = TRUE`. Stored as `infos$count$zeros` and `list_data$count$zeros`.
- Produces: `count_occupancy_loglik(y, log_mean, size, site_index, n, zeros = "mixed")`. Under "absence", with `P0` the probability under the negative binomial that every observed count of the site is zero, `l1` is the sum of the log probabilities of the counts minus `log(1 - P0)` where a count is positive, and `-Inf` where every observed count is zero; `l0` is as before. A site with no observed count keeps `l1 = 0` and `l0 = 0` under both settings.
- Produces: `count_truncation_draw(log_p0)`: one draw per present cell of `m`, the number of all-zero copies of the site, from the geometric distribution with probability `P0^m * (1 - P0)` for `m` = 0, 1, 2, and so on. `log_p0` is `n` by `S`; cells with no positive count give `m = 0`.
- Produces: `count_occupancy_working_response(..., zeros = "mixed")`. Under "absence" each present cell's count term adds `m` all-zero copies of its sample rows, so each sample row gains a Polya-Gamma weight from `PG(m * size, phi)` and a term `-m * size / 2` in `S1`.
- Produces: `count_size_step(..., site_index = NULL)`. With `site_index` given, each species' log-likelihood subtracts `log(1 - P0)` for every site with a positive count. With `NULL`, nothing changes, so stage 2's fits stay identical draw for draw.
- Produces: `simulateOccJSDMData()` with `list_jsdmParams$count_zeros = "absence"` redraws the counts of an occupied site until at least one is positive, so that every occupied site is counted. `true_params` gains `count_zeros_true`.
- Produces: `site_loglik_count_occupancy_cpp(..., absence)`, with a trailing logical that adds the truncation term at the node's predictor.
- Produces: under "absence", `predictNewSites()` offers "occupancy", read as the probability that the species is counted at least once at a site sampled as the data were, and "count", `psi * mu_e / (1 - (size / (size + mu_e))^size)` with `mu_e = effort * mu`. "count_present" is the second factor alone. "detection" is refused, because under this setting a present species is counted by definition.

How the setting fits the rest of the sampler: with `l1 = -Inf` at the all-zero sites, the marginal of Task 4 becomes `log(1 - psi)` there and `log(psi) + l1` at the counted sites, which is the hurdle likelihood; the occupancy draw of Task 4 gives `z = 0` and `z = 1` there, and the interweaving and shift moves of Tasks 7 and 8 use the marginal unchanged. Only the working response and the size step need the new terms. The geometric augmentation keeps the Polya-Gamma form: the joint density of the counts and `m` is the untruncated density times `P0^m`, whose sum over `m` is the truncated density, and given `m` the copies are untruncated zeros.

- [ ] **Step 1: Write the failing tests.**

```r
test_that("zeros as absences: the site log-likelihoods are the hurdle's", {
  a <- occJSDM:::count_abundance_predictor(eta, tau0, tau)
  log_mean <- occJSDM:::count_log_mean(a, site_index, log_effort)
  mixed <- occJSDM:::count_occupancy_loglik(y, log_mean, size, site_index, 3L)
  got <- occJSDM:::count_occupancy_loglik(y, log_mean, size, site_index, 3L, zeros = "absence")
  p0 <- matrix(stats::dnbinom(0, size = rep(size, each = 6), mu = as.vector(exp(log_mean)), log = TRUE), 6, 2)
  p0[is.na(y)] <- 0
  log_p0 <- unname(rowsum(p0, site_index))
  positive <- mixed$l0 == -Inf
  observed <- unname(rowsum(1 * !is.na(y), site_index)) > 0
  expect_equal(got$l1[positive], mixed$l1[positive] - log(-expm1(log_p0[positive])))
  expect_true(all(got$l1[!positive & observed] == -Inf))
  expect_identical(got$l1[!observed], 0)
  expect_identical(got$l0, mixed$l0)
  marginal <- occJSDM:::count_occupancy_marginal(eta, got$l1, got$l0)
  psi <- stats::plogis(eta)
  expect_equal(marginal[positive], log(psi[positive]) + got$l1[positive])
  expect_equal(marginal[!positive & observed], log(1 - psi[!positive & observed]))
  expect_error(occJSDM:::count_occupancy_loglik(y, log_mean, size, site_index, 3L, zeros = "all"), "zeros must be")
})

test_that("the number of all-zero copies is geometric", {
  set.seed(6)
  log_p0 <- matrix(log(c(0.2, 0.9, 0.995)), 20000, 3, byrow = TRUE)
  m <- occJSDM:::count_truncation_draw(log_p0)
  p0 <- exp(log_p0[1, ])
  expect_lt(max(abs(colMeans(m) / (p0 / (1 - p0)) - 1)), 0.04)
  expect_true(all(m >= 0 & m == round(m)))
})

test_that("the augmented Gibbs draws of tau_0 match the truncated posterior", {
  # one species, tau and size fixed, 25 present sites with one sample each: the posterior of tau_0
  # under the zero-truncated likelihood, on a grid, against 20,000 augmented Gibbs iterations
  set.seed(31)
  n <- 25
  e <- stats::rnorm(n)
  yy <- matrix(pmax(1, stats::rnbinom(n, size = 1.2, mu = 1)), n, 1)
  grid <- seq(-4, 3, by = 0.002)
  logpost <- vapply(grid, function(t0) {
    mu <- exp(t0 + 0.8 * e)
    sum(stats::dnbinom(yy, size = 1.2, mu = mu, log = TRUE) - log(1 - stats::dnbinom(0, size = 1.2, mu = mu))) +
      stats::dnorm(t0, 0, 2, log = TRUE)
  }, 0)
  w <- exp(logpost - max(logpost)); w <- w / sum(w)
  draws <- occJSDM:::count_truncation_gibbs_check(yy, e, tau = 0.8, size = 1.2, tau0_sd = 2, iter = 20000L)
  expect_lt(abs(mean(draws) - sum(w * grid)), 0.02)
  expect_lt(abs(stats::sd(draws) - sqrt(sum(w * grid^2) - sum(w * grid)^2)), 0.02)
})
```

`count_truncation_gibbs_check()` is an internal helper in `R/count_occupancy.R`, kept for this test: it cycles `count_truncation_draw()`, `count_occupancy_working_response()` with every cell present, and the `tau_0` half of `count_tau_draw()` with `tau` held fixed, and returns the draws of `tau_0`.

The other expectations, written in the same files:
- `read_count_model()` returns `zeros = "mixed"` by default and "absence" when asked; it stops for any other value with an error that starts `zeros must be`, and for `zeros` with `occupancy = FALSE` with `zeros requires occupancy = TRUE`.
- Under "absence", the Gaussian form in `eta` of `count_occupancy_working_response()` equals the sum of the augmented terms, the original rows and `m` all-zero copies of each present site, up to a constant, as the test of Task 4 checks for "mixed".
- `count_size_step()` with `site_index` matches a Metropolis ratio computed directly from `stats::dnbinom()` with the truncation term; without it, the result is identical to stage 2's.
- The simulator with `count_zeros = "absence"` gives a positive count at every occupied site, and leaves every existing simulation unchanged.
- A fit with `countModel = list(occupancy = TRUE, zeros = "absence", offset = "Effort")` runs with finite draws of every parameter, with and without a spatial field and with missing counts; its stored `z_output` is 1 exactly where the site has a positive count and 0 where every observed count is zero; it reproduces from its seed; and the default fit is unchanged.
- `site_loglik_count_occupancy_cpp()` with `absence = TRUE` equals the hurdle expression computed in R, with no factors and with one.
- `predictNewSites()` on an "absence" fit gives "occupancy", "count_present" and "count" as above, and refuses "detection" with "detection is not defined when zeros are absences".

- [ ] **Step 2: Run and see them fail.**

- [ ] **Step 3: Implement.** `P0` is computed on the log scale and `log(1 - P0)` as `log(-expm1(log_p0))`. The geometric draw is `floor(log(u) / log_p0)` from one call of `stats::runif()`, which is exact and stays finite when `P0` is close to 1. The copies' weights are one `samplePGcount_cpp()` call over the sample rows of present cells with shape `m * size`, with the rows whose `m` is 0 given a weight of 0. The draw of `m` comes after the occupancy draw and before the working response.

- [ ] **Step 4: Document** `zeros` in `?countModel`: what each setting assumes; that under "absence" the occupancy probability is the probability of counting the species at least once, so it depends on effort and missed species are not estimated, and effort that varies between sites belongs among the occupancy covariates; that the default is "mixed" until Task 14 has compared them. Run `roxygen2::roxygenise()` and `Rcpp::compileAttributes()`.

- [ ] **Step 5: Run the count tests, `test-site-waic.R` and the unchanged check.** Expected: PASS, and six lines ending "identical".

- [ ] **Step 6: Commit**

```bash
git add R src man tests/testthat
git commit -m "Add zeros as absences as a setting of the shared-predictor count model"
```

### Task 13: Help pages

**Files:**
- Modify: the roxygen of `?countModel` in `R/count_model.R`, and of `runOccJSDM()` (`listPriors`, `MCMCparams`, the returned value) in `R/runOccJSDM.R`

- [ ] **Step 1: Write the text.** `?countModel` gains: what `occupancy = TRUE` fits, in the words of *The model*; that occupancy and abundance are assumed to rise together; that by default a count at an occupied site can be zero and the count part is not truncated, with `zeros = "absence"` as the alternative (its text is written in Task 12a); that with one sample per site the split of zeros between absence and the count distribution rests on the shape of the count distribution, and replicate samples are what separates them; the two prior entries and the two `MCMCparams` entries with their defaults; the new stored output; the four quantities of `predictNewSites()`; and that the grouped coefficient prior is not available with a count model yet. Remove the sentence saying `occupancy = TRUE` is not available.

- [ ] **Step 2: Build the pages and read them.**

Run: `Rscript -e 'roxygen2::roxygenise()'`, then `Rscript -e 'devtools::load_all(quiet = TRUE); help("countModel")'`
Expected: no roxygen warning; the page reads correctly.

- [ ] **Step 3: Commit**

```bash
git add R man
git commit -m "Document the shared-predictor count model"
```

### Task 14: The stage 3 measurements

**Files:**
- Create: `dev/count-model/stage3-checks.R`
- Create: `dev/count-model/stage3-report.md`

**Interfaces:**
- Produces: `Rscript dev/count-model/stage3-checks.R fit <arm> <dir>` fits one arm and saves its summary as `<dir>/<arm>.rds`; `... report <dir>` prints every block from the saved summaries. `<dir>` is outside the repository. `STAGE3_CHECKS_SMOKE=1` shrinks sites, species and iterations so that an arm takes under a minute.

**The data,** built in the script from one seed (20261205) as `stage2-checks.R` builds its own, so that the truth is gentle:
- 250 sites, 40 species, 5 samples per site, effort uniform on 0.5 to 2 per sample; two standardised covariates; two latent factors; no spatial field.
- Occupancy intercepts Normal with mean -1 and standard deviation 1.5; coefficients Normal with mean 0 and standard deviation 0.7; each species' factor term scaled to a standard deviation across sites drawn uniformly from 0.5 to 1.
- `tau_0` Normal with mean 1 and standard deviation 0.75; `tau` uniform on 0.3 to 1.2; sizes alternating 0.8 and 3.
- The 1-sample data are each site's first sample and the 3-sample data its first three, so the three datasets are nested.
- **Dataset B, where every present species is counted** (for the comparison of Task 12a): the same truth, with the counts of each occupied site redrawn until at least one of the site's kept samples is positive. It is built separately for 1 and 3 samples per site, from its own seed (20261213), so the two are not nested.
- Rarity bands by a species' number of sites with a positive count in the 1-sample data: under 10, 10 to 49, 50 to 149, 150 and over. If a band has fewer than 4 species at the full settings, change only the mean of the intercepts, in steps of 0.5, before any full fit, and record the change in the report.

**The arms,** each with `MCMCparams = list(nchain = 2, nburn = 3000, niter = 1000, nthin = 3, ncores = 1)` (3,000 burn-in and 3,000 further iterations per chain, every third kept, so that the stored occupancy draws stay small), `n_factors = 2`, `offset` set and `summarisedLatentPresences = FALSE`:
- `m1`, `m3`, `m5`: the defaults at 1, 3 and 5 samples per site.
- `m1_no_interweave`, `m3_no_interweave`, `m5_no_interweave`: `count_interweave = FALSE`.
- `m1_shift_none`, `m1_shift_both`: the other two shift settings at 1 sample per site.
- `m1_plain`: the plain count JSDM on the 1-sample data, for cost only.
- `m1_absence`, `m3_absence`, `m5_absence`: `zeros = "absence"` on the same data.
- `b1`, `b3`, `b1_absence`, `b3_absence`: both settings on dataset B at 1 and 3 samples per site.

**Reading rules, fixed before the run** (Doug, 5 December 2026, with the measures). The report says "fails" for:
- a block (intercepts, coefficients, `tau_0`, `tau`, log size, or the number of occupied sites per species) whose 95% interval coverage over all 40 species is below 0.85 in an arm;
- an arm in which the mean over all cells of the posterior mean occupancy probability minus the truth is beyond 0.05 in absolute value;
- an arm in which `mu_b0`, or more than 2 of the 40 values of `tau`, has an R-hat above 1.1.

Everything else is reported without a verdict. The R-hat is the one `returnConvergenceDiagnostics()` gives on the branch at the time (the classic statistic, or the rank-normalised one if that pull request has merged); the report says which.

- [ ] **Step 1: Write the script.** `fit` mode prints the date, the R and BLAS versions, the power state and the other R processes as `stage2-checks.R` does, rebuilds the data, fits the arm with seed 20261205 plus the arm's position in the list above, and saves a summary: the truth, the draws of the intercepts, the coefficients, `count_tau0`, `count_tau`, the size and `mu_b0`; the posterior mean of `psi` and of `z`; the draws of each species' number of occupied sites; `returnConvergenceDiagnostics()`, `returnSizeSummary()` and `returnZeroCheck()`; `infos$count`; and the elapsed seconds. `report` mode prints, for each of `m1`, `m3` and `m5` unless noted:
  - **Recovery and coverage by rarity band:** mean error, RMSE, 95% coverage and median interval width of the intercepts, the coefficients, `tau_0`, `tau` and the log size.
  - **Occupancy:** the mean error and mean absolute error of the occupancy probability over cells; the error and 95% coverage of each species' number of occupied sites, by band.
  - **The all-zero cells:** in five bins of the posterior probability of presence (0 to 0.1, 0.1 to 0.25, 0.25 to 0.5, 0.5 to 0.75, 0.75 to 1), the number of cells, the mean probability and the share truly occupied.
  - **How far the data move `tau`:** the width of its 95% interval as a share of the prior's, by band, and the same for `tau_0`.
  - **Sizes set by the prior:** the number of species flagged by `returnSizeSummary()`.
  - **Missed species per plot:** the model's expected number (the sum of the posterior mean of `z` over the species with no positive count at the plot), the true number, and the bias-corrected Chao1 estimate `f1 * (f1 - 1) / (2 * (f2 + 1))` from the plot's pooled counts, with `f1` and `f2` the numbers of species counted once and twice. For the model and for Chao1: the mean error, the RMSE and the correlation with the truth over plots.
  - **The interweaving step:** for each number of samples, with and without it, the minimum and median effective sample size and the largest R-hat of `tau`, of the intercepts and of the coefficients; the step's acceptance rates.
  - **The shift moves (1 sample per site):** for "none", "compensated" and "both", the effective sample size and R-hat of `mu_b0`, the acceptance rate of each move, and the posterior mean and interval of `mu_b0`.
  - **The zero check:** the number of species with `p_more_zeros` below 0.025 or above 0.975.
  - **Zeros as absences:** for each pair of settings (`m1` and `m1_absence`, and so on, and the four `b` arms), against the true occupancy: the mean error and coverage of the occupancy probability and of each species' number of occupied sites, by band; against the truth's probability of counting the species at least once at the data's effort, which is what "absence" estimates: the same two measures; the interval widths; the effective sample size and R-hat of the intercepts and of `tau`; and the expected number of missed species per plot. Also, in the 3- and 5-sample data of both datasets, the share of site and species pairs with a positive count that also have a zero sample, which a user can compute on real data to judge which setting suits it.
  - **Cost:** seconds per 1,000 iterations of every arm.
  - **Verdicts:** each reading rule, by arm.

- [ ] **Step 2: Run the smoke settings in the foreground,** one arm and then `report`, and fix the script until every block prints.

- [ ] **Step 3: Run the sixteen arms detached, at most five at a time, and do not edit the script while they run.** First check what else is fitting on the laptop (`ps -Ao etime,%cpu,command | grep -E '[R]script|exec/R'`) and lower the 5 below by that number. Prefer AC power with Low Power Mode off; the log records what it was.

```bash
OUT=~/occJSDM-stage3-checks; mkdir -p "$OUT"
printf '%s\n' m1 m3 m5 m1_no_interweave m3_no_interweave m5_no_interweave m1_shift_none m1_shift_both m1_plain \
  m1_absence m3_absence m5_absence b1 b3 b1_absence b3_absence |
  nohup xargs -P 5 -I{} sh -c 'Rscript dev/count-model/stage3-checks.R fit {} "$0" > "$0"/{}.log 2>&1' "$OUT" > "$OUT"/launcher.log 2>&1 &
```

Expected: sixteen `.rds` files and sixteen logs that end with the elapsed seconds. Check that the files are there, not only that the processes exited.

- [ ] **Step 4: Print the report blocks.**

```bash
Rscript dev/count-model/stage3-checks.R report ~/occJSDM-stage3-checks > ~/occJSDM-stage3-checks/report.log 2>&1
```

- [ ] **Step 5: Write `dev/count-model/stage3-report.md`** from the logs, as bullets with no tables, in the order of `stage2-report.md`: a summary; the setup, with the power state and what else was running; each block's numbers; the verdicts, with "fails" where a rule fails; what the run does not show (one dataset from one seed, no spatial field, two true sizes, the truth's occupancy and abundance rising together as the model assumes). Then three plain answers: whether the scale of the predictor is identified at one sample per site with the interweaving step (question 18); which shift setting should be the default (question 19); how much occupancy indeterminacy there is at 1, 3 and 5 samples per site; and which setting of `zeros` should be the default, with the reason, for Doug and Alex to decide.

- [ ] **Step 6: Set the default of `count_shift`** in `read_count_moves()` from the comparison, if it is not "compensated", and update its test and help text. The default of `zeros` changes only when Doug and Alex have read the report and chosen.

- [ ] **Step 7: Commit**

```bash
git add -f dev/count-model/stage3-checks.R dev/count-model/stage3-report.md
git add R tests man
git commit -m "Measure the shared-predictor count model at 1, 3 and 5 samples per site"
```

### Task 15: A community prior on the log size

**Built (Doug, 12 December 2026).** It answers the question open since pull request 51: whether rare species do better when their sizes are drawn towards the community's than under the fixed half-normal prior. It also measures Alex's point of 12 December 2026 on pull request 54, how far the occupancy of rare species moves with the prior on the size.

**Files:**
- Modify: `R/count_pieces.R` (`count_size_step()` gains `prior = NULL`), `R/count_model.R` (`read_size_prior()`), `R/chains.R`, `R/runOccJSDM.R`, `dev/count-model/stage3-checks.R`, `dev/count-model/stage3-report.md`
- Test: `tests/testthat/test-count-pieces.R`, `tests/testthat/test-count-occupancy.R`

**Interfaces:**
- Produces: `listPriors$size_prior`, "fixed" (the default: stage 2's half-normal) or "community". Under "community" each species' log size is Normal with mean `m` and standard deviation `s`; `m` has a Normal prior with mean 2 and standard deviation 2, and `s^2` an inverse-gamma prior with shape 2 and scale 1. Both are drawn from their conjugate conditionals after the size step and stored as `size_mean_output` and `size_sd_output`.
- Produces: `count_size_step(..., prior = NULL)`; with `prior = list(mean = , sd = )` the log prior of a log size is that Normal's log density, in place of `count_size_logprior()`.
- Produces: `returnSizeSummary()` and the end-of-fit message stop or stay silent under the community prior, because the flag compares each size with a fixed prior.

- [ ] **Step 1: Write the failing tests:** `read_size_prior()` reads the new entry and refuses it without `countModel`; `count_size_step()` with a `prior` matches a direct Metropolis ratio as the stage 1 test of the half-normal does; the conjugate draws of `m` and `s^2` match their closed forms in mean and variance over 20,000 draws; a fit with `size_prior = "community"` stores the two new outputs with finite values; a fit with the default is identical to the same fit before this task.

- [ ] **Step 2: Run and see them fail.**

- [ ] **Step 3: Implement.** The conjugate draws: `m` from a Normal with precision `S / s^2 + 1 / 4` and mean `(sum(log size) / s^2 + 2 / 4)` divided by that precision; `s^2` from an inverse gamma with shape `2 + S / 2` and scale `1 + sum((log size - m)^2) / 2`.

- [ ] **Step 4: Run the count tests and the unchanged check.** Expected: PASS, and six lines ending "identical".

- [ ] **Step 5: Add three arms** to `stage3-checks.R` (`m1_size_community`, `m3_size_community`, `m5_size_community`) and one report block: for each number of samples, under both priors, the log-size error and coverage by mean-count band (stage 2's bands: under 0.1, 0.1 to 0.5, 0.5 to 1.5, 1.5 and over), and the error and coverage of the number of occupied sites for species in the two rarest bands. Run the three arms as in Task 14 and add a section to the report that says which prior serves rare species better, or that the run cannot tell.

- [ ] **Step 6: Commit**

```bash
git add R tests man
git add -f dev/count-model/stage3-checks.R dev/count-model/stage3-report.md
git commit -m "Compare a community prior on the log size with the fixed prior"
```

### Task 16: Confirm nothing else changed

**Files:** none modified.

- [ ] **Step 1: The unchanged check, one last time.**

Run: `Rscript dev/count-model/stage3-unchanged.R check /tmp/occjsdm-stage3-reference`
Expected: six lines ending "identical", exit status 0.

- [ ] **Step 2: The whole suite.**

Run: `Rscript -e 'devtools::test()' 2>&1 | tail -n 8`, and `test-parallel-chains.R` in the foreground.
Expected: the baseline's fail and skip counts from Task 1, and its pass count plus the new expectations.

- [ ] **Step 3: The untouched code.**

Run: `git diff "$BASE" --stat -- R/b0_shift.R` and `git diff "$BASE" -- src/jsdm.cpp | grep -c '^-[^-]'`, where `BASE` is the commit this branch was cut from.
Expected: no change to `R/b0_shift.R`; in `src/jsdm.cpp` only lines of `computeNewOutputs()` removed or changed, and none in `sample_BBsL_cpp()`, `sample_U_cpp()` or `samplepg_fast()`.

- [ ] **Step 4: Hand over to Doug.** Report the suite counts against the baseline, the report's verdicts, and every item under *Decisions made in this plan* that is still marked for Alex or Doug. Do not push. The pull request is opened only when Doug says so; its title starts "Count model:", and its description opens with a line saying Claude wrote it and writes out every question still open in full.
