# A community mean for covariate effects under the default prior: Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Add an option, off by default, that gives the default prior a constant in the regression of each covariate's species effects, add a simulator setting that fixes a covariate's true community-average effect, and run the two-stage test that says whether the option works in occupancy and two-stage fits.

**Architecture:** The option is one more column of ones in `Tr_b`, the trait matrix of the covariate side, which the grouped prior already has. `read_coef_prior()` reads the setting `b_mean`, one predicate says whether a prior has the constant, and two output functions use that predicate in place of "is this a grouped fit". The simulator shifts the measured rows of the true `B` after they are drawn, with no extra random draw. The study is a driver of its own that reuses the harness's truth, simulate and fit functions, saves one file per fit, and a summariser whose pass rule is a small file of pure functions with its own check script.

**Tech Stack:** Base R, roxygen2, testthat edition 3, coda (already a dependency), the `parallel` package for the driver.

**Spec:** `dev/superpowers/specs/2026-12-04-b-community-mean-test-design.md`. Read it first, in particular "The option", "The test", "The pass rule" and "The verdict". This plan does not repeat the rule's reasoning.

## Global Constraints

- Do not start Task 1 until Doug has said to build. His approval of the spec covered writing this plan only.
- Branch `claude/b-community-mean`, worktree `~/src/occJSDM/.worktrees/b-community-mean`, cut from `main` at `6573422`. Every command runs from the worktree. Do not touch any other branch or worktree.
- A fit with the option off must draw exactly what it draws on `main` at `6573422`, number for number, and its saved record must have the same shape: `infos$coef_prior` gains `b_mean` only when the option is on.
- No change to the grouped prior, no new sampler step, no change to any default.
- No pass rule, threshold or reading in the spec may change after the first study fit has started. No study fit may start before `PREDICTIONS.md` is committed. The timing run is not a study fit.
- Study fits: 4 chains of 5,000 burn-in and 5,000 kept sweeps, 2 latent traits and 2 site factors, 50 replicates, one thread per fit.
- At most 5 fitting workers on the laptop in total, counting test runs and any other session's runs. Check with `ps` before every launch.
- Long runs are detached with `nohup` and kept awake with `caffeinate`. Check `pmset -g` first and write the power source and Low Power Mode into the run log. Never edit an R script, or `tests/testthat/helper-simstudy.R`, while `Rscript` jobs started from it are running.
- Doug is told before each launch (timing run, stage 1, stage 2), and sees the pull request's title and body before it is opened.
- Never `devtools::load_all()` and never `R CMD build` in a checkout. R is 4.6.1. Install and test with the loop below.
- Existing tests are not weakened. One edit to an existing test file is planned: a test appended to `test-single-species.R` (Task 1). Any other edit to an existing test is a ruling to record.
- Fit output never goes into the worktree. It goes to `RES`, the main checkout's git-ignored results folder, so that removing the worktree cannot delete it.
- Every fit is on data from `simulateOccJSDMData()`. No dataset content anywhere.
- Markdown (`NEWS.md`, this plan, the spec, `PREDICTIONS.md`, `RECORD.md`): one paragraph per line, no pipe tables, no em-dashes, and in prose outside code write `-\>`, `\~`, `\<`, `\>`, `\|`. Re-read a markdown file before and after editing it.
- Help text is plain language. In the record and report a failed part is called "fails".
- Commit messages end with `Co-Authored-By: Claude Fable 5.2 <noreply@anthropic.com>`. The pull request body ends with `🤖 Generated with [Claude Code](https://claude.com/claude-code)`.

The loop, referred to below as "install", "document" and "test FILTER". `SP` is a scratch directory outside the repository and is exported. `RES` is `/Users/douglasyu/src/occJSDM/dev/simstudy/results/b-community-mean-20261204`.

```bash
# install
mkdir -p $SP/build $SP/lib
git ls-files -co --exclude-standard -z | rsync -a --from0 --files-from=- ./ $SP/build/
R_PROFILE_USER=/dev/null R CMD INSTALL --no-docs --library=$SP/lib $SP/build > $SP/install.log 2>&1 || tail -30 $SP/install.log

# document (after install; then install again so the new help is in the library)
R_PROFILE_USER=/dev/null R_LIBS=$SP/lib Rscript -e 'roxygen2::roxygenise(".", load_code = roxygen2::load_installed)'

# test FILTER
(cd tests && R_PROFILE_USER=/dev/null R_LIBS=$SP/lib NOT_CRAN=true Rscript -e 'testthat::test_dir("testthat", package = "occJSDM", load_package = "installed", filter = "FILTER", stop_on_failure = TRUE)')
```

The baseline library, built once and used by Tasks 4 and 5:

```bash
mkdir -p $SP/base-build $SP/lib-base
git archive 6573422 | tar -x -C $SP/base-build
R_PROFILE_USER=/dev/null R CMD INSTALL --no-docs --library=$SP/lib-base $SP/base-build > $SP/install-base.log 2>&1 || tail -30 $SP/install-base.log
```

Before Task 1, commit the spec and this plan:

```bash
git add dev/superpowers/specs/2026-12-04-b-community-mean-test-design.md dev/superpowers/plans/2026-12-04-b-community-mean.md
git commit -m "Add the design and plan for a community mean under the default prior"
```

## Review Focus

Inputs and conditions the spec implies that are most likely to bite. Each has a test in the task named.

- **One species with the option on, through `runOccJSDM()`.** Expected: a plain error naming the setting, before any sampling. Task 1.
- **The option on with no traits.** The trait effects then hold only the constant's row. Expected: `returnTraitsCoeff()` says "No Traits Present" as for any fit with no traits, and `returnCommunityResponse()` works. Task 2.
- **A simulator `b_mean` of the wrong length, or beside an embedding block.** Expected: an error that names the number wanted, and embedding rows left exactly as drawn. Task 3.
- **A study fit that ends in an error.** Expected: a record is still saved, it counts as not passing in both counts, and more than 2 such replicates make the model type "not valid as run". Task 6.
- **A run that is killed and started again.** Expected: finished fits are skipped, and a half-written file is never read as a finished fit. Task 6.

------------------------------------------------------------------------

### Task 1: The setting, and the constant in the fit

**Files:**

- Modify: `R/coef-prior.R` (`read_coef_prior()`, and a new `coef_prior_has_constant()` beside `coef_prior_groups()`)
- Modify: `R/runOccJSDM.R:1119-1127` (the comment and the line that builds `Tr_b`)
- Create: `tests/testthat/test-b-community-mean.R`
- Modify: `tests/testthat/test-single-species.R` (one test appended)

**Interfaces:**

- Produces: `read_coef_prior(priors, params, S, gt, columns)` returns `list(type = "fixed")` when the option is off, exactly as today, and `list(type = "fixed", b_mean = "community")` when it is on. A grouped prior's list is unchanged in every case.
- Produces: `coef_prior_has_constant(coef_prior)`, `TRUE` for a grouped prior and for a fixed prior with `b_mean` equal to `"community"`, `FALSE` otherwise, including for `NULL`.

- [ ] **Step 1: Write the failing tests** in the new file. The helpers at its top are used by Tasks 2 and 3 as well.

```r
bm_cols <- function() data.frame(column = c("m1", "m2"), variable = c("m1", "m2"),
                                 kind = "numeric")
bm_rcp <- function(priors = list(), params = list(), S = 10L, gt = 2L)
  occJSDM:::read_coef_prior(priors, params, S, gt, bm_cols())
bm_fit <- function(sim, priors = list(), spatial = FALSE, traits = TRUE,
                   mcmc = FIXTURE_MCMC) {
  dat <- sim$data_list
  if (!traits) dat$traits <- NULL
  listParams <- list(n_factors = 2L)
  spat <- NULL
  if (spatial) {
    spat <- fixture_spat_covariates(); listParams$n_supportpoints <- FIXTURE_KNOTS
  }
  suppressMessages(suppressWarnings(runOccJSDM(
    dat, listParams = listParams, listPriors = priors,
    occCovariates = fixture_occ_covariates(), spatCovariates = spat,
    MCMCparams = mcmc)))
}
bm_on <- list(b_mean = "community")

test_that("b_mean is read, checked, and recorded only when it is on", {
  expect_identical(bm_rcp(), list(type = "fixed"))
  expect_identical(bm_rcp(list(b_mean = "zero")), list(type = "fixed"))
  expect_identical(bm_rcp(bm_on), list(type = "fixed", b_mean = "community"))
  for (bad in list("Community", NA_character_, c("zero", "community"), 1, TRUE))
    expect_error(bm_rcp(list(b_mean = bad)), "b_mean must be 'zero' or 'community'")
  expect_error(bm_rcp(bm_on, S = 1L), "b_mean = 'community' needs more than one species")
  expect_identical(bm_rcp(list(b_mean = "zero"), S = 1L), list(type = "fixed"))
  g <- list(b_prior = "grouped")
  expect_identical(bm_rcp(c(g, bm_on)), bm_rcp(g))
  expect_error(bm_rcp(c(g, b_mean = "zero")),
               "b_mean = 'zero' cannot be used with the grouped prior")
  expect_false(occJSDM:::coef_prior_has_constant(bm_rcp()))
  expect_false(occJSDM:::coef_prior_has_constant(NULL))
  expect_true(occJSDM:::coef_prior_has_constant(bm_rcp(bm_on)))
  expect_true(occJSDM:::coef_prior_has_constant(bm_rcp(g)))
})

test_that("the option adds one leading row to the trait effects and nothing to the spatial side", {
  for (model in c("binary", "continuous", "occupancy", "two_stage")) {
    spatial <- model %in% c("binary", "two_stage")
    sim <- simulate_fixture(model = model, useSpatField = spatial, seed = 300L)
    g <- ncol(sim$data_list$traits)
    off <- bm_fit(sim, spatial = spatial)
    on <- bm_fit(sim, bm_on, spatial = spatial)
    jo <- on$results_output$jsdm_output
    expect_identical(dim(off$results_output$jsdm_output$G_output)[1], g, info = model)
    expect_identical(dim(jo$G_output)[1], g + 1L, info = model)
    expect_identical(dim(jo$Gs_output)[1], g, info = model)
    expect_false(anyNA(jo$B_output), info = model)
    expect_false(anyNA(jo$G_output), info = model)
    expect_gt(stats::var(as.vector(jo$G_output[1, 1, , ])), 0)
    expect_identical(off$infos$coef_prior, list(type = "fixed"), info = model)
    expect_identical(on$infos$coef_prior, list(type = "fixed", b_mean = "community"),
                     info = model)
  }
})

test_that("chains run in worker processes carry the constant too", {
  skip_on_cran()
  sim <- simulate_fixture(model = "binary", useSpatField = FALSE, seed = 301L)
  on <- bm_fit(sim, bm_on, mcmc = c(FIXTURE_MCMC, list(ncores = 2)))
  expect_identical(dim(on$results_output$jsdm_output$G_output)[1],
                   ncol(sim$data_list$traits) + 1L)
})
```

Append to `test-single-species.R` one test, "a single species cannot have a community mean for its covariate effects": call `runOccJSDM()` on `single_species_survey("occupancy", 1L)` with the same arguments as the file's existing fits, with `listPriors = list(b_mean = "community")` added, and expect the error `"b_mean = 'community' needs more than one species"`. The same call on `single_species_survey("occupancy", 2L)` must fit without error.

- [ ] **Step 2: Run them to see them fail.** Run: install, then test `b-community-mean` and test `single-species`. Expected: FAIL, the first with `coef_prior_has_constant` not found or with `b_mean` ignored.

- [ ] **Step 3: Implement.** In `read_coef_prior()`, read `b_mean` with `get_param(priors, "b_mean", NULL)` and check it before anything else: `NULL`, or one string that is `"zero"` or `"community"`, else stop with `"b_mean must be 'zero' or 'community'"`. In the fixed branch, `"community"` with `S < 2` stops with `"b_mean = 'community' needs more than one species"`, and otherwise returns `list(type = "fixed", b_mean = "community")`; `NULL` and `"zero"` return `list(type = "fixed")` as now. In the grouped branch, `"zero"` stops with `"b_mean = 'zero' cannot be used with the grouped prior, which always has the community mean"`, and `"community"` changes nothing. Add `coef_prior_has_constant <- function(coef_prior)`. In `runOccJSDM()` replace the condition on the `Tr_b` line with `coef_prior_has_constant(coef_prior)` and bring the comment above it up to date. Nothing else in the sampler changes: `coef_prior_sds()` already gives every row of the trait effects a prior standard deviation of 1 under the fixed prior, for any `g_b`.

- [ ] **Step 4: Run the tests to see them pass.** Run: install, then test `b-community-mean`, test `single-species`, test `grouped-prior` (its first test is the standing check that the fixed prior draws what it drew before). Expected: PASS.

- [ ] **Step 5: Commit.**

```bash
git add R/coef-prior.R R/runOccJSDM.R tests/testthat/test-b-community-mean.R tests/testthat/test-single-species.R
git commit -m "Add b_mean, a community mean for covariate effects under the default prior"
```

### Task 2: Output functions on a fit that has the constant

**Files:**

- Modify: `R/output.R` (`returnTraitsCoeff()` near line 184, a new `has_b_constant()` beside `is_grouped_fit()`, `returnCommunityResponse()` and its help near lines 296-323)
- Test: `tests/testthat/test-b-community-mean.R`

**Interfaces:**

- Consumes: `coef_prior_has_constant()` from Task 1, and `bm_fit()`, `bm_on` from the test file.
- Produces: `has_b_constant(fitModel)`, which is `coef_prior_has_constant(fitModel$infos$coef_prior)`. The five other callers of `is_grouped_fit()` (`R/output.R` lines 244, 378, 468, `R/grouped-convergence.R:498`, `R/embedding-gradients.R:130`) concern the embedding and its scales and are not touched.

- [ ] **Step 1: Write the failing tests.**

```r
test_that("output functions read a fit with the constant correctly", {
  sim <- simulate_fixture(model = "occupancy", useSpatField = FALSE, seed = 302L)
  fit <- bm_fit(sim, bm_on)
  G <- fit$results_output$jsdm_output$G_output
  tc <- returnTraitsCoeff(fit)
  expect_identical(dim(tc), c(as.integer(prod(dim(G)[3:4])), dim(G)[2], dim(G)[1] - 1L))
  for (j in seq_len(dim(tc)[3]))
    expect_identical(unname(tc[, , j]), t(matrix(G[j + 1L, , , ], nrow = dim(G)[2])),
                     info = paste("trait", j))
  cr <- returnCommunityResponse(fit)
  expect_identical(nrow(cr), 2L)
  expect_identical(cr$group, rep("measured", 2L))
  expect_equal(cr$mean, c(mean(G[1, 1, , ]), mean(G[1, 2, , ])))
  expect_error(returnCovariateScales(fit), "needs a fit made with the grouped prior")
  expect_no_error(suppressWarnings(suppressMessages(computeDiagnostics(fit$results_output))))
  expect_no_error(thinOutput(fit, thin = 2))
  expect_no_error(returnOccupancyCovariates(fit))
  newX <- unique(sim$data_list$info[, fixture_occ_covariates()])[1:5, ]
  pred <- predictNewSites(fit, X_psi = newX, useSpatial = FALSE, useBiotic = FALSE,
                          verbose = FALSE)
  expect_false(anyNA(unlist(pred)))
})

test_that("a fit without the constant is still refused, and a fit with no traits still has no trait effects", {
  sim <- simulate_fixture(model = "binary", useSpatField = FALSE, seed = 303L)
  expect_error(returnCommunityResponse(bm_fit(sim)),
               "needs a fit made with the grouped prior")
  none <- bm_fit(sim, bm_on, traits = FALSE)
  expect_identical(dim(none$results_output$jsdm_output$G_output)[1], 1L)
  expect_error(returnTraitsCoeff(none), "No Traits Present")
  expect_identical(nrow(returnCommunityResponse(none)), 2L)
})
```

- [ ] **Step 2: Run them to see them fail.** Run: test `b-community-mean`. Expected: FAIL, `returnTraitsCoeff()` returns one trait too many and `returnCommunityResponse()` refuses the fit.

- [ ] **Step 3: Implement.** Add `has_b_constant()`. In `returnTraitsCoeff()` drop row 1 when `has_b_constant(fitModel)`. In `returnCommunityResponse()` refuse only when `!has_b_constant(fitModel)`, with the message `"returnCommunityResponse() needs a fit made with the grouped prior or with b_mean = 'community'"` (the start of the message is unchanged, so the existing test of it still passes). Rewrite its `@details` and `@param fitModel` to cover both kinds of fit.

- [ ] **Step 4: Run the tests to see them pass.** Run: install, then test `b-community-mean` and test `grouped-prior-fits`. Expected: PASS.

- [ ] **Step 5: Commit.**

```bash
git add R/output.R tests/testthat/test-b-community-mean.R
git commit -m "Read the community mean from a default-prior fit that has it"
```

### Task 3: The simulator setting

**Files:**

- Modify: `R/jsdmfun.R` (`simulateData()`, defined near line 620; the shift goes directly after the line `B <- t(computeBtcoef(G, Tr, A, C, Bt))`, and the record near the `trueParams` list)
- Modify: `R/simulateData.R` (the call near line 292, and one `\item{b_mean}` in the `list_jsdmParams` help, before `embedding`)
- Test: `tests/testthat/test-b-community-mean.R`

**Interfaces:**

- Produces: `simulateData(..., embedding = NULL, b_mean = NULL)`. `simulateOccJSDMData()` passes `b_mean = list_jsdmParams$b_mean`. With `b_mean` given, row `k` of the measured `B` (covariates in rows, species in columns) has mean exactly `b_mean[k]`, and `jsdmParams_true$b_mean` holds the numbers. Without it nothing changes and `jsdmParams_true` has no `b_mean`.

- [ ] **Step 1: Write the failing tests.** `bm_sim()` builds the same three lists as `simulate_fixture()` in `helper-fixtures.R` (copy its body), for `model = "binary"`, `useSpatField = FALSE`, and adds `b_mean` and `embedding` to `jsdmParams` only when they are not `NULL`.

```r
test_that("b_mean sets each covariate's true average exactly and leaves the rest as drawn", {
  a <- bm_sim(seed = 7L); b <- bm_sim(b_mean = c(0.5, 0), seed = 7L)
  ja <- a$true_params$jsdmParams_true; jb <- b$true_params$jsdmParams_true
  expect_equal(rowMeans(jb$B), c(0.5, 0), tolerance = 1e-12)
  expect_equal(jb$B - rowMeans(jb$B), ja$B - rowMeans(ja$B), tolerance = 1e-12)
  for (nm in c("B0", "G", "A", "C", "Bt", "U", "L"))
    expect_identical(jb[[nm]], ja[[nm]], info = nm)
  expect_identical(b$data_list$traits, a$data_list$traits)
  expect_identical(b$data_list$info[, fixture_occ_covariates()],
                   a$data_list$info[, fixture_occ_covariates()])
  expect_false(isTRUE(all.equal(jb$eta, ja$eta)))
  expect_identical(jb$b_mean, c(0.5, 0))
  expect_null(ja$b_mean)
})

test_that("b_mean must be one finite number per occupancy design column", {
  for (bad in list(0.5, c(0.5, 0, 1), c(0.5, NA), c("a", "b"), c(0.5, Inf)))
    expect_error(bm_sim(b_mean = bad, seed = 7L),
                 "b_mean must be 2 finite numbers, one per occupancy design column")
})

test_that("b_mean shifts the measured rows only when there is an embedding", {
  emb <- list(n_emb = 4L)
  a <- bm_sim(embedding = emb, seed = 8L)
  b <- bm_sim(b_mean = c(0.5, 0), embedding = emb, seed = 8L)
  Ba <- a$true_params$jsdmParams_true$B; Bb <- b$true_params$jsdmParams_true$B
  expect_equal(rowMeans(Bb)[1:2], c(0.5, 0), tolerance = 1e-12)
  expect_identical(Bb[3:6, ], Ba[3:6, ])
})
```

- [ ] **Step 2: Run them to see them fail.** Run: test `b-community-mean`. Expected: FAIL, the averages are not 0.5 and 0.

- [ ] **Step 3: Implement** the argument, the check (message `"b_mean must be <p> finite numbers, one per occupancy design column"`, with `p` the number of rows of the measured `B`), the shift `B <- B - rowMeans(B) + b_mean`, the record, the pass-through in `simulateOccJSDMData()`, and the help item. The shift draws no random number and must sit before the first use of `B`.

- [ ] **Step 4: Run the tests to see them pass.** Run: install, then test `b-community-mean`, test `simulate-labels`, test `simstudy-truth`. Expected: PASS.

- [ ] **Step 5: Commit.**

```bash
git add R/jsdmfun.R R/simulateData.R tests/testthat/test-b-community-mean.R
git commit -m "Let the simulator fix a covariate's true community-average effect"
```

### Task 4: Help, news, and the whole suite

**Files:**

- Modify: `R/runOccJSDM.R` (the `@param listPriors` text, one paragraph placed after the paragraph that ends "to reproduce fits made before this default", near line 487)
- Modify: `NEWS.md` (one entry under "New features" of the development version)
- Modify: `man/` (generated)

- [ ] **Step 1: Write the help paragraph and the news entry.** Both must say: the setting's name and two values; that it is experimental and off by default; what it does in one plain sentence (each covariate's species effects get a shared community average that is estimated, where the default centres them on what the traits predict); its prior, Normal(0, 1); that it needs more than one species; that the grouped prior always has it; and that `returnCommunityResponse()` reads it. The news entry also names the simulator's `b_mean`. Neither may say the option is validated or recommended.

- [ ] **Step 2: Document and install.** Run: document, then install. Expected: `man/runOccJSDM.Rd`, `man/returnCommunityResponse.Rd` and `man/simulateOccJSDMData.Rd` change, and no other file under `man/`.

- [ ] **Step 3: Run the whole suite on this branch and on the baseline.** `test-parallel-chains.R` must run as a foreground command. Run the suite once with `R_LIBS=$SP/lib` from the worktree's `tests`, and once with `R_LIBS=$SP/lib-base` from `$SP/base-build/tests`, each with `filter` left out and the reporter's summary saved to `$SP/suite-branch.txt` and `$SP/suite-base.txt`. Expected: no failures in either, and the skips of the branch are the skips of the baseline plus none.

- [ ] **Step 4: Commit.**

```bash
git add R/runOccJSDM.R NEWS.md man/
git commit -m "Document b_mean as experimental and off by default"
```

### Task 5: Identity with `main` when the option is off

**Files:**

- Create: `dev/simstudy/b-community-mean-20261204/identity.R`
- Create: `dev/simstudy/b-community-mean-20261204/RECORD.md` (first section)

**Interfaces:**

- Produces: `Rscript --vanilla identity.R --lib PATH --out FILE`, which saves a named list of whole `results_output` objects and simulator outputs.

- [ ] **Step 1: Write `identity.R`,** following `dev/simstudy/sigma-b-move-20261122/identity.R` for its argument reading, its check that the package was loaded from `--lib`, its one-thread settings, its copies of the fixture helpers, and its `seeded()` wrapper (`set.seed(11L)` and `occJSDM:::setOccJSDMSeed(11L)` before each fit). Chains: `list(nchain = 2, nburn = 20, niter = 20, nthin = 1)`. It saves, by name:
  - eight fixed-prior fits: each of `"binary"`, `"continuous"`, `"occupancy"`, `"two_stage"`, with and without a spatial term;
  - three grouped fits: binary with an embedding, occupancy with an embedding, and binary with `b_prior = "grouped"` and no embedding;
  - five simulator outputs (the whole returned list): one per model type from `simulate_fixture()`, and one from `simulate_grouped_fixture()`.

  A configuration that stops with an error is saved as its error message, so that the same error in both libraries compares as identical and is reported.

- [ ] **Step 2: Run it against both libraries and compare.**

```bash
Rscript --vanilla dev/simstudy/b-community-mean-20261204/identity.R --lib $SP/lib-base --out $SP/identity-base.rds
Rscript --vanilla dev/simstudy/b-community-mean-20261204/identity.R --lib $SP/lib --out $SP/identity-branch.rds
Rscript --vanilla -e 'a <- readRDS(file.path(Sys.getenv("SP"), "identity-base.rds")); b <- readRDS(file.path(Sys.getenv("SP"), "identity-branch.rds")); print(vapply(names(a), function(n) identical(a[[n]], b[[n]]), NA)); print(Filter(is.character, a))'
```

Expected: `TRUE` for all sixteen names. Any `FALSE` stops the work: find the cause before going on. Any entry that is an error message is listed in the record.

- [ ] **Step 3: Start `RECORD.md`** with a section "Identity with main": the two commits, the sixteen names, the result, and any configuration that errored in both.

- [ ] **Step 4: Commit.**

```bash
git add dev/simstudy/b-community-mean-20261204/identity.R dev/simstudy/b-community-mean-20261204/RECORD.md
git commit -m "Check that fits without b_mean draw what they draw on main"
```

### Task 6: The study driver, the pass rule and the summariser

**Files:**

- Create: `dev/simstudy/b-community-mean-20261204/run_fits.R`
- Create: `dev/simstudy/b-community-mean-20261204/rules.R`
- Create: `dev/simstudy/b-community-mean-20261204/check_rules.R`
- Create: `dev/simstudy/b-community-mean-20261204/summarise.R`

**Interfaces:**

- Produces: `Rscript --vanilla run_fits.R --lib PATH --model M --reps A:B --workers N --outdir DIR --commit SHA [--arms plain,mean] [--nchain 4] [--nburn 5000] [--niter 5000]`. `M` is one model type or several joined by commas. One file per fit, `DIR/<model>-<arm>-r<NNN>.rds`.
- Produces: the record, a list with `model`, `arm`, `replicate`, `seed`, `data_md5`, `commit`, `mcmc`, `wall_seconds`, `peak_kb`, `error` (`NULL` or the message), and, when there is no error: `avg_draws` (covariate by kept sweep by chain: the mean over species of `B_output`), `species` (a data frame with `covariate`, `species`, `truth`, `post_mean`, `lower`, `upper`), `rhat_avg` (2 numbers), `rhat_species_max`, `rhat_constant` (2 numbers, `NA` in the `plain` arm), `constant` (mean and 95% interval per covariate, `NULL` in the `plain` arm), `psi_mae` (`NA` in binary fits).
- Produces, in `rules.R`, pure functions of two lists of records (`mean` arm, `plain` arm) of one model type, each returning a list with the numbers and `pass`: `bcm_valid()`, `bcm_mixing()`, `bcm_average(mean, plain, covariate, truth)`, `bcm_no_harm()`, `bcm_shortfall(mean, plain)`, and `bcm_verdict(model, mean, plain)`, which returns one of `"passes"`, `"fails"`, `"not valid as run"` for stage 2 and the two stage 1 readings for binary.

- [ ] **Step 1: Write `check_rules.R` first.** It sources `rules.R`, builds made-up records with `stopifnot()` checks on the answers, and prints "rules ok". It must pin each threshold on both sides, with these exact values from the spec:
  - mixing: 45 of 50 fits with both `rhat_avg` under 1.1 passes, 44 fails; an R-hat of exactly 1.1, or `NA`, does not count;
  - an average: a mean error of 0.049 in size passes and 0.051 fails; 44 of 50 intervals covering passes and 43 fails; the interval is the 2.5% and 97.5% quantiles of `avg_draws` pooled over chains;
  - no harm: pooled coverage exactly 0.02 below the `plain` arm passes, 0.021 below fails;
  - errors: a fit with an error counts as not passing in the 45 and the 44; the mean error and the pooled coverage use only replicates where both arms finished; 2 replicates with an error in either arm are judged, 3 give "not valid as run";
  - stage 1: the shortfall is shown when the `plain` arm's mean estimate for covariate 1 is 0.449, and not at 0.45; the control holds only when mixing, gain and honest-at-zero all pass in the `mean` arm;
  - stage 2: "passes" needs all four parts; any failing part gives "fails" and the verdict names it.

- [ ] **Step 2: Run it to see it fail.** Run: `Rscript --vanilla dev/simstudy/b-community-mean-20261204/check_rules.R`. Expected: an error, `rules.R` does not exist.

- [ ] **Step 3: Write `rules.R`** so that the check prints "rules ok". The truths are 0.5 for covariate 1 and 0 for covariate 2.

- [ ] **Step 4: Write `run_fits.R`.** Argument reading and the library check as in `identity.R`. It sources `tests/testthat/helper-simstudy.R` from the repository root, found from the script's own path. The scenario for a model type and arm:

```r
spec <- utils::modifyList(SIMSTUDY_BASE, list(
  model = model, n = 200L, S = 30L, M = 3L,
  useSpatField = FALSE, n_supportpoints = NULL))
spec$label <- paste0("bcm-", model, "-", arm)
spec$seed_label <- paste0("bcm-", model)          # both arms share the data
spec$listPriors <- if (arm == "mean") list(b_mean = "community") else list()
```

  One fit: `seed <- simstudy_seed_for(spec, replicate)`; `truth <- draw_truth(spec, seed)`; `truth$jsdmParams$b_mean <- c(0.5, 0)`; `sim <- simstudy_simulate(truth)`; `fit <- simstudy_fit(sim, spec, MCMCparams = mcmc)`, which fits 2 site factors and 2 latent traits. `data_md5` is the md5 of the serialised `sim$data_list`. R-hat is `occJSDM:::computeRhat()` on arrays given all four dimensions. `psi_mae` is the mean absolute difference between `fit$results_output$psi_output` and `plogis(eta)` of the truth. `peak_kb` is read from the `phys_footprint_peak` line of `footprint -p <pid>`, `NA` if the tool is missing. Simulate and fit sit inside one `tryCatch()`, so an error still gives a record. Each record is saved to a temporary name in `DIR` and then renamed, and a fit whose final file exists is skipped. Workers: a PSOCK cluster of `--workers`, `clusterSetRNGStream(cl, 20260727L)` as `dev/simstudy/run_study.R` does, one thread per worker, jobs handed out with `clusterApplyLB()` in an order that puts the two arms of a replicate next to each other. The first lines of its output give the time, `--commit`, the library path, the chain settings and the `pmset -g` power lines. It stops before any fit if `--outdir` lies inside a git work tree that is not ignored.

- [ ] **Step 5: Write `summarise.R`.** `Rscript --vanilla summarise.R --dir DIR --stage 1|2`. It stops if the two arms of any replicate have different `data_md5`, or if records of one model type differ in `commit` or `mcmc`. It prints, per model type: the verdict and each part's numbers from `rules.R`; then what the spec lists as reported and not judged (every number of the `plain` arm; the scatter of the `mean` arm's error at covariate 2 against the `plain` arm's, paired by replicate; the R-hat of the constant; the largest R-hat over species' effects in both arms; `psi_mae` in both arms); then wall time and peak memory. It writes the same as `summary-stage<N>.txt` and the per-fit numbers as `per-fit-stage<N>.csv` into `DIR`.

- [ ] **Step 6: Try both on short chains.** Outside the results folder, so that nothing short can be mistaken for the study:

```bash
mkdir -p $SP/short
Rscript --vanilla dev/simstudy/b-community-mean-20261204/run_fits.R --lib $SP/lib --model binary,occupancy,two_stage --reps 901:902 --workers 4 --outdir $SP/short --commit $(git rev-parse HEAD) --nchain 2 --nburn 50 --niter 50
Rscript --vanilla dev/simstudy/b-community-mean-20261204/summarise.R --dir $SP/short --stage 2
```

Expected: 12 files, none with an error, `data_md5` equal within each replicate's two arms and different between replicates, `psi_mae` `NA` only in binary, and a summary that prints. Run the first command again. Expected: it reports 12 fits skipped and fits nothing. The verdicts from two replicates of 50 sweeps mean nothing and are not recorded.

- [ ] **Step 7: Commit.**

```bash
git add dev/simstudy/b-community-mean-20261204/
git commit -m "Add the driver, pass rule and summariser for the community-mean test"
```

### Task 7: The timing run

**Files:**

- Modify: `dev/simstudy/b-community-mean-20261204/RECORD.md` (section "Timing")

- [ ] **Step 1: Install the study's library where it will last.** The scratch directory can be cleared by a reboot, so the library the study uses lives in `RES`:

```bash
mkdir -p $RES/lib $RES/timing
git status --porcelain   # must print nothing
R_PROFILE_USER=/dev/null R CMD INSTALL --no-docs --library=$RES/lib $SP/build > $RES/install.log 2>&1 || tail -30 $RES/install.log
git rev-parse HEAD > $RES/lib-commit.txt
```

`$SP/build` must first be refreshed by "install" at this commit. Any later commit that changes `R/` or `src/` means installing again before a launch, and a study never mixes records from two library commits.

- [ ] **Step 2: Tell Doug, then launch.** Six fits at full length on seeds the study does not use (replicate 901), five workers. Check `ps` for other fitting jobs and `pmset -g` first.

```bash
cd $RES/timing && nohup caffeinate -is Rscript --vanilla /Users/douglasyu/src/occJSDM/.worktrees/b-community-mean/dev/simstudy/b-community-mean-20261204/run_fits.R --lib $RES/lib --model binary,occupancy,two_stage --reps 901:901 --workers 5 --outdir $RES/timing --commit $(cat $RES/lib-commit.txt) > $RES/timing/run.log 2>&1 &
```

- [ ] **Step 3: Read three things only:** wall time per fit, peak memory per fit, and that each of the six records is complete with no error. Do not read or report any estimate, interval or R-hat from these fits. Work out the study's cost: for each model type, 100 fits times the mean wall time of its two timing fits, divided by 5 workers, summed over the three types.

- [ ] **Step 4: Decide by the spec's rule.** If the total is more than about a day, stop and ask Doug whether to cut replicates or chain length; write his decision into the spec before stage 1, and with a shorter chain also write what happens when a part fails at that length. Otherwise go on.

- [ ] **Step 5: Record and commit** the timing section: date, commit, power state, the six wall times and peak memories, the cost worked out, and the decision.

```bash
git add dev/simstudy/b-community-mean-20261204/RECORD.md
git commit -m "Record the timing run of the community-mean test"
```

### Task 8: The draft pull request

- [ ] **Step 1: Draft the title and body and show them to Doug.** Title, with two spaces after the colon: `Default covariate prior:  a community mean (option and test)`. The body says what the option is, that it is off by default and experimental, what is tested and how (pointing at the spec), that no study fit has run yet, and what the identity check and the suite showed. It ends with the attribution line.

- [ ] **Step 2: On Doug's yes, push and open it as a draft** against `main`:

```bash
git push -u origin claude/b-community-mean
gh pr create --draft --base main --title "Default covariate prior:  a community mean (option and test)" --body-file $SP/pr-body.md
```

### Task 9: Predictions, committed before any study fit

**Files:**

- Create: `dev/simstudy/b-community-mean-20261204/PREDICTIONS.md`

- [ ] **Step 1: Write the predictions.** For each of binary, occupancy and two-stage, and for each part (mixing, gain, honest at zero, no harm, and for binary the shortfall of the `plain` arm): what Claude expects, in a sentence with a number or a direction, and what would count as a surprise. The file states that it was written after the timing run and before any study fit, and that the timing run's estimates were not read.

- [ ] **Step 2: Commit and push.** The commit's time is the proof of order.

```bash
git add dev/simstudy/b-community-mean-20261204/PREDICTIONS.md
git commit -m "State predictions for the community-mean test before any study fit"
git push
```

### Task 10: Stage 1, the binary control

**Files:**

- Modify: `dev/simstudy/b-community-mean-20261204/RECORD.md` (section "Stage 1")

- [ ] **Step 1: Tell Doug, then launch** 100 binary fits, detached, into `$RES/stage1`, with the command of Task 7 Step 2 changed to `--model binary --reps 1:50 --outdir $RES/stage1`. Before it: `git status --porcelain` prints nothing, `$RES/lib-commit.txt` is the head's library, `ps` shows no other fitting job, `pmset -g` is noted. The first line of `run.log` must be later than the commit of `PREDICTIONS.md`; record both times.

- [ ] **Step 2: When all 100 files exist, summarise.** Run: `summarise.R --dir $RES/stage1 --stage 1`.

- [ ] **Step 3: Read it by the spec, and by nothing else.**
  - More than 2 replicates with an error: "not valid as run". Report the errors. Stop.
  - The control does not hold (the `mean` arm fails mixing, gain or honest at zero): "the test is not valid as run". Report which part fails. No refit. Stop and wait for Doug.
  - The shortfall is not shown (the `plain` arm's mean estimate for covariate 1 is 0.45 or more): "no shortfall to fix in this design". Stop, and Doug decides whether to change the truth.
  - Otherwise stage 2 may be launched.

- [ ] **Step 4: Record, commit and push** the stage 1 section: the summary's numbers, the reading, how it compares with the predictions, and the two times of Step 1. Tell Doug the reading before Task 11.

### Task 11: Stage 2, occupancy and two-stage fits

**Files:**

- Modify: `dev/simstudy/b-community-mean-20261204/RECORD.md` (section "Stage 2")

- [ ] **Step 1: Only if Task 10 allows it, tell Doug, then launch** 200 fits, detached, into `$RES/stage2`, with `--model occupancy,two_stage --reps 1:50 --outdir $RES/stage2`, after the same checks as Task 10 Step 1.

- [ ] **Step 2: When all 200 files exist, summarise.** Run: `summarise.R --dir $RES/stage2 --stage 2`.

- [ ] **Step 3: Read the verdict per model type and overall.** "Passes" only if all four parts pass in occupancy and in two-stage fits. A mixing failure is "fails" for that model type, with its other three parts reported and marked as not to be trusted. No refit, no change of rule, no sampler change.

- [ ] **Step 4: Record, commit and push** the stage 2 section in the same form as stage 1.

### Task 12: The record and the report to Doug

**Files:**

- Modify: `dev/simstudy/b-community-mean-20261204/RECORD.md` (sections "Verdict" and "What was not judged")
- Modify: `TODO.md` on this branch (the item on the community mean under the default prior: one line with the verdict and where the record is)

- [ ] **Step 1: Finish the record.** The verdict in the spec's words. Each prediction beside what happened. What was reported and not judged, with the cost at zero stated plainly for Doug and Alex. The limits from the spec's "Risks and limits" that apply to what was seen. Where the fit files are, and the library's commit.

- [ ] **Step 2: Commit, push, and bring the pull request's body up to date** with the verdict, after Doug has seen the wording.

- [ ] **Step 3: Report to Doug** in plain words: the verdict, the one or two numbers behind it, what it does and does not license, and what is his to decide next. Making the option the default is not part of this work.
