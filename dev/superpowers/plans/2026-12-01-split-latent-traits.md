# Separate latent traits for the two blocks: Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** In a fit with embedding columns, give the measured covariates and the embedding their own latent traits, each with its own number, and leave every other fit exactly as it is.

**Architecture:** One matrix of latent traits `A` with `q_meas + q_emb` columns, and a fixed logical pattern carried in `coef_prior` that says which rows of `C` each covariate column may use. `sample_GC()` draws only the allowed entries. `sample_A()`, the joint coefficient draw and the three scale moves use the product `A C` and are not changed. The spatial side gets a number of its own, `gt_s`. A simulation on the seeds of the `sigma_b` record says what the new defaults do.

**Tech Stack:** Base R, roxygen2 8.1.0, testthat edition 3, coda (already a dependency) in the study script.

**Spec:** `dev/superpowers/specs/2026-12-01-split-latent-traits-design.md`. Read it first, in particular "The model", "The design" and "The check on simulated data".

## Global Constraints

- This plan changes the model. Do not start Task 1 until Doug has said to build. His approval of the spec covered writing this plan only.
- Branch `claude/split-latent-traits`, worktree `~/src/occJSDM/.worktrees/split-latent-traits`, cut from `claude/sigma-b-move` at 140cf85. Do not touch any other branch or worktree. Do not push, and do not open a PR, until Doug says so.
- A fit with no embedding columns, under either prior, must draw exactly the random numbers it drew at 140cf85. In such a fit `coef_prior$lattrait_free` is NULL, and every changed function must take its old path when it is NULL.
- Defaults: `q_meas = floor(sqrt(min(S, p_meas)))` and `q_emb = floor(sqrt(min(S, p_emb)))`, both integer. `listParams$n_lattrait` overrides `q_meas`, and `listParams$n_lattrait_emb` overrides `q_emb`.
- Existing tests are not weakened. The edits to existing tests that this plan makes are listed in Tasks 2 and 3: three prior-invariance tests gain the pattern, three fit tests that set `n_lattrait` are restated, and `fit_grouped()` moves into a helper file. Any other edit to an existing test is a ruling to record, with the reason.
- Never `devtools::load_all()` and never `R CMD build` in a checkout. R is 4.6. Install and test with the loop below, with `SP` set to a scratch directory outside the repository.
- At most 5 fitting workers on the laptop in total, counting test runs. Long runs are detached with `nohup`. Check `pmset -g` first and record power source and Low Power Mode with any timing. Never edit an R script while `Rscript` jobs started from it are running. Before any long run with a new option, run the script end to end with `--nburn 100 --niter 200`.
- `test-parallel-chains.R` is run in the foreground. The rest of the suite may run in the background.
- No dataset content anywhere. Every fit in this plan is on data from `simulateOccJSDMData()`.
- Notation in comments and help: the embedding block is `X_emb` and its coefficients `B_emb`.
- Markdown (`NEWS.md`, this plan, the spec, the study's record): one paragraph per line, no pipe tables, no em-dashes, and in prose outside code write `-\>`, `\~`, `\<`, `\>`, `\|`. Re-read a markdown file before and after editing it.
- Help text is plain language in the style of the `grouped-prior` page.
- Commit messages end with `Co-Authored-By: Claude Fable 5.2 <noreply@anthropic.com>`.

The loop, referred to below as "install", "document" and "test FILTER". `SP` is exported:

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

Two more libraries, built once. `lib-base` is the stack before this branch (used by Task 4). `lib-shared` is the last build with the move and shared latent traits that the record's arms used (used by Task 6):

```bash
for pair in lib-base:140cf85 lib-shared:a03a1b8; do
  L=${pair%%:*}; C=${pair##*:}
  mkdir -p $SP/$L-build $SP/$L
  git archive $C | tar -x -C $SP/$L-build
  R_PROFILE_USER=/dev/null R CMD INSTALL --no-docs --library=$SP/$L $SP/$L-build > $SP/install-$L.log 2>&1 || tail -30 $SP/install-$L.log
done
```

Before Task 1, commit the spec and this plan:

```bash
git add dev/superpowers/specs/2026-12-01-split-latent-traits-design.md dev/superpowers/plans/2026-12-01-split-latent-traits.md
git commit -m "Add the design and plan for separate latent traits"
```

## Review Focus

Inputs and conditions the spec implies that are most likely to bite. Each has a test in the task named.

- Embedding columns that are not the last columns of the design matrix. The pattern must follow `is_emb`, not a position. Task 1.
- A block with no latent traits: `n_lattrait = 0`, `n_lattrait_emb = 0`, both, or no measured column at all. The fit must run and that block's term must be absent. Tasks 1 and 3.
- A grouped fit with a spatial term. The spatial latent traits must number `q_meas`, not the total. Task 3.
- The rotation after the fit. It must leave the zeros exact and the product `A C` of every draw unchanged. Task 3.
- A fit saved before this change, read by `returnEmbeddingBlends()`. It has no `q_emb` and must still be read. Task 3.

---

### Task 1: The two numbers and the pattern

**Files:**
- Modify: `R/coef-prior.R` (`read_coef_prior()`, lines 8 to 63, and two new functions after `coef_prior_groups()`)
- Create: `tests/testthat/test-split-latent-traits.R`

**Interfaces:**
- Produces, in the list that `read_coef_prior(priors, params, S, gt, columns)` returns when `type` is "grouped": `q_meas` and `q_emb` (integers), and `lattrait_free`, a logical matrix of `q_meas + q_emb` rows and one column per design column, TRUE where the column may respond. Rows 1 to `q_meas` are TRUE on the measured columns, the others on the embedding columns. With no embedding columns `q_meas` is `gt`, `q_emb` is 0 and `lattrait_free` is NULL. The signature is unchanged, and `gt` now means the number for a fit with no embedding columns. `c_base` on embedding columns becomes `1 / sqrt(q_emb)` when `q_emb` is above 0.
- Produces: `coef_lattrait_counts(coef_prior, gt)`, a list `meas`, `emb`. Under the fixed prior it is `gt` as given and `0L`.
- Produces: `coef_prior_lattrait_groups(coef_prior)`, NULL when `lattrait_free` is NULL, otherwise a character vector of "measured" and "embedding", one per latent trait.

- [ ] **Step 1: Write the failing tests**

```r
cols <- function(vars) data.frame(column = vars, variable = vars, kind = "numeric")
m <- function(k) paste0("m", seq_len(k)); e <- function(k) paste0("e", seq_len(k))
rcp <- function(vars, emb, S, gt = 9L, params = list(), priors = list())
  occJSDM:::read_coef_prior(priors, c(list(embeddingVars = emb), params), S, gt, cols(vars))

test_that("each block gets floor(sqrt(min(S, p))) latent traits of its own", {
  cp <- rcp(c(m(6), e(64)), e(64), 48L)
  expect_identical(c(cp$q_meas, cp$q_emb), c(2L, 6L))
  expect_identical(dim(cp$lattrait_free), c(8L, 70L))
  expect_true(all(cp$lattrait_free[1:2, 1:6]) && !any(cp$lattrait_free[1:2, 7:70]))
  expect_true(all(cp$lattrait_free[3:8, 7:70]) && !any(cp$lattrait_free[3:8, 1:6]))
  expect_equal(cp$c_base, c(rep(1, 6), rep(1 / sqrt(6), 64)))
  expect_identical(occJSDM:::coef_prior_lattrait_groups(cp), rep(c("measured", "embedding"), c(2L, 6L)))
  expect_identical(occJSDM:::coef_lattrait_counts(cp, 9L), list(meas = 2L, emb = 6L))
})

test_that("the numbers are capped by species and follow small blocks", {
  expect_identical(unlist(rcp(c(m(6), e(64)), e(64), 4L)[c("q_meas", "q_emb")], use.names = FALSE), c(2L, 2L))
  expect_identical(unlist(rcp(c(m(1), e(3)), e(3), 12L)[c("q_meas", "q_emb")], use.names = FALSE), c(1L, 1L))
  expect_identical(unlist(rcp(e(9), e(9), 12L)[c("q_meas", "q_emb")], use.names = FALSE), c(0L, 3L))
})

test_that("the pattern follows the embedding columns wherever they are", {
  cp <- rcp(c("e1", "m1", "e2", "m2", "e3", "e4"), e(4), 12L)
  expect_identical(c(cp$q_meas, cp$q_emb), c(1L, 2L))
  expect_identical(cp$lattrait_free[1, ], c(FALSE, TRUE, FALSE, TRUE, FALSE, FALSE))
  expect_identical(cp$lattrait_free[2, ], !cp$lattrait_free[1, ])
  expect_identical(cp$lattrait_free[3, ], cp$lattrait_free[2, ])
})

test_that("each override sets its own block and 0 turns a block off", {
  cp <- rcp(c(m(6), e(64)), e(64), 48L, params = list(n_lattrait = 3L, n_lattrait_emb = 0L))
  expect_identical(c(cp$q_meas, cp$q_emb), c(3L, 0L))
  expect_identical(dim(cp$lattrait_free), c(3L, 70L))
  expect_equal(cp$c_base, rep(1, 70))
  cp <- rcp(c(m(6), e(64)), e(64), 48L, params = list(n_lattrait = 0L, n_lattrait_emb = 0L))
  expect_identical(dim(cp$lattrait_free), c(0L, 70L))
})

test_that("a fit with no embedding columns keeps one number and has no pattern", {
  cp <- occJSDM:::read_coef_prior(list(b_prior = "grouped"), list(), 12L, 3L, cols(m(4)))
  expect_identical(c(cp$q_meas, cp$q_emb), c(3L, 0L))
  expect_null(cp$lattrait_free)
  expect_null(occJSDM:::coef_prior_lattrait_groups(cp))
  fixed <- occJSDM:::read_coef_prior(list(), list(), 12L, 3L, cols(m(4)))
  expect_identical(fixed, list(type = "fixed"))
  expect_identical(occJSDM:::coef_lattrait_counts(fixed, 3L), list(meas = 3L, emb = 0L))
})
```

- [ ] **Step 2: Run them and see them fail**

Run: install, then test `split-latent-traits`
Expected: FAIL, `q_meas` is NULL and `coef_prior_lattrait_groups` is not found.

- [ ] **Step 3: Implement**

In `read_coef_prior()`, after `p_emb` is known. The comment above `c_base` is updated to say why the divisor is `q_emb`.

- [ ] **Step 4: Run them and see them pass**

Run: install, then test `split-latent-traits`
Expected: PASS.

- [ ] **Step 5: Commit**

```bash
git add R/coef-prior.R tests/testthat/test-split-latent-traits.R
git commit -m "Give each block of the grouped prior its own number of latent traits"
```

### Task 2: The draws that must respect the pattern

**Files:**
- Modify: `R/jsdmfun.R` (`sample_GC()`, near line 1093)
- Modify: `R/coef-prior.R` (`coef_C_start()`, near line 148, and `sample_coef_scales()`, near line 198)
- Modify: `tests/testthat/test-split-latent-traits.R`
- Modify: `tests/testthat/test-grouped-prior.R` (the test at line 304) and `tests/testthat/helper-scale-moves.R` (`axis_move_state()`)

**Interfaces:**
- Consumes: `coef_prior$lattrait_free`, `q_emb` from Task 1.
- Produces: `sample_GC(B, Tr_b, A, sd_b, sd_g, sd_c, free = NULL)`. With `free`, column k is regressed on `cbind(Tr_b, A[, free[, k]])` and the other entries of `C[, k]` are exactly 0. A column with no trait and no allowed latent trait is skipped, as now.
- Produces: `coef_C_start(coef_prior, C, lambda)`, same signature. With a pattern it first rebuilds `C`: for each block, the rows and columns of that block hold ones on and above the block's own diagonal and zeros below, and everything outside the two blocks is 0. Then it scales the embedding columns as now. No random number is drawn.
- Produces: in `sample_coef_scales()`, the count of terms from `C` in an axis scale's draw is `coef_prior$q_emb` when there is a pattern and `nrow(C)` otherwise.

- [ ] **Step 1: Write the failing tests**

Appended to `test-split-latent-traits.R`. `split_state()` is a helper at the top of the file: `S = 9`, `g_b = 2`, columns `c(m(3), e(5))`, `cp <- rcp(..., params = list(n_lattrait = 2L, n_lattrait_emb = 2L))`, `Tr_b`, `A` (9 by 4), `B` (8 by 9) and scales drawn with `seed_both(3L)`, and `sds <- occJSDM:::coef_prior_sds(cp, 0.5, 0.7, lambda, 2L, 8L)`.

```r
test_that("sample_GC() leaves the forbidden entries of C at exactly zero", {
  x <- split_state()
  gc <- with(x, occJSDM:::sample_GC(B, Tr_b, A, sds$b, sds$g, sds$c, free = cp$lattrait_free))
  expect_true(all(gc$C[!x$cp$lattrait_free] == 0))
  expect_true(all(gc$C[x$cp$lattrait_free] != 0))
  expect_equal(gc$Bt, t(x$B) - x$Tr_b %*% gc$G - x$A %*% gc$C)
})

test_that("sample_GC() without a pattern and with a full one make the same draws", {
  x <- split_state()
  seed_both(5L); a <- with(x, occJSDM:::sample_GC(B, Tr_b, A, sds$b, sds$g, sds$c))
  seed_both(5L); b <- with(x, occJSDM:::sample_GC(B, Tr_b, A, sds$b, sds$g, sds$c, free = matrix(TRUE, 4L, 8L)))
  expect_identical(a, b)
})

test_that("a measured column's responses are drawn from their conjugate posterior", {
  x <- split_state(); k <- 2L; idx <- which(x$cp$lattrait_free[, k])
  X <- cbind(x$Tr_b, x$A[, idx]); y <- x$B[k, ]
  prec <- crossprod(X) / x$sds$b[k]^2 + diag(1 / c(x$sds$g[, k]^2, rep(x$sds$c[k]^2, length(idx))))
  post_mean <- solve(prec, crossprod(X, y) / x$sds$b[k]^2)
  seed_both(7L)
  draws <- replicate(4000, with(x, occJSDM:::sample_GC(B, Tr_b, A, sds$b, sds$g, sds$c, free = cp$lattrait_free))$C[idx, k])
  se <- sqrt(diag(solve(prec))[2 + seq_along(idx)] / 4000)
  expect_true(all(abs(rowMeans(draws) - post_mean[2 + seq_along(idx)]) < 4 * se))
})

test_that("C starts at ones on and above each block's own diagonal", {
  cp <- rcp(c("e1", "m1", "e2", "m2", "e3", "e4"), e(4), 12L)   # q_meas 1, q_emb 2
  lambda <- rep(1, 6); lambda[cp$is_emb] <- 0.5
  C <- occJSDM:::coef_C_start(cp, matrix(1, 3L, 6L), lambda)
  expect_identical(C[1, ], c(0, 1, 0, 1, 0, 0))
  expect_equal(C[2, cp$is_emb], rep(0.5 / sqrt(2), 4))
  expect_equal(C[3, cp$is_emb], c(0, rep(0.5 / sqrt(2), 3)))
  expect_true(all(C[2:3, !cp$is_emb] == 0))
})
```

- [ ] **Step 2: Edit the prior-invariance tests so that they hold the pattern**

These three tests draw `C` by hand as a full matrix and would no longer describe the model. Their assertions do not change.

- `test-grouped-prior.R`, "the scale updates leave the half-Cauchy priors of the scales unchanged" (line 304): `params` becomes `list(embeddingVars = c("e1", "e2"), n_lattrait_emb = 2L)`, which keeps `c_base` at `1 / sqrt(2)` on the embedding columns. `gt` becomes `cp$q_meas + cp$q_emb` (3). The starting `C` is multiplied by `cp$lattrait_free`. `sample_GC()` is called with `free = cp$lattrait_free`.
- `helper-scale-moves.R`, `axis_move_state()`, and the invariance tests it feeds at `test-axis-scale-move.R:78` and `test-sigma-b-move.R:107`: the same changes wherever they apply, which is the pattern on the hand-drawn `C` and `free` in each call of `sample_GC()`.

These tests are what catch a wrong count in the axis scale's draw: with `nrow(C)` in place of `q_emb` the scales drift from their half-Cauchy quartiles.

- [ ] **Step 3: Run and see the new tests fail**

Run: install, then test `split-latent-traits|grouped-prior$|axis-scale-move|sigma-b-move`
Expected: FAIL on the `free` argument, and the edited invariance tests fail on the quartiles or on a runaway scale.

- [ ] **Step 4: Implement the three functions**

`sample_GC()` keeps its present loop when `free` is NULL. The comment in `update_jSDMcoef()` near line 1513 that describes the starting `C` is brought up to date.

- [ ] **Step 5: Run and see them pass**

Run: install, then test `split-latent-traits|grouped-prior$|axis-scale-move|sigma-b-move`
Expected: PASS.

- [ ] **Step 6: Commit**

```bash
git add R/jsdmfun.R R/coef-prior.R tests/testthat
git commit -m "Draw C and the axis scales with separate latent traits for the two blocks"
```

### Task 3: The fit

**Files:**
- Modify: `R/runOccJSDM.R` (after `read_coef_prior()` at line 1125, the output arrays at 1206 to 1211, the rotation at 1392, `infos` at 1487)
- Modify: `R/chains.R` (`chain_setup_fields()` at line 89, the spatial arrays at 487 and 488, the spatial start values at 589 and 592)
- Modify: `R/jsdmfun.R` (the call of `sample_GC()` at line 1615)
- Modify: `R/coef-prior.R` (new `reparam_lattrait_blocks()`)
- Modify: `R/output.R` (`returnEmbeddingBlends()`, line 369)
- Modify: `tests/testthat/test-split-latent-traits.R`, `tests/testthat/test-grouped-prior-fits.R`

**Interfaces:**
- Consumes: everything Tasks 1 and 2 produce.
- Produces: in `runOccJSDM()`, straight after `read_coef_prior()`: `lt <- coef_lattrait_counts(coef_prior, gt)`, then `gt_s <- lt$meas` and `gt <- lt$meas + lt$emb`. From there `gt` is the number of columns of `A`, and `gt_s` sizes `As`, `Cs` and their output arrays. `gt_s` joins `chain_setup_fields()` and is read beside `gt` at line 431 of `R/chains.R`.
- Produces: `reparam_lattrait_blocks(A_output, C_output, free)`, a list `A_output`, `C_output`. For each block it passes that block's columns of `A_output` and that block's rows and columns of `C_output` to `reparamFactorModel()` and writes the result back. A block with no latent trait is skipped. `runOccJSDM()` calls it in place of `reparamFactorModel()` when there is a pattern.
- Produces: `fit$infos$lattrait_group`, from `coef_prior_lattrait_groups()`. Absent in a fit with no pattern.
- Produces: `returnEmbeddingBlends()` takes its limit on the number of blends from `fit$infos$coef_prior$q_emb`, and from the number of columns of `A_output` when that is NULL. Its error for a fit with none says "at least one latent trait for the embedding".

- [ ] **Step 1: Write the failing tests**

Appended to `test-split-latent-traits.R`. `fit_grouped()` of `test-grouped-prior-fits.R` is moved unchanged into `helper-grouped-prior.R` so that both files use it.

```r
test_that("a fit with an embedding has separate latent traits and exact zeros", {
  sim <- simulate_grouped_fixture(p_meas = 4L, p_emb = 9L, S = 12L)
  fit <- fit_grouped(sim)
  jo <- fit$results_output$jsdm_output; cp <- fit$infos$coef_prior
  expect_identical(c(cp$q_meas, cp$q_emb), c(2L, 3L))
  expect_identical(dim(jo$A_output)[2], 5L)
  expect_identical(fit$infos$lattrait_group, rep(c("measured", "embedding"), c(2L, 3L)))
  forbidden <- !cp$lattrait_free
  expect_true(all(apply(jo$C_output, c(3, 4), function(x) all(x[forbidden] == 0))))
  expect_true(any(jo$C_output != 0))
})

test_that("the rotation by block keeps the product and the zeros", {
  seed_both(2L)
  free <- rbind(matrix(rep(c(TRUE, FALSE), c(3, 5)), 2L, 8L, byrow = TRUE),
                matrix(rep(c(FALSE, TRUE), c(3, 5)), 2L, 8L, byrow = TRUE))
  A <- array(rnorm(9 * 4 * 3 * 2), c(9L, 4L, 3L, 2L))
  C <- array(rnorm(4 * 8 * 3 * 2), c(4L, 8L, 3L, 2L)) * rep(free, 6L)
  out <- occJSDM:::reparam_lattrait_blocks(A, C, free)
  for (ch in 1:2) for (it in 1:3) {
    expect_equal(out$A_output[, , it, ch] %*% out$C_output[, , it, ch], A[, , it, ch] %*% C[, , it, ch])
    expect_true(all(out$C_output[, , it, ch][!free] == 0))
  }
  expect_false(isTRUE(all.equal(out$C_output, C)))
})

test_that("a block can be turned off, and a spatial term takes the measured number", {
  sim <- simulate_grouped_fixture(p_meas = 4L, p_emb = 9L, S = 12L)
  for (params in list(list(n_lattrait = 0L), list(n_lattrait_emb = 0L),
                      list(n_lattrait = 0L, n_lattrait_emb = 0L))) {
    fit <- fit_grouped(sim, params = params)
    want <- (if (is.null(params$n_lattrait)) 2L else 0L) + (if (is.null(params$n_lattrait_emb)) 3L else 0L)
    expect_identical(dim(fit$results_output$jsdm_output$A_output)[2], want)
    expect_true(all(is.finite(fit$results_output$jsdm_output$B_output)))
  }
})
```

Two more fits, written in the style of the tests around them. A spatial one, built as the spatial fit of `test-spatial-grouped.R` is built: with `p_meas = 4L`, `p_emb = 9L` and `S = 12L` it expects `dim(As_output)[2]` to be 2 and `dim(A_output)[2]` to be 5. And one with no measured column: the same fixture fitted by a direct call of `runOccJSDM()` with `occCovariates` set to the embedding columns alone, which expects `q_meas` to be `0L`, `dim(A_output)[2]` to be 3 and a finite `B_output`.

One more for the blends, with a fit object stripped of `q_emb` standing in for a saved fit:

```r
test_that("returnEmbeddingBlends() counts the embedding's latent traits and reads an older fit", {
  sim <- simulate_grouped_fixture(p_meas = 4L, p_emb = 9L, S = 12L)
  fit <- fit_grouped(sim)
  expect_identical(ncol(returnEmbeddingBlends(fit)$weights), 3L)
  expect_error(returnEmbeddingBlends(fit, n_blends = 4L), "cannot exceed")
  expect_error(returnEmbeddingBlends(fit_grouped(sim, params = list(n_lattrait_emb = 0L))),
               "at least one latent trait for the embedding")
  old <- fit; old$infos$coef_prior$q_emb <- NULL
  expect_identical(ncol(returnEmbeddingBlends(old)$weights), 5L)
})
```

- [ ] **Step 2: Edit three existing tests in `test-grouped-prior-fits.R`**

Each sets `n_lattrait` in a fit with an embedding and reads the number back, so each now means something else.

- Line 151: `params = list(n_lattrait_emb = 4L)`, and `gt` is read from `cp$q_emb`. The test is about the first draw of the axis scales, which depends on the embedding's number.
- Line 363: the expected number of columns of `A_output` becomes 3 (2 measured by the override, 1 for the single embedding column). The blends are still 1 by 1.
- Line 448: `params = list(n_lattrait = 0L, n_lattrait_emb = 0L)`, which is what "no latent traits" now takes.

- [ ] **Step 3: Run and see the new tests fail**

Run: install, then test `split-latent-traits|grouped-prior-fits`
Expected: FAIL: `A_output` has the old number of columns and `reparam_lattrait_blocks` is not found.

- [ ] **Step 4: Implement**

Confirm with `grep -n '\bgt\b' R/runOccJSDM.R` that nothing between line 1055 and `read_coef_prior()` uses `gt`. `sample_GC()` in `update_jSDMcoef()` gets `free = coef_prior$lattrait_free`. The spatial call is left as it is.

- [ ] **Step 5: Run and see them pass, then the grouped tests**

Run: install, then test `split-latent-traits|grouped|axis|sigma|embedding|factor-reparam`
Expected: PASS. A test of a seeded grouped fit that fails on a value is a ruling to record: say which value moved and why the split explains it.

- [ ] **Step 6: Commit**

```bash
git add R tests/testthat
git commit -m "Fit separate latent traits for the measured covariates and the embedding"
```

### Task 4: Nothing else changed

**Files:**
- Create: `dev/simstudy/split-latent-traits-20261201/identity.R`

- [ ] **Step 1: Write `identity.R`**

A copy of `dev/simstudy/sigma-b-move-20261122/identity.R` with its header rewritten and two fixtures added to its three: `grouped_no_embedding`, the binary fixture of `simulate_grouped_fixture(p_meas = 4L, p_emb = 2L)` fitted with `listPriors = list(b_prior = "grouped")`, no `embeddingVars` and all six columns as occupancy covariates, and `fixed_lattrait`, the fixed binary fixture fitted with `n_lattrait = 2L` added to its `listParams`. It saves `B_output`, `A_output` and `C_output` of each.

- [ ] **Step 2: Run it against both libraries and compare**

```bash
for L in lib-base lib; do R_PROFILE_USER=/dev/null Rscript --vanilla dev/simstudy/split-latent-traits-20261201/identity.R --lib $SP/$L --out $SP/identity-$L.rds; done
Rscript -e 'a <- readRDS(file.path(Sys.getenv("SP"), "identity-lib-base.rds")); b <- readRDS(file.path(Sys.getenv("SP"), "identity-lib.rds")); print(mapply(identical, a, b))'
```

Expected: `fixed_binary TRUE`, `grouped_occupancy FALSE`, `grouped_binary FALSE`, `grouped_no_embedding TRUE`, `fixed_lattrait TRUE`. The two FALSE are the fits with an embedding, which now have the split.

- [ ] **Step 3: Run the whole suite**

Run: test `^(?!parallel-chains)` with `perl = TRUE` in the background, and test `^parallel-chains` in the foreground.
Expected: 0 failures. The 6 skips that predate the branch remain.

- [ ] **Step 4: Commit**

```bash
git add dev/simstudy/split-latent-traits-20261201/identity.R
git commit -m "Add the check that fits without an embedding are unchanged by the split"
```

### Task 5: Help and NEWS

**Files:**
- Modify: `R/runOccJSDM.R` (roxygen, the `n_lattrait` item at lines 307 to 311)
- Modify: `R/coef-prior.R` (roxygen, the sentence on blends near line 574)
- Modify: `R/output.R` (roxygen of `returnEmbeddingBlends()`, the `n_blends` parameter)
- Modify: `NEWS.md`, `man/` (by "document")

- [ ] **Step 1: Help**

- `runOccJSDM()`: the `n_lattrait` item is removed from `listParams`. One sentence is added to the description of `listParams`, before its list of items: "The number of latent traits is set by the package: the whole part of the square root of the smaller of the number of species and the number of occupancy design columns. A fit with an embedding sets it for each block, as the grouped-prior page says."
- `grouped-prior`: "The number of blends is `listParams$n_lattrait`, the number of latent traits." becomes "The measured covariates and the embedding each have latent traits of their own, and a species' latent traits for one are not used by the other. Each block gets the whole part of the square root of the smaller of the number of species and the number of that block's columns. The embedding's latent traits are its blends."
- `returnEmbeddingBlends()`: in `n_blends`, "the number of latent traits" becomes "the number of the embedding's latent traits".

- [ ] **Step 2: NEWS**

One bullet at the end of "New features" of the development version:

```
-   Under the grouped prior, a fit with an embedding now gives the measured covariates and the embedding latent traits of their own, each with its own number, set from that block's columns. Before, one set was shared and its number counted the embedding columns, which gave the measured covariates too many. A seeded fit of this kind gives different numbers from the previous development version; every fit without an embedding is unchanged. `n_lattrait` is no longer documented. It still works.
```

- [ ] **Step 3: Document, install, test**

Run: document, install, then test `grouped|split-latent-traits`
Expected: PASS, and `git status` shows under `man/` only the help files of `runOccJSDM`, `grouped-prior` and `returnEmbeddingBlends`.

- [ ] **Step 4: Commit**

```bash
git add R NEWS.md man
git commit -m "Describe the separate latent traits in the help and NEWS"
```

### Task 6: The check on simulated data

**Files:**
- Create: `dev/simstudy/split-latent-traits-20261201/split.R`, `split_summarise.R`, `RECORD.md`

**Interfaces:**
- Consumes: `$SP/lib` (this branch), `$SP/lib-shared` (a03a1b8), and the five result files of the arm `small-gt2` in the folder `small-move`, under `dev/simstudy/results/sigma-b-move-20261122/` of the worktree `sigma-b-move`. That folder is ignored by git and exists only on Doug's laptop.

- [ ] **Step 1: Write `split.R`**

A copy of `dev/simstudy/sigma-b-move-20261122/lattrait.R` with these changes and no others: `--lattrait` also takes `default`, which leaves `n_lattrait` out of `listParams`; the label for it is `split` (`small-split` with `--truth small`); each result also holds `q_meas`, `q_emb` and `dim(A_output)`; the default output folder is `dev/simstudy/results/split-latent-traits-20261201/`; with `--lattrait default` it stops before any fit if the library's `read_coef_prior()` returns no `q_emb`.

- [ ] **Step 2: Write `split_summarise.R`**

`split_summarise.R --new DIR --old DIR --new-prefix P --old-prefix P` prints, for each data set of each arm, the lines that `lattrait_summarise.R` prints for `gt2`, and then per data set the ratio of the root mean squared errors, new over old, for the embedding's contribution and for the measured coefficients.

- [ ] **Step 3: Write the reading rules into `RECORD.md` before any long run**

The record states what is run, on which libraries and seeds, and these rules, with the date they were fixed:

1. Recovery, per truth. The ratio of errors, new over old, for the embedding's contribution and for the measured coefficients. Each reads "no harm" if the ratio is at most 1.10 in at least 4 of the 5 data sets, and "harm" otherwise.
2. Stays, per truth. A kept sweep is low when `sigma_b` is under 0.02, and a stay is long at 500 sweeps or more. "Stays are short" if no chain of the five fits has a long stay, "long stays remain" otherwise. The share of low sweeps is given beside it for both arms, with no reading.
3. Measured coefficients, per truth. A fit fails if any measured coefficient has an R-hat over 1.1 at the first 5,000 kept sweeps. "No worse" if the new arm has at most as many failing fits as the old, "worse" otherwise.

Beside the rules, with no reading: the chain medians of `sigma_b` (truth 0.1), the coverage of the measured coefficients' 95% intervals, the median of `sigma_emb`, and the package's own verdict. The record says plainly that on the first truth the new default gives the measured covariates 2 latent traits against a truth of 4.

- [ ] **Step 4: Short runs**

Run `split.R` with `--nburn 100 --niter 200 --datasets 1 --workers 1` three times: `--lib $SP/lib --lattrait default --truth small --move yes`, the same with `--truth default`, and `--lib $SP/lib-shared --lattrait 4 --truth default --move yes`.
Expected: each saves one file. The first two hold `q_meas` 2 and `q_emb` 6.

- [ ] **Step 5: The three arms, one after the other**

Detached, 5 workers each, power checked and recorded: the two arms with `$SP/lib` and `--lattrait default` (`--truth small`, then `--truth default`), then the control arm with `$SP/lib-shared`, `--lattrait 4 --truth default --move yes`, whose label is `gt4`. Each arm is about 2 to 2.5 hours. The script's checksum is recorded at the start and checked at the end.

- [ ] **Step 6: Read and record**

Run `split_summarise.R` for the small truth (new `small-split`, old `small-move/small-gt2`) and for the first truth (new `split`, old the control arm). Write the readings by the rules, the numbers beside them, what the run does not show, and both summaries in full, into `RECORD.md`. A reading of "harm" or "worse" is reported as that.

- [ ] **Step 7: Commit**

```bash
git add dev/simstudy/split-latent-traits-20261201
git commit -m "Record the check of separate latent traits on simulated data"
```

## After the last task

- A whole-branch review by a fresh reviewer, as the executing skill describes, with the Review Focus list above.
- Report to Doug: the readings, the rulings on existing tests, and the deferred minors. Do not push.
- The pull request, when Doug asks for it: a draft stacked on PR 46, title starting "Grouped prior:". Its description states the rule for the two numbers and asks Alex to correct it if he would choose another, since he has not confirmed it.
- PR 49 is stacked on PR 46 and also edits `R/coef-prior.R`. Bringing this change under it is a later merge, on Doug's say.
- The pinned commit and the model description of version 2 of the validation contract (`claude/validation-contracts`) would need to move before the contract is issued. That is Doug's to say.
- The lessons that set and explain `n_lattrait` (0 and 2 to 6) are not changed. Whether they should stop teaching it is Doug's to say.
