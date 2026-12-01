# Separate latent traits for the measured covariates and the embedding
# (dev/superpowers/specs/2026-12-01-split-latent-traits-design.md).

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
