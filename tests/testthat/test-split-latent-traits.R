# Separate latent traits for the measured covariates and the embedding
# (dev/superpowers/specs/2026-12-01-split-latent-traits-design.md).

cols <- function(vars) data.frame(column = vars, variable = vars, kind = "numeric")
m <- function(k) paste0("m", seq_len(k)); e <- function(k) paste0("e", seq_len(k))
rcp <- function(vars, emb, S, gt = 9L, params = list(), priors = list())
  occJSDM:::read_coef_prior(priors, c(list(embeddingVars = emb), params), S, gt, cols(vars))

# A state of the coefficient block with 3 measured and 5 embedding columns, 2
# latent traits for each block, and arbitrary scales.
split_state <- function() {
  S <- 9L; g_b <- 2L
  cp <- rcp(c(m(3), e(5)), e(5), S, params = list(n_lattrait = 2L, n_lattrait_emb = 2L))
  seed_both(3L)
  Tr_b <- cbind(1, rnorm(S))
  A <- matrix(rnorm(S * 4L), S, 4L)
  B <- matrix(rnorm(8L * S), 8L, S)
  lambda <- ifelse(cp$is_emb, runif(8L, 0.3, 1.5), 1)
  sds <- occJSDM:::coef_prior_sds(cp, 0.5, 0.7, lambda, g_b, 8L)
  list(cp = cp, Tr_b = Tr_b, A = A, B = B, lambda = lambda, sds = sds)
}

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

test_that("the axis scale move keeps the zeros of C and its ratio counts only the free entries", {
  # The state of helper-scale-moves.R with separate latent traits: the first
  # responds to the 2 measured columns, the second to the 3 embedding columns.
  # The move multiplies a column of C by r, so its zeros stay zero, and its
  # Jacobian and prior ratio both count the free entries alone, so the
  # acceptance ratio has no count of the rows of C (the design, "The pieces
  # that count latent traits"). The reference replays the move as the test of
  # test-axis-scale-move.R does, with the zeros left out of the target.
  free <- rbind(c(TRUE, TRUE, FALSE, FALSE, FALSE), c(FALSE, FALSE, TRUE, TRUE, TRUE))
  target <- function(x) {
    sd_c <- occJSDM:::coef_prior_sds(x$cp, x$sigma_b, x$sigma_emb, x$lambda, nrow(x$G), ncol(x$X))$c
    axis_move_log_target(x) - sum(dnorm(0, 0, rep(sd_c, each = nrow(x$C))[!free], log = TRUE))
  }
  for (seed in 1:10) {
    x <- axis_move_state(seed)
    R <- t(x$B) - x$Tr_b %*% x$G - x$A %*% x$C
    x$C <- x$C * free; x$cp$lattrait_free <- free; x$cp$q_meas <- 1L; x$cp$q_emb <- 1L
    x$B <- t(x$Tr_b %*% x$G + x$A %*% x$C + R); x$eta <- x$rest + x$X %*% x$B
    emb <- which(x$cp$is_emb)
    seed_both(100L + seed)
    got <- with(x, occJSDM:::axis_scale_move(B, G, C, lambda, X, kappa, Omega, eta, cp, 0.5))
    expect_true(all(got$C[!free] == 0), info = seed)
    seed_both(100L + seed)
    delta <- rnorm(length(emb), 0, 0.5); logu <- log(runif(length(emb)))
    want <- x; log_ratio <- rep(NA_real_, 5L)
    for (j in seq_along(emb)) {
      k <- emb[j]; r <- exp(delta[j]); m <- ncol(x$B) + nrow(x$G) + sum(free[, k])
      prop <- want
      prop$lambda[k] <- want$lambda[k] * r
      prop$G[, k] <- want$G[, k] * r; prop$C[, k] <- want$C[, k] * r
      Rk <- t(want$B) - want$Tr_b %*% want$G - want$A %*% want$C
      Rk[, k] <- Rk[, k] * r
      prop$B <- t(want$Tr_b %*% prop$G + want$A %*% prop$C + Rk)
      log_ratio[k] <- target(prop) - target(want) + m * delta[j]
      if (logu[j] < log_ratio[k]) want <- prop
    }
    expect_equal(got$log_ratio, log_ratio, tolerance = 1e-8, info = seed)
    expect_equal(got[c("B", "G", "C", "lambda")], want[c("B", "G", "C", "lambda")], info = seed)
  }
})
