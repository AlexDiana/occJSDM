# Curved responses along axes in embedding space (R/embedding-curves.R and the
# curve parts of R/coef-prior.R).

curve_state <- function(seed = 1L, n = 30L, S = 6L) {
  set.seed(seed); gb <- 2L; gt <- 2L
  # 2 measured, 3 embedding, 2 curve columns of one axis, 1 of another
  is_emb <- c(FALSE, FALSE, TRUE, TRUE, TRUE, FALSE, FALSE, FALSE)
  is_curve <- c(rep(FALSE, 5), TRUE, TRUE, TRUE)
  p <- length(is_emb)
  cp <- list(type = "grouped", is_emb = is_emb, sigma_b_scale = 1, sigma_emb_scale = 1,
             axis_scale = 0.3, c_base = ifelse(is_emb | is_curve, 1 / sqrt(gt), 1),
             is_curve = is_curve, curve_axis = c(rep(NA, 5), 1L, 1L, 2L),
             curve_axes = c("a", "b"), curve_scale = 0.2)
  lambda <- c(1, 1, 0.5, 0.05, 0.9, 0.3, 0.3, 0.1)
  sigma_b <- 0.7; sigma_emb <- 0.4
  sds <- occJSDM:::coef_prior_sds(cp, sigma_b, sigma_emb, lambda, gb, p)
  X <- matrix(rnorm(n * p), n, p)
  Tr_b <- cbind(1, rnorm(S)); A <- matrix(rnorm(S * gt), S, gt)
  G <- matrix(rnorm(gb * p), gb, p) * sds$g
  C <- matrix(rnorm(gt * p), gt, p) * rep(sds$c, each = gt)
  R <- matrix(rnorm(S * p), S, p) * rep(sds$b, each = S)
  B <- t(Tr_b %*% G + A %*% C + R)
  rest <- matrix(rnorm(n * S, sd = 0.5), n, S)
  list(cp = cp, lambda = lambda, sigma_b = sigma_b, sigma_emb = sigma_emb, X = X,
       Tr_b = Tr_b, A = A, G = G, C = C, B = B, rest = rest, eta = rest + X %*% B,
       kappa = matrix(rbinom(n * S, 1, 0.4) - 0.5, n, S),
       Omega = matrix(rexp(n * S) / 4, n, S))
}

# The log target, as axis_move_log_target() but with each curve axis's scale
# counted once, with its half-Cauchy prior expressed on the log scale.
curve_log_target <- function(x) {
  S <- ncol(x$B); gt <- nrow(x$C); emb <- which(x$cp$is_emb)
  sds <- occJSDM:::coef_prior_sds(x$cp, x$sigma_b, x$sigma_emb, x$lambda, nrow(x$G), ncol(x$X))
  R <- t(x$B) - x$Tr_b %*% x$G - x$A %*% x$C
  eta <- x$rest + x$X %*% x$B
  tau <- x$lambda[vapply(occJSDM:::coef_curve_blocks(x$cp), `[`, integer(1), 1L)]
  sum(dnorm(R, 0, rep(sds$b, each = S), log = TRUE)) +
    sum(dnorm(x$G, 0, sds$g, log = TRUE)) +
    sum(dnorm(x$C, 0, rep(sds$c, each = gt), log = TRUE)) +
    sum(dcauchy(x$lambda[emb], 0, x$cp$axis_scale, log = TRUE) + log(x$lambda[emb])) +
    sum(dcauchy(tau, 0, x$cp$curve_scale, log = TRUE) + log(tau)) +
    sum(x$kappa * eta - x$Omega * eta^2 / 2)
}

test_that("the curve basis is orthogonal to the intercept and the design, with unit sd", {
  set.seed(2); n <- 80
  X <- matrix(rnorm(n * 5), n, 5)
  z <- drop(X %*% rnorm(5))                     # an axis inside the design's span
  cb <- occJSDM:::curve_basis(z, X, df = 4L, name = "g1")
  expect_true(cb$kept >= 1L && cb$kept <= 3L)   # the straight line in z is removed
  expect_lt(max(abs(crossprod(cbind(1, X), cb$D))), 1e-8)
  expect_equal(unname(apply(cb$D, 2, sd)), rep(1, cb$kept), tolerance = 1e-10)
  expect_lt(max(abs(crossprod(cb$D) / (n - 1) - diag(cb$kept))), 1e-10)
  expect_identical(colnames(cb$D), paste0("curve.g1.", seq_len(cb$kept)))
  # rebuilt from its record
  Bz <- splines::ns(z, knots = cb$knots, Boundary.knots = cb$boundary)
  expect_equal(unclass(Bz)[, 1:4] %*% cb$W - cbind(1, X) %*% cb$gamma %*% cb$W, cb$D,
               ignore_attr = TRUE, tolerance = 1e-8)
})

test_that("the curve basis is refused when the design already spans the sites", {
  set.seed(3); n <- 12
  X <- matrix(rnorm(n * (n - 1)), n, n - 1)
  expect_error(occJSDM:::curve_basis(rnorm(n), X, df = 4L, name = "g1"),
               "nothing is left of the curve basis")
})

test_that("axes are matched to the fitted sites by name, never by row order", {
  ax <- data.frame(Site = c("c", "a", "b", "d"), g1 = c(3, 1, 2, 4), g2 = c(1, 5, 2, 8))
  m <- occJSDM:::curve_axes_matrix(ax, c("a", "b", "c", "d"))
  expect_equal(unname(m[, "g1"]), c(1, 2, 3, 4))
  expect_identical(rownames(m), c("a", "b", "c", "d"))
  mm <- as.matrix(ax[, -1]); rownames(mm) <- ax$Site
  expect_equal(occJSDM:::curve_axes_matrix(mm, c("a", "b", "c", "d")), m)
  expect_error(occJSDM:::curve_axes_matrix(ax, c("a", "e")), "no row for 1 fitted site")
  expect_error(occJSDM:::curve_axes_matrix(unname(mm), letters[1:4]), "name its sites")
  expect_error(occJSDM:::curve_axes_matrix(data.frame(Site = letters[1:4], g = c(1, 1, 2, 2)),
                                           letters[1:4]), "at least 4 distinct")
})

test_that("read_coef_prior gives curve columns a group, an axis and a default scale", {
  columns <- data.frame(column = c("m1", "e1", "e2", "curve.g.1", "curve.g.2"),
                        variable = c("m1", "e1", "e2", "g", "g"),
                        kind = c("numeric", "numeric", "numeric", "curve", "curve"))
  cp <- occJSDM:::read_coef_prior(list(), list(embeddingVars = c("e1", "e2")), S = 5, gt = 2,
                                  columns)
  expect_identical(cp$is_emb, c(FALSE, TRUE, TRUE, FALSE, FALSE))
  expect_identical(cp$is_curve, c(FALSE, FALSE, FALSE, TRUE, TRUE))
  expect_identical(cp$curve_axis, c(NA, NA, NA, 1L, 1L))
  expect_equal(cp$curve_scale, 0.4 / sqrt(3 * 2))
  expect_equal(cp$c_base, c(1, rep(1 / sqrt(2), 4)))
  expect_identical(unname(occJSDM:::coef_prior_groups(cp, columns)),
                   c("measured", "embedding", "embedding", "curve", "curve"))
  expect_identical(occJSDM:::coef_is_measured(cp), c(TRUE, FALSE, FALSE, FALSE, FALSE))
  cp2 <- occJSDM:::read_coef_prior(list(curve_scale = 0.5), list(embeddingVars = c("e1", "e2")),
                                   S = 5, gt = 2, columns)
  expect_equal(cp2$curve_scale, 0.5)
  no_curve <- columns[1:3, ]
  expect_error(occJSDM:::read_coef_prior(list(curve_scale = 0.5), list(embeddingVars = c("e1", "e2")),
                                         S = 5, gt = 2, no_curve), "curve_scale requires embeddingCurves")
  # a fit without curves gets no curve fields
  expect_null(occJSDM:::read_coef_prior(list(), list(embeddingVars = c("e1", "e2")), S = 5, gt = 2,
                                        no_curve)$is_curve)
})

test_that("a curve column's prior sd is its axis scale, with no group scale", {
  x <- curve_state()
  sds <- occJSDM:::coef_prior_sds(x$cp, x$sigma_b, x$sigma_emb, x$lambda, 2L, 8L)
  expect_equal(sds$b[6:8], x$lambda[6:8])
  expect_equal(sds$b[1:2], x$sigma_b * x$lambda[1:2])
  expect_equal(sds$b[3:5], x$sigma_emb * x$lambda[3:5])
  expect_equal(sds$c[6:8], x$lambda[6:8] / sqrt(2))
})

test_that("the scale draws give each curve axis one shared scale and leave fits without curves unchanged", {
  x <- curve_state()
  R <- t(x$B) - x$Tr_b %*% x$G - x$A %*% x$C
  set.seed(5)
  out <- occJSDM:::sample_coef_scales(R, x$G, x$C, x$cp, x$sigma_b, x$sigma_emb, x$lambda)
  expect_equal(out$lambda[6], out$lambda[7])
  expect_false(out$lambda[6] == x$lambda[6])
  expect_false(out$lambda[8] == x$lambda[8])
  # the same state with the curve columns read as measured-free and absent:
  # dropping the curve fields gives exactly the draws of the other scales
  # made before the curve draws
  cp0 <- x$cp[setdiff(names(x$cp), c("is_curve", "curve_axis", "curve_axes", "curve_scale"))]
  cp0$is_emb <- x$cp$is_emb[1:5]; cp0$c_base <- x$cp$c_base[1:5]
  set.seed(5)
  out0 <- occJSDM:::sample_coef_scales(R[, 1:5], x$G[, 1:5], x$C[, 1:5], cp0, x$sigma_b,
                                       x$sigma_emb, x$lambda[1:5])
  expect_equal(out$sigma_b, out0$sigma_b)
  expect_equal(out$sigma_emb, out0$sigma_emb)
  expect_equal(out$lambda[1:5], out0$lambda)
})

test_that("the curve scale move accepts on the exact ratio of the target density", {
  for (seed in 1:3) {
    x <- curve_state(seed)
    step <- c(0.7, 1.1)
    set.seed(10 + seed)
    mv <- occJSDM:::curve_scale_move(x$B, x$G, x$C, x$lambda, x$X, x$kappa, x$Omega, x$eta,
                                     x$cp, step)
    set.seed(10 + seed); delta <- rnorm(2, 0, step)
    y <- x
    for (t in 1:2) {
      J <- which(x$cp$curve_axis == t)
      z <- y; r <- exp(delta[t])
      z$B[J, ] <- z$B[J, ] * r; z$G[, J] <- z$G[, J] * r; z$C[, J] <- z$C[, J] * r
      z$lambda[J] <- z$lambda[J] * r
      z$eta <- z$rest + z$X %*% z$B
      # the target's change, plus the log Jacobian of scaling m numbers by r
      m <- length(J) * (ncol(x$B) + nrow(x$G) + nrow(x$C))
      expected <- curve_log_target(z) - curve_log_target(y) + m * delta[t]
      expect_equal(mv$log_ratio[t], expected, tolerance = 1e-8)
      if (mv$accepted[t]) y <- z
    }
    expect_equal(mv$B, y$B); expect_equal(mv$lambda, y$lambda)
    expect_equal(mv$eta, x$rest + x$X %*% mv$B, tolerance = 1e-10)
  }
})

test_that("the curve scale move draws nothing without curve axes", {
  x <- curve_state()
  cp0 <- x$cp; cp0$is_curve <- NULL
  set.seed(9); before <- .Random.seed
  mv <- occJSDM:::curve_scale_move(x$B, x$G, x$C, x$lambda, x$X, x$kappa, x$Omega, x$eta, cp0,
                                   numeric(0))
  expect_identical(.Random.seed, before)
  expect_identical(mv$B, x$B); expect_length(mv$accepted, 0L)
})

test_that("a grouped binary fit with embeddingCurves runs and returns its curves", {
  sim <- simulate_grouped_fixture(n = 70L, S = 8L, p_emb = 6L, seed = 4L)
  dat <- sim$data_list
  ax <- cbind(g1 = drop(as.matrix(dat$info[, dat$embeddingVars]) %*% seq(-1, 1, length.out = 6)))
  rownames(ax) <- seq_len(nrow(ax))
  set.seed(1)
  fit <- suppressMessages(suppressWarnings(runOccJSDM(dat,
    listParams = list(n_factors = 1L, embeddingVars = dat$embeddingVars,
                      embeddingCurves = list(axes = ax, df = 4)),
    occCovariates = grouped_occ_covariates(dat), MCMCparams = FIXTURE_MCMC)))
  grp <- fit$infos$covariate_group
  expect_true(any(grp == "curve"))
  expect_identical(names(grp)[grp == "curve"][1], "curve.g1.1")
  k <- sum(grp == "curve")
  jo <- fit$results_output$jsdm_output
  expect_equal(dim(jo$curvescale_output), c(1L, FIXTURE_MCMC$niter, FIXTURE_MCMC$nchain))
  expect_true(all(is.finite(jo$curvescale_output)) && all(jo$curvescale_output > 0))
  expect_equal(dim(jo$lambda_output)[1], length(dat$embeddingVars))
  expect_equal(ncol(fit$X_psi), length(grouped_occ_covariates(dat)) + k)
  expect_identical(rownames(fit$infos$axis_move$curve_acceptance), "g1")
  cu <- returnEmbeddingCurves(fit, n_grid = 10L)
  expect_identical(names(cu), "g1")
  expect_equal(nrow(cu$g1$size), 8L)
  expect_equal(nrow(cu$g1$curve), 10L * 9L)
  expect_equal(dim(cu$g1$departure), c(70L, 8L))
  expect_true(all(cu$g1$size$lower <= cu$g1$size$upper))
  conv <- returnGroupedConvergence(fit)
  expect_true("rhat_curve" %in% conv$checks$check)
  expect_s3_class(plotEmbeddingCurves(fit, curves = cu), "ggplot")
  # prediction at new sites: the curve columns are rebuilt from the axis, and
  # at the fitted sites they are exactly the fitted ones
  expect_error(predictNewSites(fit, X_psi = dat$info, verbose = FALSE), "curveAxes")
  X_lin <- occJSDM:::transform_new_covariates(dat$info, fit$infos$list_X_psi_mat, TRUE)
  D_new <- occJSDM:::curve_columns_new(fit, X_lin, ax)
  expect_equal(unname(D_new), unname(fit$X_psi[, grp == "curve", drop = FALSE]), tolerance = 1e-10)
  expect_identical(colnames(D_new), names(grp)[grp == "curve"])
  pr <- predictNewSites(fit, X_psi = dat$info[1:5, ], curveAxes = ax[1:5, , drop = FALSE],
                        useBiotic = FALSE, verbose = FALSE)
  expect_true(all(is.finite(pr)))
  expect_error(predictNewSites(fit, X_psi = dat$info[1:5, ], curveAxes = ax, verbose = FALSE),
               "one row per new site")
  expect_error(predictNewSites(fit, X_psi = dat$info[1:5, ], curveAxes = cbind(g2 = 1:5),
                               verbose = FALSE), "no column for axis g1")
})

test_that("embeddingCurves needs embeddingVars and well-formed settings", {
  sim <- simulate_grouped_fixture(n = 40L, S = 6L, p_emb = 4L, seed = 5L)
  dat <- sim$data_list
  ax <- cbind(g1 = rnorm(40)); rownames(ax) <- seq_len(40)
  meas <- setdiff(grouped_occ_covariates(dat), dat$embeddingVars)
  expect_error(suppressMessages(runOccJSDM(dat, listParams = list(embeddingCurves = list(axes = ax)),
    occCovariates = meas, MCMCparams = FIXTURE_MCMC)), "requires embeddingVars")
  expect_error(suppressMessages(runOccJSDM(dat,
    listParams = list(embeddingVars = dat$embeddingVars, embeddingCurves = list(axes = ax, df = 1)),
    occCovariates = grouped_occ_covariates(dat), MCMCparams = FIXTURE_MCMC)), "df must be")
  expect_error(suppressMessages(runOccJSDM(dat,
    listParams = list(embeddingVars = dat$embeddingVars, embeddingCurves = list(axes = ax, from = 1)),
    occCovariates = grouped_occ_covariates(dat), MCMCparams = FIXTURE_MCMC)), "unknown embeddingCurves")
})
