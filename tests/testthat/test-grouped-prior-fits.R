test_that("a grouped binary fit returns the new scales with the right shapes", {
  sim <- simulate_grouped_fixture(p_meas = 2L, p_emb = 8L, S = 12L)
  fit <- fit_grouped(sim)
  jo <- fit$results_output$jsdm_output; mc <- fit$infos$MCMCparams
  expect_identical(unname(fit$infos$covariate_group), rep(c("measured", "embedding"), c(2L, 8L)))
  expect_identical(fit$infos$coef_prior$type, "grouped")
  expect_identical(dim(jo$lambda_output), c(8L, as.integer(mc$niter), as.integer(mc$nchain)))
  expect_identical(dimnames(jo$lambda_output)[[1]], names(fit$infos$covariate_group)[3:10])
  expect_identical(dim(jo$sigmaemb_output), dim(jo$sigmab_output))
  expect_identical(dim(jo$G_output)[1], ncol(sim$data_list$traits) + 1L)
  for (nm in c("lambda_output", "sigmaemb_output", "sigmab_output", "B_output"))
    expect_true(all(is.finite(jo[[nm]])), info = nm)
  expect_true(all(jo$lambda_output > 0) && all(jo$sigmaemb_output > 0))
  # The scales are redrawn every sweep and the draws are stored. If the grouped
  # update were skipped, or its results dropped, every scale would sit at its
  # starting value: 1 for sigma_b, sigma_emb_scale for sigma_emb and axis_scale
  # for each embedding column's covariate scale.
  cp <- fit$infos$coef_prior
  distinct <- function(x) length(unique(as.vector(x)))
  for (k in seq_len(nrow(jo$lambda_output)))
    expect_gt(distinct(jo$lambda_output[k, , 1]), 10L, label = rownames(jo$lambda_output)[k])
  expect_gt(distinct(jo$sigmaemb_output[, 1]), 10L)
  expect_gt(distinct(jo$sigmab_output[, 1]), 10L)
  expect_false(all(jo$lambda_output == cp$axis_scale))
  expect_false(all(jo$sigmaemb_output == cp$sigma_emb_scale))
  expect_false(all(jo$sigmab_output == 1))
})

test_that("a grouped fit with no embedding columns learns only the measured scale", {
  sim <- simulate_grouped_fixture(p_meas = 2L, p_emb = 8L, S = 12L)
  fit <- fit_grouped(sim, embedding = FALSE)
  jo <- fit$results_output$jsdm_output
  expect_null(jo$lambda_output); expect_null(jo$sigmaemb_output)
  expect_true(all(fit$infos$covariate_group == "measured"))
})

test_that("a fixed fit has none of the new elements", {
  sim <- simulate_grouped_fixture(p_meas = 2L, p_emb = 8L, S = 12L)
  fit <- fit_grouped(sim, priors = list(), embedding = FALSE)
  expect_identical(fit$infos$coef_prior, list(type = "fixed"))
  expect_null(fit$results_output$jsdm_output$lambda_output)
  expect_identical(dim(fit$results_output$jsdm_output$G_output)[1], ncol(sim$data_list$traits))
})

test_that("bad embedding inputs stop before sampling", {
  sim <- simulate_grouped_fixture(p_meas = 2L, p_emb = 8L, S = 12L)
  sim$data_list$info$X_emb.3 <- 1
  expect_error(fit_grouped(sim), "embeddingVars columns must vary across sites: X_emb.3")
  sim2 <- simulate_grouped_fixture(p_meas = 2L, p_emb = 8L, S = 12L)
  expect_error(fit_grouped(sim2, params = list(splineVars = "X_emb.1")),
               "embeddingVars must be numeric covariates without splines: X_emb.1")
})

# Splines and an embedding combine when splineVars names only measured
# covariates: the basis columns are measured columns, sharing sigma_b with
# the linear ones, and the embedding columns stay linear with their own scales.
test_that("a grouped fit takes splines on its measured covariates", {
  sim <- simulate_grouped_fixture(p_meas = 2L, p_emb = 8L, S = 12L)
  occ <- grouped_occ_covariates(sim$data_list)
  splined <- occ[1]
  set.seed(45)
  fit <- fit_grouped(sim, params = list(splineVars = splined))
  jo <- fit$results_output$jsdm_output; mc <- fit$infos$MCMCparams
  group <- fit$infos$covariate_group
  basis <- paste0(splined, "_s", 1:5)
  expect_identical(names(group), c(basis, occ[2], sim$data_list$embeddingVars))
  expect_identical(unname(group), rep(c("measured", "embedding"), c(6L, 8L)))
  expect_identical(dim(jo$B_output)[1], 14L)
  expect_identical(dim(jo$lambda_output), c(8L, as.integer(mc$niter), as.integer(mc$nchain)))
  expect_identical(dimnames(jo$lambda_output)[[1]], sim$data_list$embeddingVars)
  for (nm in c("lambda_output", "sigmaemb_output", "sigmab_output", "B_output"))
    expect_true(all(is.finite(jo[[nm]])), info = nm)
  # The response curve of the splined covariate is built from its basis.
  curve <- returnCovariateEffect(fit, splined, idx_species = 1)
  expect_identical(nrow(curve), 200L)
  expect_true(all(is.finite(as.matrix(curve[, c("median", "lower", "upper")]))))
  expect_identical(returnCovariateScales(fit)$scale[1], "measured group")
  expect_true(returnGroupedConvergence(fit)$verdict %in% c("ok", "review"))
})

test_that("a grouped fit runs on parallel chains", {
  # The chain workers read the prior, the trait matrix of the covariate side
  # and the starting scales from the setup list, and return the new draws for
  # runOccJSDM() to merge chain by chain. Fit identity across ncores is
  # test-parallel-chains.R's business and needs a reference BLAS.
  skip_on_cran()
  sim <- simulate_grouped_fixture(p_meas = 2L, p_emb = 8L, S = 12L)
  set.seed(44)
  fit <- fit_grouped(sim, MCMCparams = list(nchain = 2L, nburn = 5L, niter = 6L,
                                            nthin = 1L, ncores = 2L))
  expect_identical(fit$infos$execution$workers, 2L)
  jo <- fit$results_output$jsdm_output
  expect_identical(dim(jo$lambda_output), c(8L, 6L, 2L))
  expect_identical(dim(jo$sigmaemb_output), c(6L, 2L))
  expect_true(all(is.finite(jo$lambda_output)) && all(is.finite(jo$sigmaemb_output)))
  expect_false(identical(jo$lambda_output[, , 1], jo$lambda_output[, , 2]))
})

test_that("the design columns record the covariate and kind each came from", {
  set.seed(5)
  df <- data.frame(a = rnorm(60), s = rnorm(60), f = factor(rep(c("x", "y", "z"), 20)),
                   few = rep(c(0, 1), 30), b = rnorm(60))
  built <- suppressMessages(occJSDM:::create_covariates_matrix(df, spline_vars = c("s", "few"),
                                                               remove_intercept = TRUE))
  got <- occJSDM:::occ_design_columns(built$X, built$list_matrix, built$X0)
  expect_identical(got$column, colnames(built$X))
  expect_identical(got$variable, rep(c("a", "s", "f", "few", "b"), c(1L, 5L, 2L, 1L, 1L)))
  # `few` was asked for as a spline and fell back to a linear term: still a spline.
  expect_identical(got$kind, rep(c("numeric", "spline", "factor", "spline", "numeric"),
                                 c(1L, 5L, 2L, 1L, 1L)))
  all_splines <- occJSDM:::create_covariates_matrix(df[c("a", "b")], spline_vars = TRUE,
                                                    remove_intercept = TRUE)
  expect_identical(occJSDM:::occ_design_columns(all_splines$X, all_splines$list_matrix,
                                                all_splines$X0)$kind, rep("spline", 10L))
  none <- occJSDM:::occ_design_columns(matrix(0, 60, 0), NULL, NULL)
  expect_identical(dim(none), c(0L, 3L))
  expect_error(occJSDM:::occ_design_columns(built$X[, -1], built$list_matrix, built$X0),
               "could not be matched")

  # A factor or a spline named as an embedding is rejected by the fit.
  sim <- simulate_grouped_fixture(p_meas = 2L, p_emb = 8L, S = 12L)
  sim$data_list$info$X_emb.2 <- ifelse(sim$data_list$info$X_emb.2 > 0, "high", "low")
  expect_error(fit_grouped(sim), "embeddingVars must be numeric covariates without splines: X_emb.2")
  sim <- simulate_grouped_fixture(p_meas = 2L, p_emb = 8L, S = 12L)
  expect_error(fit_grouped(sim, params = list(splineVars = TRUE)),
               "embeddingVars must be numeric covariates without splines")
})

test_that("the starting scales leave measured columns at exactly 1", {
  cp <- occJSDM:::read_coef_prior(list(), list(embeddingVars = c("e1", "e2")), 10L, 2L,
    data.frame(column = c("m1", "e1", "e2"), variable = c("m1", "e1", "e2"), kind = "numeric"))
  expect_identical(occJSDM:::coef_scales_start(cp, 3L),
                   list(sigma_emb = 1, lambda = c(1, 0.7 / 2, 0.7 / 2)))   # the default, 0.7 / K
  expect_identical(occJSDM:::coef_scales_start(cp, 3L)$lambda[2:3], rep(cp$axis_scale, 2))
  expect_identical(occJSDM:::coef_scales_start(list(type = "fixed"), 3L),
                   list(sigma_emb = NA_real_, lambda = c(1, 1, 1)))
  expect_identical(occJSDM:::coef_prior_groups(list(type = "fixed"),
                     data.frame(column = character(0))), stats::setNames(character(0), character(0)))
})

test_that("a chain starts with C at its prior scale, so the first scale draw agrees with the start", {
  # The first scale draw treats the starting C as a draw from its prior. Were
  # the embedding columns of C to start at 1, the term sum(C[, k]^2) / c_base^2
  # would be about gt * gt and would throw every axis scale to about
  # gt / sqrt(S + g_b + gt) in the first sweep, whatever axis_scale is.
  sim <- simulate_grouped_fixture(p_meas = 2L, p_emb = 8L, S = 12L, gt = 4L)
  # The values checked are the first scale draw itself, taken from
  # sample_coef_scales() inside the first sweep of each chain. They used to be
  # read from the fit's first stored draw, which was the same thing until the
  # scale-expansion moves (R/coef-prior.R) were added: in a grouped binary fit
  # the stored axis scale is now the draw times the factor of an accepted
  # move, and a move of a factor 3.2 is not rare (a proposal 2.3 standard
  # deviations out at the starting step of 0.5).
  first_draws <- list()
  original_scales <- occJSDM:::sample_coef_scales
  update <- occJSDM:::update_jSDMcoef
  update_env <- new.env(parent = environment(update))
  update_env$sample_coef_scales <- function(...) {
    out <- original_scales(...)
    first_draws[[length(first_draws) + 1L]] <<- out$lambda
    out
  }
  environment(update) <- update_env
  local_mocked_bindings(update_jSDMcoef = update, .package = "occJSDM")
  set.seed(71)
  # Four kept sweeps and no burn-in: only the first sweep is used, and the
  # convergence diagnostics cannot be computed from a single draw.
  # The embedding's own latent traits are the ones that reach its columns, so
  # they are the number that matters here: 4, as the whole fit had before the
  # measured covariates and the embedding had latent traits of their own.
  fit <- fit_grouped(sim, params = list(n_lattrait_emb = 4L),
                     MCMCparams = list(nchain = 2L, nburn = 0L, niter = 4L, nthin = 1L))
  jo <- fit$results_output$jsdm_output; cp <- fit$infos$coef_prior
  S <- dim(jo$A_output)[1]; gt <- cp$q_emb; g_b <- dim(jo$G_output)[1]
  expect_identical(c(S, gt, g_b), c(12L, 4L, 3L))
  thrown <- gt / sqrt(S + g_b + gt)             # 0.918: where a start at ones puts them
  expect_equal(cp$axis_scale, 0.7 / 8)          # 0.0875: where they start
  # The bound is the geometric mean of the two, 0.283: 3.2 times the start and
  # 3.2 times below the thrown value. With C started at its prior scale the
  # sixteen first-sweep values are 0.050 to 0.107; with C started at ones they
  # were 0.80 to 1.11. A first-sweep axis scale is sqrt(rate / Gamma(10, 1)),
  # and the rate here is about 8 times the squared starting value. To pass the
  # bound the Gamma variate would have to fall below 0.77, which has
  # probability 1e-8, or 5e-6 were the rate twice as large. The fit is also
  # seeded, so on one machine the outcome is fixed.
  expect_identical(length(first_draws), 8L)             # 2 chains of 4 sweeps, one after the other
  first <- cbind(first_draws[[1]][cp$is_emb], first_draws[[5]][cp$is_emb])
  expect_identical(dim(first), c(8L, 2L))
  expect_lt(max(first), sqrt(cp$axis_scale * thrown))
  # Nor thrown the other way, by the same factor of 3.2 below the start (the
  # Gamma variate would have to exceed 85, or 42 at half the rate: below 1e-9).
  expect_gt(min(first), cp$axis_scale^2 / sqrt(cp$axis_scale * thrown))

  # The starting C itself. The measured covariates and the embedding have 4
  # latent traits each, and each block starts at the chain's usual start
  # within its own latent traits and columns: ones on and above the block's
  # diagonal, zeros below it and zeros between the blocks.
  cols <- data.frame(column = c(paste0("m", 1:4), paste0("e", 1:3)),
                     variable = c(paste0("m", 1:4), paste0("e", 1:3)), kind = "numeric")
  cp7 <- occJSDM:::read_coef_prior(list(), list(embeddingVars = paste0("e", 1:3), n_lattrait = 4L,
                                                n_lattrait_emb = 4L), 10L, 4L, cols)
  pattern <- matrix(1, 8L, 7L); pattern[lower.tri(pattern)] <- 0   # the chain's usual start
  block <- matrix(1, 4L, 4L); block[lower.tri(block)] <- 0
  lambda <- occJSDM:::coef_scales_start(cp7, 7L)$lambda
  C <- occJSDM:::coef_C_start(cp7, pattern, lambda)
  expect_identical(C[1:4, 1:4], block)                          # measured columns: no scaling
  expect_true(all(C[1:4, 4] == 1))
  expect_true(all(C[5:8, 1:4] == 0) && all(C[1:4, 5:7] == 0))   # nothing between the blocks
  expect_equal(C[5:8, 5:7], block[, 1:3] * (1 / sqrt(4)) * (0.7 / 3))
  expect_identical(C[5:8, 5:7], block[, 1:3] * matrix(cp7$c_base[5:7] * cp7$axis_scale, 4L, 3L, byrow = TRUE))
  # The blocks follow the embedding columns, not their position.
  cp_first <- cp7; cp_first$is_emb <- rev(cp7$is_emb); cp_first$c_base <- rev(cp7$c_base)
  cp_first$lattrait_free <- cp7$lattrait_free[, 7:1]
  C_first <- occJSDM:::coef_C_start(cp_first, pattern, rev(lambda))
  expect_identical(C_first[5:8, 1:3], block[, 1:3] * cp7$c_base[5] * cp7$axis_scale)
  expect_identical(C_first[1:4, 4:7], block)
  # The fixed prior, and the grouped prior with no embedding, start as before.
  shared <- pattern[1:4, ]
  expect_identical(occJSDM:::coef_C_start(list(type = "fixed"), shared, rep(1, 7)), shared)
  none <- occJSDM:::read_coef_prior(list(b_prior = "grouped"), list(), 10L, 4L, cols)
  expect_identical(occJSDM:::coef_C_start(none, shared, rep(1, 7)), shared)
  cp0 <- occJSDM:::read_coef_prior(list(), list(embeddingVars = paste0("e", 1:3), n_lattrait = 0L,
                                                n_lattrait_emb = 0L), 10L, 4L, cols)
  expect_identical(occJSDM:::coef_C_start(cp0, pattern[0, , drop = FALSE], lambda),
                   pattern[0, , drop = FALSE])                  # no latent traits
})

test_that("the prior standard deviations are checked before they reach the draws", {
  msg <- "must be 2 finite positive numbers"
  expect_null(occJSDM:::check_coef_sds(c(1, 0.5), 2L))
  expect_null(occJSDM:::check_coef_sds(numeric(0), 0L))
  for (bad in list(NULL, 1, c(1, 1, 1), c(1, NA), c(1, Inf), c(1, 0), c(1, -1), c("1", "1")))
    expect_error(occJSDM:::check_coef_sds(bad, 2L), msg)

  # A sampler state without them stops in R, not inside the C++ draw.
  original_update <- occJSDM:::update_jSDMcoef
  local_mocked_bindings(update_jSDMcoef = function(list_data, list_params, ...) {
    list_params["sigma_b"] <- list(NULL)   # kept as an element: `$` would match sigma_bs
    original_update(list_data, list_params, ...)
  }, .package = "occJSDM")
  sim <- simulate_grouped_fixture(p_meas = 2L, p_emb = 8L, S = 12L)
  expect_error(fit_grouped(sim, priors = list(), embedding = FALSE), "must be 10 finite positive numbers")
})

grouped_fit <- function() cached_fixture("grouped_binary", function()
  fit_grouped(simulate_grouped_fixture(p_meas = 2L, p_emb = 8L, S = 12L)))

test_that("the scale and community accessors return one row per quantity", {
  fit <- grouped_fit()
  sc <- returnCovariateScales(fit)
  expect_identical(names(sc), c("scale", "covariate", "mean", "lower", "median", "upper"))
  expect_identical(sc$scale, c("measured group", "embedding leftover", rep("axis", 8)))
  expect_identical(sc$covariate[3:10], names(fit$infos$covariate_group)[3:10])
  expect_true(all(sc$lower <= sc$median & sc$median <= sc$upper))
  cr <- returnCommunityResponse(fit)
  expect_identical(cr$covariate, names(fit$infos$covariate_group))
  expect_identical(cr$group, unname(fit$infos$covariate_group))
  # The community-average response is row 1 of G_output.
  G1 <- matrix(fit$results_output$jsdm_output$G_output[1, , , ], nrow = nrow(cr))
  expect_equal(cr$mean, rowMeans(G1))
  expect_equal(cr$median, apply(G1, 1, stats::median))
  expect_equal(cr$lower, apply(G1, 1, stats::quantile, probs = .025, names = FALSE))
  # And not a trait row: the means of row 2 differ.
  expect_false(isTRUE(all.equal(cr$mean, rowMeans(matrix(
    fit$results_output$jsdm_output$G_output[2, , , ], nrow = nrow(cr))))))
  # The scales are summaries of the stored draws.
  jo <- fit$results_output$jsdm_output
  expect_equal(sc$median[1:2], c(stats::median(jo$sigmab_output), stats::median(jo$sigmaemb_output)))
  expect_equal(sc$mean[3:10], unname(apply(jo$lambda_output, 1, mean)))
})

test_that("blends are sign-fixed and reproduce the low-rank part", {
  fit <- grouped_fit(); bl <- returnEmbeddingBlends(fit, n_blends = 2L)
  expect_identical(dim(bl$weights), c(8L, 2L))
  expect_identical(nrow(bl$site_scores), nrow(fit$X_psi))
  expect_true(all(apply(bl$weights, 2, function(v) v[which.max(abs(v))]) > 0))
  expect_error(returnEmbeddingBlends(fit, n_blends = 99L), "n_blends cannot exceed the number of latent traits")
})

test_that("the embedding share is not negative", {
  # Not bounded by 1 since the review of 1 December 2026: the share is of the
  # whole contribution's variance, which the two blocks can partly cancel.
  sh <- returnEmbeddingShare(grouped_fit())
  expect_identical(nrow(sh), 12L)
  expect_true(all(sh$mean >= 0 & sh$lower >= 0))
})

test_that("the embedding share is v_e over the whole contribution's variance", {
  # By hand for two species: for every draw, the variance across sites of the
  # embedding columns times their coefficients, over the variance of all the
  # columns times theirs; and the overlap, the part of that variance that is
  # neither block's own.
  fit <- grouped_fit(); sh <- returnEmbeddingShare(fit)
  B <- fit$results_output$jsdm_output$B_output; X <- fit$X_psi
  e <- fit$infos$coef_prior$is_emb
  expect_identical(c(sum(e), sum(!e)), c(8L, 2L))
  for (s in c(1L, 7L)) {
    parts <- apply(matrix(B[, s, , ], nrow = nrow(B)), 2, function(b) {
      v_e <- stats::var(as.vector(X[, e, drop = FALSE] %*% b[e]))
      v_m <- stats::var(as.vector(X[, !e, drop = FALSE] %*% b[!e]))
      v_t <- stats::var(as.vector(X %*% b))
      c(v_e / v_t, (v_t - v_e - v_m) / v_t)
    })
    share <- parts[1, ]
    expect_equal(sh$overlap[s], stats::median(parts[2, ]), info = paste("species", s))
    expect_identical(length(share), as.integer(prod(dim(B)[3:4])))
    expect_equal(sh$mean[s], mean(share), info = paste("species", s))
    expect_equal(sh$median[s], stats::median(share), info = paste("species", s))
    expect_equal(c(sh$lower[s], sh$upper[s]), stats::quantile(share, c(.025, .975), names = FALSE), info = paste("species", s))
  }
  expect_identical(sh$species, fit$infos$speciesNames)
})

test_that("the accessors and the diagnostics handle grouped fits with no measured covariate", {
  sim <- simulate_grouped_fixture(p_meas = 2L, p_emb = 8L, S = 12L)
  dat <- sim$data_list
  run <- function(occ, params, priors) suppressMessages(suppressWarnings(runOccJSDM(dat,
    listParams = c(list(n_factors = 1L), params), listPriors = priors, occCovariates = occ,
    spatCovariates = NULL, MCMCparams = FIXTURE_MCMC)))
  # The parameter sets computeDiagnostics() reports on.
  diagnosed <- function(fit) {
    lines <- character(0)
    withCallingHandlers(suppressWarnings(computeDiagnostics(fit$results_output)),
      message = function(m) { lines <<- c(lines, conditionMessage(m)); invokeRestart("muffleMessage") })
    hit <- regmatches(lines, regexpr("Parameter Set: [A-Za-z0-9_]+", lines))
    sub("_output$", "", sub("Parameter Set: ", "", hit))
  }

  # Every occupancy covariate an embedding column: nothing informs the
  # measured-group scale, so sigmab_output holds draws from its prior. They
  # stay in the fit but are neither summarised nor diagnosed.
  all_emb <- run(dat$embeddingVars, list(embeddingVars = dat$embeddingVars), list())
  expect_identical(all_emb$infos$coef_prior$is_emb, rep(TRUE, 8L))
  jo <- all_emb$results_output$jsdm_output
  expect_identical(dim(jo$sigmab_output), dim(jo$sigmaemb_output))
  expect_true(all(is.finite(jo$sigmab_output)))
  sc <- returnCovariateScales(all_emb)
  expect_identical(sc$scale, c("embedding leftover", rep("axis", 8)))
  expect_identical(names(sc), c("scale", "covariate", "mean", "lower", "median", "upper"))
  sets <- diagnosed(all_emb)
  expect_false("sigmab" %in% sets)
  expect_true(all(c("sigmaemb", "lambda", "B", "G") %in% sets))
  # A grouped fit with measured covariates still has both.
  expect_true("sigmab" %in% diagnosed(grouped_fit()))
  expect_identical(returnCovariateScales(grouped_fit())$scale[1], "measured group")

  # No occupancy covariates at all: nothing to report, in the usual columns.
  none <- run(NULL, list(), list(b_prior = "grouped"))
  expect_identical(none$infos$coef_prior$type, "grouped")
  cr <- returnCommunityResponse(none)
  expect_identical(nrow(cr), 0L)
  expect_identical(names(cr), names(returnCommunityResponse(grouped_fit())))
  expect_identical(vapply(cr, class, ""), vapply(returnCommunityResponse(grouped_fit()), class, ""))
  sc0 <- returnCovariateScales(none)
  expect_identical(nrow(sc0), 0L)
  expect_identical(names(sc0), names(sc))
})

test_that("existing downstream functions work on a grouped fit", {
  fit <- grouped_fit(); sim <- simulate_grouped_fixture(p_meas = 2L, p_emb = 8L, S = 12L)
  # Trait j of the result is row j + 1 of G_output: row 1, the community
  # average, is left out. Draws run over iterations within chains.
  tc <- returnTraitsCoeff(fit); G <- fit$results_output$jsdm_output$G_output
  expect_identical(dim(tc), c(as.integer(prod(dim(G)[3:4])), dim(G)[2], dim(G)[1] - 1L))
  expect_identical(dim(tc)[3], ncol(sim$data_list$traits))
  for (j in seq_len(dim(tc)[3]))
    expect_identical(unname(tc[, , j]), t(matrix(G[j + 1L, , , ], nrow = dim(G)[2])), info = paste("trait", j))
  expect_false(identical(unname(tc[, , 1]), t(matrix(G[1L, , , ], nrow = dim(G)[2]))))
  thin <- thinOutput(fit, thin = 2)
  expect_identical(dim(thin$results_output$jsdm_output$lambda_output)[2],
                   length(seq(1, fit$infos$MCMCparams$niter, by = 2)))
  expect_no_error(suppressWarnings(suppressMessages(computeDiagnostics(fit$results_output))))
  newX <- unique(sim$data_list$info[, grouped_occ_covariates(sim$data_list)])[1:5, ]
  pred <- predictNewSites(fit, X_psi = newX, useSpatial = FALSE, useBiotic = FALSE, verbose = FALSE)
  expect_false(anyNA(unlist(pred)))
})

test_that("the accessors refuse fits they do not apply to", {
  sim <- simulate_grouped_fixture(p_meas = 2L, p_emb = 8L, S = 12L)
  fixed <- fit_grouped(sim, priors = list(), embedding = FALSE)
  expect_error(returnCovariateScales(fixed), "needs a fit made with the grouped prior")
  expect_error(returnCommunityResponse(fixed), "needs a fit made with the grouped prior")
  expect_error(returnEmbeddingBlends(fixed), "needs a fit with embeddingVars and at least one latent trait")
})

test_that("a grouped fit with no traits behaves like any fit with no traits", {
  sim <- simulate_grouped_fixture(p_meas = 2L, p_emb = 8L, S = 12L)
  sim$data_list$traits <- NULL
  fit <- fit_grouped(sim)
  expect_identical(fit$infos$coef_prior$type, "grouped")
  expect_error(returnTraitsCoeff(fit), "No Traits Present")
  expect_error(plotTraitsCoefficients(fit, covName = "X_psi.1"), "No Traits Present")
  cr <- returnCommunityResponse(fit)
  expect_identical(nrow(cr), 10L)
})

test_that("the default number of blends is bounded by the embedding columns and species", {
  sim <- simulate_grouped_fixture(p_meas = 2L, p_emb = 1L, S = 12L, gt = 2L)
  # 2 latent traits for each block, so that the embedding's single column,
  # not its number of latent traits, is what bounds the blends.
  fit <- fit_grouped(sim, params = list(n_lattrait = 2L, n_lattrait_emb = 2L))
  expect_identical(dim(fit$results_output$jsdm_output$A_output)[2], 4L)
  bl <- returnEmbeddingBlends(fit)
  expect_identical(dim(bl$weights), c(1L, 1L))
  expect_identical(ncol(bl$site_scores), 1L)
  expect_error(returnEmbeddingBlends(fit, n_blends = 2L),
               "n_blends cannot exceed the number of embedding columns or species", fixed = TRUE)
})

test_that("n_blends must be a single positive whole number", {
  fit <- grouped_fit()
  for (bad in list(0L, 1.5, c(1L, 2L)))
    expect_error(returnEmbeddingBlends(fit, n_blends = bad),
                 "n_blends must be a single positive whole number", fixed = TRUE)
})

test_that("axes with a strong effect keep a much larger scale than axes with no effect", {
  skip_on_cran()
  sim <- simulate_grouped_fixture(n = 150L, S = 30L, p_meas = 2L, p_emb = 10L, gt = 2L, seed = 4L,
    embedding = list(n_blends = 2L, n_active = 3L, blend_sd = 1.2, sigma_emb = 0.1))
  fit <- fit_grouped(sim, MCMCparams = list(nchain = 2, nburn = 1500, niter = 1500, nthin = 1))
  lam <- apply(fit$results_output$jsdm_output$lambda_output, 1, median)   # pooled over both chains
  # Three of the ten columns are active in this dataset. Their true
  # coefficients have mean absolute values 2.35 (X_emb.1), 0.60 (X_emb.5) and
  # 0.22 (X_emb.3); the other seven are zero.
  size <- rowMeans(abs(sim$true_params$jsdmParams_true$B[3:12, ]))
  names(size) <- names(lam)
  inactive <- size == 0
  expect_identical(sum(inactive), 7L)
  strong <- names(sort(size, decreasing = TRUE))[1:2]
  expect_identical(sort(strong), c("X_emb.1", "X_emb.5"))
  # Each strongly active column's median axis scale is at least 3 times the
  # largest median of an inactive column. Observed on 12 November 2026 (R 4.6.1,
  # Accelerate): 1.397 and 0.385 against 0.042, ratios 33 and 9.1, and 8.6 or
  # more within either chain alone. The factor of 3 therefore has a threefold
  # margin on the weaker of the two.
  for (column in strong)
    expect_gt(lam[[column]], 3 * max(lam[inactive]), label = paste("median axis scale of", column))
  # Nothing is asserted about the weakly active column, X_emb.3. It is not
  # reliably separated from the inactive columns at this chain length. Its
  # ratio to the largest inactive median was 2.4 here, but 1.1 with the
  # starting state used before 12 November 2026, and the weakest active
  # column of another dataset of the same design (seed 5) reached only 1.2.
  # The axis scales of the inactive columns have not converged either (R-hat
  # up to 1.5 here and above 2 in the other datasets). The validation study
  # measures how well weak axes are recovered.
})

# A grouped fit used the prior and kept updating its scales. Checks the prior
# type, the group of every design column (measured first, then embedding, the
# embedding names matching the rows of lambda_output), and more than 10
# distinct values in the first chain for every embedding column's covariate
# scale and for the embedding scale. A fit that ignored the prior has no
# scales to look at; one that skipped their update holds every scale at its
# starting value.
expect_grouped_scales_move <- function(fit, p_meas, p_emb, arm) {
  jo <- fit$results_output$jsdm_output
  distinct <- function(x) length(unique(as.vector(x)))
  expect_identical(fit$infos$coef_prior$type, "grouped", info = arm)
  group <- fit$infos$covariate_group
  expect_identical(unname(group), rep(c("measured", "embedding"), c(p_meas, p_emb)), info = arm)
  expect_identical(names(group)[p_meas + seq_len(p_emb)], dimnames(jo$lambda_output)[[1]], info = arm)
  expect_gt(min(apply(jo$lambda_output[, , 1, drop = FALSE], 1, distinct)), 10L,
            label = paste0(arm, ": fewest distinct draws of any covariate scale"))
  expect_gt(distinct(jo$sigmaemb_output[, 1]), 10L,
            label = paste0(arm, ": distinct draws of the embedding scale"))
}

test_that("grouped fits run for every supported model type and layout", {
  skip_on_cran()
  for (model in c("occupancy", "two_stage")) {
    sim <- simulate_grouped_fixture(model = model, p_emb = 6L, S = 8L)
    # Replicate rows of one site must carry that site's embedding values.
    info <- sim$data_list$info
    spread <- vapply(info[sim$data_list$embeddingVars], function(v)
      max(tapply(v, info$Site, function(x) diff(range(x)))), numeric(1))
    expect_true(nrow(info) > length(unique(info$Site)) && all(spread == 0), info = model)
    fit <- fit_grouped(sim)
    expect_true(all(is.finite(fit$results_output$jsdm_output$lambda_output)), info = model)
    expect_grouped_scales_move(fit, 2L, 6L, model)
  }
  wide <- fit_grouped(simulate_grouped_fixture(n = 30L, p_emb = 40L, S = 8L))   # more columns than sites
  expect_true(all(is.finite(wide$results_output$jsdm_output$B_output)))
  expect_grouped_scales_move(wide, 2L, 40L, "more columns than sites")
  noblend <- simulate_grouped_fixture(p_emb = 6L, S = 8L, gt = 0L)
  fit0 <- fit_grouped(noblend, params = list(n_lattrait = 0L, n_lattrait_emb = 0L))
  expect_true(all(is.finite(fit0$results_output$jsdm_output$lambda_output)))
  expect_grouped_scales_move(fit0, 2L, 6L, "no latent traits")
  # Values are not compared between the two: fits are identical across worker
  # counts only under a reference BLAS, which test-parallel-chains.R covers.
  par <- fit_grouped(simulate_grouped_fixture(p_emb = 6L, S = 8L),
                     MCMCparams = c(FIXTURE_MCMC, list(ncores = 2)))
  ser <- fit_grouped(simulate_grouped_fixture(p_emb = 6L, S = 8L))
  expect_identical(par$infos$execution$workers, 2L)
  expect_identical(dim(par$results_output$jsdm_output$lambda_output),
                   dim(ser$results_output$jsdm_output$lambda_output))
  expect_grouped_scales_move(par, 2L, 6L, "two workers")
  expect_grouped_scales_move(ser, 2L, 6L, "serial")
})

test_that("a grouped fit runs with a spatial field", {
  skip_on_cran()
  sim <- simulate_fixture(model = "binary", useSpatField = TRUE, seed = 6L)
  fit <- suppressMessages(suppressWarnings(runOccJSDM(sim$data_list,
    listParams = list(n_factors = 1L, n_supportpoints = FIXTURE_KNOTS, embeddingVars = fixture_occ_covariates()[2]),
    listPriors = list(b_prior = "grouped"), occCovariates = fixture_occ_covariates(),
    spatCovariates = fixture_spat_covariates(), MCMCparams = FIXTURE_MCMC)))
  expect_true(all(is.finite(fit$results_output$jsdm_output$lambda_output)))
  expect_grouped_scales_move(fit, 1L, 1L, "spatial field")
})

test_that("a grouped fit with one row per site keeps the embedding in input order", {
  # Site names in file order that are not in sorted order: "FHT10" sorts before
  # "FHT2". Covariates must stay on the rows they were given on (see
  # test-site-order.R for the defect this guards against).
  sim <- simulate_grouped_fixture(p_meas = 2L, p_emb = 8L, S = 12L)
  info <- sim$data_list$info
  sim$data_list$info$Site <- paste0("FHT", seq_len(nrow(info)))
  fit <- fit_grouped(sim)
  for (v in c("X_psi.EnvCov.1", sim$data_list$embeddingVars[c(1L, 8L)]))
    expect_equal(cor(fit$X_psi[, v], info[[v]]), 1, info = v)
  expect_identical(unname(fit$infos$covariate_group), rep(c("measured", "embedding"), c(2L, 8L)))
  expect_identical(fit$infos$coef_prior$type, "grouped")
})

test_that("returnEmbeddingGradients() gives one named score per site on real fits", {
  for (fit in list(grouped_fit(),
                   fit_grouped(simulate_grouped_fixture(model = "occupancy", p_emb = 6L, S = 8L)))) {
    g <- suppressWarnings(returnEmbeddingGradients(fit))
    expect_identical(nrow(g$site_scores), nrow(fit$X_psi))
    expect_identical(rownames(g$site_scores), as.character(fit$infos$siteNames))
    expect_identical(nrow(g$weights), sum(fit$infos$coef_prior$is_emb))
    conv <- suppressWarnings(returnGroupedConvergence(fit))
    if (conv$effect$assessed) {
      expect_identical(g$n_gradients, conv$effect$n_gradients); expect_equal(g$agreement, conv$effect$agreement)
    }
  }
})

test_that("the help page's recipe compares the gradients with the hidden environmental covariates", {
  fit <- grouped_fit()
  scores <- returnOrdinationScores(fit)
  factors <- data.frame(Site = dimnames(scores)[[2]],
                        as.data.frame(matrix(scores[2, , ], nrow = dim(scores)[2])))
  out <- compareEmbeddingGradients(suppressWarnings(returnEmbeddingGradients(fit)), factors)
  expect_identical(out$sites$n_used, nrow(fit$X_psi))
  expect_true(all(is.finite(out$gradients_from_covariates$overall$explained)))
  expect_identical(out$gradients_from_covariates$by_covariate$covariate, paste0("V", seq_len(dim(scores)[3])))
})

test_that("the embedding share counts the overlap of correlated blocks", {
  # A measured column and an embedding column that are nearly the same, with
  # opposite coefficients: the two contributions almost cancel, so the
  # embedding's variance is many times the whole contribution's. The share
  # v_e / (v_e + v_m) would say 0.5.
  set.seed(3)
  n <- 50L; S <- 2L; draws <- 4L
  x <- as.numeric(scale(rnorm(n)))
  X <- cbind(meas = x, emb = x + 0.1 * rnorm(n))
  B <- array(rep(c(1, -1), S * draws), c(2L, S, draws, 1L))
  fit <- list(X_psi = X,
              results_output = list(jsdm_output = list(B_output = B)),
              infos = list(coef_prior = list(type = "grouped", is_emb = c(FALSE, TRUE)),
                           speciesNames = c("a", "b")))
  sh <- returnEmbeddingShare(fit)
  v_e <- stats::var(X[, 2]); v_t <- stats::var(X[, 1] - X[, 2])
  expect_equal(sh$median, rep(v_e / v_t, S))
  expect_gt(sh$median[1], 10)
  expect_equal(sh$overlap, rep((v_t - v_e - stats::var(X[, 1])) / v_t, S))
  expect_lt(sh$overlap[1], -10)
})
