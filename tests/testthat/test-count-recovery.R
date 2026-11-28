test_that("an intercept-only count fit agrees with MASS::glm.nb", {
  skip_on_cran()
  skip_if_not_installed("MASS")
  set.seed(31)
  n <- 200
  site <- rep(seq_len(n), each = 2)
  effort <- stats::runif(2 * n, 0.5, 3)
  means <- c(8, 5, 3); sizes <- c(0.8, 1.5, 3)
  y <- sapply(1:3, function(s) stats::rnbinom(2 * n, size = sizes[s], mu = effort * means[s]))
  colnames(y) <- paste0("sp", 1:3)
  fit <- suppressMessages(runOccJSDM(
    list(info = data.frame(Site = site, days = effort), OTU = y),
    countModel = list(occupancy = FALSE, offset = "days"),
    listPriors = list(b0_prior = "fixed", sigma_b0 = 10),
    MCMCparams = list(nchain = 2, nburn = 1500, niter = 1500, nthin = 1)))
  jsdm <- fit$results_output$jsdm_output
  for (s in 1:3) {
    ml <- MASS::glm.nb(y[, s] ~ 1 + offset(log(effort)))
    b0 <- as.vector(jsdm$B0_output[s, , ])
    log_size <- log(as.vector(jsdm$size_output[s, , ]))
    expect_lt(abs(mean(b0) - stats::coef(ml)[[1]]), 3 * stats::sd(b0) / sqrt(50) + 0.03)
    expect_lt(abs(mean(log_size) - log(ml$theta)), 3 * stats::sd(log_size) / sqrt(50) + 0.08)
  }
})

.count_recovery_cache <- new.env(parent = emptyenv())
count_recovery_rows <- function() {
  if (is.null(.count_recovery_cache$bundle)) {
    scenario <- simstudy_scenarios()[[1]]
    scenario$model <- "counts"
    scenario$n <- 80L
    scenario$S <- 6L
    scenario$M <- 2L
    scenario$useSpatField <- FALSE
    scenario$rnb <- rep(c(0.8, 3), 3)
    .count_recovery_cache$bundle <- simstudy_scenario(
      scenario, R = 4L, verbose = FALSE,
      MCMCparams = list(nchain = 2, nburn = 600, niter = 600, nthin = 1))
  }
  .count_recovery_cache$bundle$params
}

test_that("a count fit recovers its coefficients and sizes (canary)", {
  skip_on_cran()
  rows <- count_recovery_rows()
  expect_true("size" %in% rows$block)
  expect_gt(mean(rows$covered), 0.70)
  expect_gt(min(simstudy_summarise(rows)$coverage), 0.40)
  expect_gt(stats::cor(rows$post_mean, rows$truth), 0.30)
})
