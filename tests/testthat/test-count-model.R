# Stage 2 of the count model: the plain count JSDM fitted through
# runOccJSDM(). Design: dev/superpowers/specs/2026-11-12-count-model-design.md.

info <- data.frame(Site = c("a", "a", "b"), days = c(1, 2, 4), bad = c(1, 0, 2))

test_that("countModel is read with family defaulting and occupancy required", {
  expect_null(occJSDM:::read_count_model(NULL, info))
  got <- occJSDM:::read_count_model(list(occupancy = FALSE, offset = "days"), info)
  expect_identical(got$family, "negbin")
  expect_false(got$occupancy)
  expect_equal(got$log_effort, log(c(1, 2, 4)))
  expect_equal(occJSDM:::read_count_model(list(occupancy = FALSE), info)$log_effort, c(0, 0, 0))
})

test_that("countModel fails with a message that says what to change", {
  f <- function(x) occJSDM:::read_count_model(x, info)
  expect_error(f("negbin"), "must be NULL or a list")
  expect_error(f(list(family = "negbin")), "occupancy must be TRUE or FALSE")
  expect_error(f(list(occupancy = NA)), "occupancy must be TRUE or FALSE")
  expect_error(f(list(occupancy = TRUE)), "not available yet")
  expect_error(f(list(occupancy = FALSE, family = "poisson")), "family must be \"negbin\"")
  expect_error(f(list(occupancy = FALSE, effort = "days")), "unknown entries: effort")
  expect_error(f(list(occupancy = FALSE, offset = "hours")), "must name one column of data\\$info")
  expect_error(f(list(occupancy = FALSE, offset = "bad")), "data\\$info\\$bad must be finite and positive")
})

test_that("the count response must be whole numbers of at least zero", {
  expect_silent(occJSDM:::check_count_response(matrix(c(0, 3, 250, 1), 2)))
  for (bad in list(c(0, 1.5), c(0, -1), c(0, NA)))
    expect_error(occJSDM:::check_count_response(matrix(bad, 2)), "whole numbers of at least 0")
})

test_that("the size prior is a count-only setting", {
  expect_identical(occJSDM:::read_size_prior(list(), TRUE), 0.5)
  expect_identical(occJSDM:::read_size_prior(list(size_prior_sd = 0.25), TRUE), 0.25)
  expect_error(occJSDM:::read_size_prior(list(size_prior_sd = 0), TRUE), "finite positive number")
  expect_error(occJSDM:::read_size_prior(list(size_prior_sd = 1), FALSE), "requires countModel")
  expect_null(occJSDM:::read_size_prior(list(), FALSE))
})
