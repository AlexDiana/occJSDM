# Before-and-after check for count model stage 3.
#
# Usage:
#   Rscript dev/count-model/stage3-unchanged.R save  <dir>
#   Rscript dev/count-model/stage3-unchanged.R check <dir>
#
# For each existing model type, and for the plain count JSDM with and without
# a spatial field, simulate with seed 11, fit with seed 77 and compare the data
# list and the stored results draw for draw. <dir> must be outside the
# repository.

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L || !args[1] %in% c("save", "check")) {
  stop("usage: stage3-unchanged.R save|check <dir>")
}
mode <- args[1]
dir <- args[2]

suppressMessages(devtools::load_all(quiet = TRUE))
source("tests/testthat/helper-fixtures.R")

if (mode == "save") dir.create(dir, recursive = TRUE, showWarnings = FALSE)

any_differs <- FALSE
# Each case: the simulation, then the fit, each from its own seed.
cases <- list(
  binary = function() simulate_fixture("binary", seed = 11),
  continuous = function() simulate_fixture("continuous", seed = 11),
  occupancy = function() simulate_fixture("occupancy", seed = 11),
  two_stage = function() simulate_fixture("two_stage", seed = 11),
  counts = function() simulate_fixture("counts", useSpatField = FALSE, seed = 11),
  counts_spatial = function() simulate_fixture("counts", useSpatField = TRUE, seed = 11))
fit_case <- function(model, sim) {
  if (model == "counts")
    return(fit_fixture(sim, spatial = FALSE, countModel = list(occupancy = FALSE, offset = "Effort")))
  if (model == "counts_spatial")
    return(fit_fixture(sim, spatial = TRUE, countModel = list(occupancy = FALSE, offset = "Effort")))
  fit_fixture(sim)
}
for (model in names(cases)) {
  sim <- cases[[model]]()
  set.seed(77)
  fit <- fit_case(model, sim)
  now <- list(data = sim$data_list, results = fit$results_output)
  path <- file.path(dir, paste0(model, ".rds"))
  if (mode == "save") {
    saveRDS(now, path)
    cat(model, ": wrote ", path, "\n", sep = "")
  } else {
    ref <- readRDS(path)
    bad <- c(if (!identical(ref$data, now$data)) "data",
             if (!identical(ref$results, now$results)) "results")
    if (length(bad)) {
      any_differs <- TRUE
      cat(model, ": DIFFERS (", paste(bad, collapse = "|"), ")\n", sep = "")
    } else {
      cat(model, ": identical\n", sep = "")
    }
  }
}
if (mode == "check" && any_differs) quit(status = 1)
