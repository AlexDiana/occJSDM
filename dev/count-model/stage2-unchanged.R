# Before-and-after check for count model stage 2.
#
# Usage:
#   Rscript dev/count-model/stage2-unchanged.R save  <dir>
#   Rscript dev/count-model/stage2-unchanged.R check <dir>
#
# For each existing model type, simulate with seed 11, fit with seed 77 and
# compare the data list and the stored results draw for draw. <dir> must be
# outside the repository.

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L || !args[1] %in% c("save", "check")) {
  stop("usage: stage2-unchanged.R save|check <dir>")
}
mode <- args[1]
dir <- args[2]

suppressMessages(devtools::load_all(quiet = TRUE))
source("tests/testthat/helper-fixtures.R")

if (mode == "save") dir.create(dir, recursive = TRUE, showWarnings = FALSE)

any_differs <- FALSE
for (model in c("binary", "continuous", "occupancy", "two_stage")) {
  sim <- simulate_fixture(model, seed = 11)
  set.seed(77)
  fit <- fit_fixture(sim)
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
