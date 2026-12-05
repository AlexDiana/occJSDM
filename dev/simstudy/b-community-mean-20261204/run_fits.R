# Runs the fits of the community-mean test: two arms on the same data,
# `plain` (the default prior) and `mean` (the default prior with
# b_mean = "community"). One record file per fit, DIR/<model>-<arm>-r<NNN>.rds.
# The spec is dev/superpowers/specs/2026-12-04-b-community-mean-test-design.md.
#
# Usage:
#   Rscript --vanilla run_fits.R --lib PATH --model M --reps A:B --workers N
#     --outdir DIR --commit SHA [--arms plain,mean] [--nchain 4]
#     [--nburn 5000] [--niter 5000] [--truth standard|narrow]
# --truth narrow is the spec's narrower truth (amendment of 5 December 2026):
# each covariate's true effects get a spread across species of exactly 0.5
# (b_sd) before the averages are set. Records of the two truths must go to
# different folders.
# M is one model type or several joined by commas. A fit whose record file
# already exists is skipped, so a stopped run is resumed by running it again.
# A fit that ended in an error also writes a final record and is skipped on a
# rerun, so delete its file to redo it.

Sys.setenv(RCPP_PARALLEL_NUM_THREADS = "1", OMP_NUM_THREADS = "1",
           VECLIB_MAXIMUM_THREADS = "1")
args <- commandArgs(trailingOnly = TRUE)
arg <- function(name, default) {
  i <- match(paste0("--", name), args)
  if (is.na(i)) {
    if (missing(default)) stop("missing --", name)
    return(default)
  }
  args[i + 1L]
}
lib <- normalizePath(arg("lib"), mustWork = TRUE)
models <- strsplit(arg("model"), ",")[[1]]
reps <- as.integer(strsplit(arg("reps"), ":")[[1]])
if (length(reps) != 2L || anyNA(reps) || reps[1] > reps[2]) stop("--reps must be A:B")
reps <- seq(reps[1], reps[2])
workers <- as.integer(arg("workers"))
outdir <- arg("outdir")
commit <- arg("commit")
arms <- strsplit(arg("arms", "plain,mean"), ",")[[1]]
mcmc <- list(nchain = as.integer(arg("nchain", "4")), nburn = as.integer(arg("nburn", "5000")),
             niter = as.integer(arg("niter", "5000")), nthin = 1L, ncores = 1L)
if (!all(arms %in% c("plain", "mean"))) stop("--arms must be plain, mean or both")
truth_name <- arg("truth", "standard")
if (!truth_name %in% c("standard", "narrow")) stop("--truth must be standard or narrow")
if (!all(models %in% c("binary", "occupancy", "two_stage")))
  stop("--model must be binary, occupancy or two_stage, or several joined by commas")
if (is.na(workers) || workers < 1L) stop("--workers must be a positive number")

library(occJSDM, lib.loc = lib)
if (normalizePath(dirname(system.file(package = "occJSDM"))) != lib)
  stop("occJSDM was not loaded from ", lib)

# The repository root, found from this script's own path.
script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
root <- normalizePath(file.path(dirname(normalizePath(script)), "..", "..", ".."))
helper <- file.path(root, "tests", "testthat", "helper-simstudy.R")
if (!file.exists(helper)) stop("cannot find ", helper)

# Fit output never goes into a git work tree unless the folder is ignored.
made_outdir <- !dir.exists(outdir)
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
outdir <- normalizePath(outdir, mustWork = TRUE)
git_says <- function(...) {
  suppressWarnings(system2("git", c("-C", shQuote(outdir), ...), stdout = TRUE, stderr = FALSE))
}
inside <- identical(git_says("rev-parse", "--is-inside-work-tree"), "true")
if (inside) {
  ignored <- suppressWarnings(system2("git", c("-C", shQuote(outdir), "check-ignore", "-q", "."),
                                      stdout = FALSE, stderr = FALSE)) == 0L
  if (!ignored) {
    if (made_outdir) unlink(outdir, recursive = TRUE)
    stop("--outdir ", outdir, " is inside a git work tree and not ignored; ",
         "fit output must not go into a repository")
  }
}

# --- What runs -------------------------------------------------------------

power_lines <- function() {
  g <- tryCatch(system2("pmset", "-g", stdout = TRUE, stderr = FALSE), error = function(e) character(0))
  b <- tryCatch(system2("pmset", c("-g", "batt"), stdout = TRUE, stderr = FALSE), error = function(e) character(0))
  # The power source is the first line of `pmset -g batt`.
  c(grep("powermode", g, value = TRUE), utils::head(b, 1L))
}
cat("time:     ", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z"), "\n", sep = "")
cat("commit:   ", commit, "\n", sep = "")
head_sha <- tryCatch(system2("git", c("-C", shQuote(root), "rev-parse", "HEAD"), stdout = TRUE, stderr = FALSE),
                     error = function(e) NA_character_)
# The scripts' own commit and whether their tree is clean; `commit` stays the
# library's commit from --commit.
scripts_commit <- head_sha
scripts_status <- tryCatch(system2("git", c("-C", shQuote(root), "status", "--porcelain"),
                                   stdout = TRUE, stderr = FALSE),
                           error = function(e) NA_character_)
scripts_clean <- if (anyNA(scripts_status)) NA else length(scripts_status) == 0L
cat("scripts:  ", scripts_commit, if (isTRUE(scripts_clean)) " (tree clean)" else
      " (tree NOT clean)", "\n", sep = "")
if (!identical(head_sha, commit))
  cat("note:     the scripts' repository is at ", head_sha, ", not --commit\n", sep = "")
cat("library:  ", lib, " (occJSDM ", as.character(utils::packageVersion("occJSDM", lib.loc = lib)), ")\n", sep = "")
cat("R:        ", R.version.string, "\n", sep = "")
cat("truth:    ", truth_name, if (truth_name == "narrow") " (spread of each covariate's effects across species 0.5)" else
      " (the harness's spread)", "; community averages 0.5 and 0\n", sep = "")
cat("chains:   ", mcmc$nchain, " chains of ", mcmc$nburn, " burn-in and ", mcmc$niter,
    " kept sweeps, thinning 1, one thread\n", sep = "")
cat("power:\n", paste0("  ", trimws(power_lines()), "\n"), sep = "")
cat("models:   ", paste(models, collapse = ", "), "; arms: ", paste(arms, collapse = ", "),
    "; replicates ", min(reps), " to ", max(reps), "\n", sep = "")
cat("outdir:   ", outdir, "\n", sep = "")

# Jobs in an order that puts the two arms of a replicate next to each other.
jobs <- expand.grid(arm = arms, model = models, replicate = reps, stringsAsFactors = FALSE)
jobs$file <- file.path(outdir, sprintf("%s-%s-r%03d.rds", jobs$model, jobs$arm, jobs$replicate))
done <- file.exists(jobs$file)
# A record of the other truth in this folder would be skipped silently.
for (f in jobs$file[done]) {
  t_rec <- readRDS(f)$truth %||% "standard"
  if (!identical(t_rec, truth_name))
    stop(basename(f), " in ", outdir, " is a record of the ", t_rec, " truth, not ", truth_name,
         "; records of the two truths go to different folders")
}
cat("skipped:  ", sum(done), " fits whose record file exists\n", sep = "")
jobs <- jobs[!done, , drop = FALSE]
cat("to fit:   ", nrow(jobs), "\n", sep = "")
if (!nrow(jobs)) {
  cat("nothing to fit\n")
  quit(save = "no", status = 0L)
}

# --- One fit, run on a worker ----------------------------------------------

# The worker's peak memory so far, in kB, from footprint(1). This is the peak
# over the worker's whole life, so a worker that ran a larger fit earlier
# reports that earlier peak. NA if the tool is missing or its line cannot be
# read.
peak_kb <- function() {
  out <- tryCatch(suppressWarnings(system2("footprint", c("-p", Sys.getpid()), stdout = TRUE, stderr = TRUE)),
                  error = function(e) character(0))
  line <- grep("phys_footprint_peak", out, value = TRUE)
  m <- regmatches(line, regexec("phys_footprint_peak:\\s*([0-9.]+)\\s*([KMGT]?B)", line))
  if (length(m) != 1L || length(m[[1]]) != 3L) return(NA_real_)
  mult <- c(B = 1 / 1024, KB = 1, MB = 1024, GB = 1024^2, TB = 1024^3)[[m[[1]][3]]]
  as.numeric(m[[1]][2]) * mult
}

# The 95% interval and mean of draws pooled over chains.
pooled <- function(x) {
  q <- stats::quantile(as.vector(x), c(0.025, 0.975), names = FALSE)
  c(mean = mean(x), lower = q[1], upper = q[2])
}

run_one <- function(job, outdir, commit, mcmc, scripts_commit, scripts_clean, scripts_status,
                    truth_name) {
  model <- job$model
  arm <- job$arm
  replicate <- job$replicate
  spec <- utils::modifyList(SIMSTUDY_BASE, list(
    model = model, n = 200L, S = 30L, M = 3L,
    useSpatField = FALSE, n_supportpoints = NULL))
  spec$label <- paste0("bcm-", model, "-", arm)
  spec$seed_label <- paste0("bcm-", model)          # both arms share the data
  spec$listPriors <- if (arm == "mean") list(b_mean = "community") else list()

  seed <- simstudy_seed_for(spec, replicate)
  rec <- list(model = model, arm = arm, replicate = replicate, seed = seed, truth = truth_name,
              data_md5 = NA_character_, commit = commit, mcmc = mcmc,
              scripts_commit = scripts_commit, scripts_clean = scripts_clean,
              scripts_status = scripts_status, rng_kind = RNGkind(),
              wall_seconds = NA_real_, peak_kb = NA_real_, error = NULL)
  t0 <- proc.time()[["elapsed"]]
  # Simulation, fit and extraction share one tryCatch, so an error still
  # gives a record. Assignments inside it land in this function's frame.
  err <- tryCatch({
    truth <- draw_truth(spec, seed)
    if (truth_name == "narrow") truth$jsdmParams$b_sd <- c(0.5, 0.5)
    truth$jsdmParams$b_mean <- c(0.5, 0)
    sim <- simstudy_simulate(truth)
    rec$data_md5 <- unname(tools::md5sum(bytes = serialize(sim$data_list, NULL)))
    fit <- simstudy_fit(sim, spec, MCMCparams = mcmc)

    # The arm must match what the fit has.
    has_mean <- identical(fit$infos$coef_prior$b_mean, "community")
    if (has_mean != (arm == "mean")) stop("the fit's coef_prior does not match arm ", arm)

    jo <- fit$results_output$jsdm_output
    B <- jo$B_output                                  # covariate x species x sweep x chain
    B_true <- sim$true_params$jsdmParams_true$B       # covariate x species
    p <- dim(B)[1]
    S <- dim(B)[2]
    if (!identical(dim(B_true), c(p, S))) stop("B_output and the true B differ in shape")

    # The community average of each covariate, per kept sweep and chain.
    avg <- colMeans(aperm(B, c(2L, 1L, 3L, 4L)), dims = 1L)
    rec$avg_draws <- avg
    rhat_of <- function(x) as.vector(occJSDM:::computeRhat(x))
    rec$rhat_avg <- rhat_of(array(avg, c(1L, dim(avg))))

    post_mean <- apply(B, c(1L, 2L), mean)
    lower <- apply(B, c(1L, 2L), stats::quantile, probs = 0.025, names = FALSE)
    upper <- apply(B, c(1L, 2L), stats::quantile, probs = 0.975, names = FALSE)
    rec$species <- data.frame(covariate = rep(seq_len(p), S), species = rep(seq_len(S), each = p),
                              truth = as.vector(B_true), post_mean = as.vector(post_mean),
                              lower = as.vector(lower), upper = as.vector(upper))
    rh <- rhat_of(B)
    rec$rhat_species_max <- if (any(is.finite(rh))) max(rh[is.finite(rh)]) else NA_real_

    if (arm == "mean") {
      # Row 1 of G_output is the constant, one per covariate.
      G1 <- jo$G_output[1L, , , , drop = FALSE]
      rec$rhat_constant <- rhat_of(G1)
      rec$constant <- data.frame(covariate = seq_len(p),
                                 t(vapply(seq_len(p), function(k) pooled(G1[1L, k, , ]), numeric(3))))
    } else {
      rec$rhat_constant <- rep(NA_real_, p)
      rec["constant"] <- list(NULL)
    }

    rec$psi_mae <- if (model == "binary") NA_real_ else {
      psi <- fit$results_output$psi_output            # posterior mean, site x species
      eta <- sim$true_params$jsdmParams_true$eta
      if (!identical(dim(psi), dim(eta))) stop("psi_output and the true eta differ in shape")
      if (!is.null(dimnames(psi)) && !is.null(dimnames(eta)) &&
          !identical(unname(lapply(dimnames(psi), as.character)), unname(lapply(dimnames(eta), as.character))))
        stop("psi_output and the true eta differ in site or species order")
      mean(abs(psi - stats::plogis(eta)))
    }
    NULL
  }, error = function(e) conditionMessage(e))
  rec["error"] <- list(err)               # keeps the entry when err is NULL
  rec$wall_seconds <- proc.time()[["elapsed"]] - t0
  rec$peak_kb <- peak_kb()

  final <- file.path(outdir, sprintf("%s-%s-r%03d.rds", model, arm, replicate))
  tmp <- paste0(final, ".", Sys.getpid(), ".tmp")
  saveRDS(rec, tmp)
  if (!file.rename(tmp, final)) stop("could not rename ", tmp)
  cat(sprintf("%s %s-%s-r%03d %.0f s%s\n", format(Sys.time(), "%H:%M:%S"), model, arm, replicate,
              rec$wall_seconds, if (is.null(err)) "" else paste0(" ERROR: ", err)))
  list(file = basename(final), error = err)
}

# --- Workers ---------------------------------------------------------------

suppressMessages(library(parallel))
n_workers <- min(workers, nrow(jobs))
# Workers start with --vanilla, like this script, and print to its output.
cl <- makePSOCKcluster(n_workers, outfile = "", rscript_args = "--vanilla")
# The harness's random-number setup, as dev/simstudy/run_study.R sets it. The
# simulated data depend on the generator KIND (L'Ecuyer-CMRG, set here in the
# workers), not on the stream seed 20260727, because draw_truth() calls
# set.seed(seed) again.
clusterSetRNGStream(cl, 20260727L)
clusterExport(cl, c("lib", "helper", "peak_kb", "pooled"))
loaded <- clusterEvalQ(cl, {
  Sys.setenv(RCPP_PARALLEL_NUM_THREADS = "1", OMP_NUM_THREADS = "1",
             VECLIB_MAXIMUM_THREADS = "1")
  library(occJSDM, lib.loc = lib)
  RcppParallel::setThreadOptions(numThreads = 1)
  source(helper)
  normalizePath(dirname(system.file(package = "occJSDM")))
})
if (!all(unlist(loaded) == lib)) stop("a worker did not load occJSDM from ", lib)
cat("workers:  ", n_workers, "\n", sep = "")
rng_kinds <- unique(lapply(clusterEvalQ(cl, RNGkind()), paste, collapse = "/"))
cat("RNG:      ", paste(unlist(rng_kinds), collapse = "; "), " (kind, normal, sample; in the workers)\n", sep = "")

t0 <- Sys.time()
job_list <- lapply(seq_len(nrow(jobs)), function(i) as.list(jobs[i, c("model", "arm", "replicate")]))
res <- clusterApplyLB(cl, job_list, run_one, outdir = outdir, commit = commit, mcmc = mcmc,
                    scripts_commit = scripts_commit, scripts_clean = scripts_clean,
                    scripts_status = scripts_status, truth_name = truth_name)
errs <- Filter(function(r) !is.null(r$error), res)
cat(sprintf("fitted:   %d in %.1f min, %d with an error\n", length(res),
            as.numeric(difftime(Sys.time(), t0, units = "mins")), length(errs)))
for (r in errs) cat("  ", r$file, ": ", r$error, "\n", sep = "")
stopCluster(cl)
