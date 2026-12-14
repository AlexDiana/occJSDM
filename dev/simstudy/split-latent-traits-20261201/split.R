# The check on simulated data of separate latent traits for the measured
# covariates and the embedding (dev/superpowers/specs/
# 2026-12-01-split-latent-traits-design.md, "The check on simulated data").
# A copy of dev/simstudy/sigma-b-move-20261122/lattrait.R with these changes
# and no others:
# - --lattrait also takes "default", which leaves n_lattrait out of
#   listParams, so that the fit takes the package's own numbers. Its label is
#   "split" ("small-split" with --truth small). With it the script stops
#   before any fit if the library's read_coef_prior() returns no q_emb, that
#   is, if the library has no separate latent traits.
# - Each result also holds q_meas, q_emb and dim(A_output).
# - The default output folder is
#   dev/simstudy/results/split-latent-traits-20261201/.
# Everything else, the simulated truths, the seeds (data 1000 + k, fit
# 2000 + k), the chains and the checks, is as in lattrait.R, whose header
# describes them. The reading rules of this check are in RECORD.md beside
# this script.
#
# Usage:
#   Rscript --vanilla split.R --lib PATH --lattrait default|2|4 --datasets 1:5 --workers 5
#     [--truth default|small] [--move no|yes] [--ncov 5|10|20] [--commit SHA]
#     [--nburn 5000] [--niter 20000] [--outdir DIR]
# Writes <label>-d<k>.rds per data set in the output folder.

Sys.setenv(RCPP_PARALLEL_NUM_THREADS = "1", OMP_NUM_THREADS = "1",
           VECLIB_MAXIMUM_THREADS = "1")

args <- commandArgs(trailingOnly = TRUE)
arg <- function(name, default = NULL) {
  i <- match(paste0("--", name), args)
  if (is.na(i)) {
    if (is.null(default)) stop("missing --", name)
    return(default)
  }
  args[i + 1L]
}
lib <- normalizePath(arg("lib"), mustWork = TRUE)
lattrait_arg <- arg("lattrait")
if (!lattrait_arg %in% c("default", "2", "4")) stop("--lattrait must be default, 2 or 4")
gt_fit <- if (lattrait_arg == "default") NA_integer_ else as.integer(lattrait_arg)
truth <- arg("truth", "default")
if (!truth %in% c("default", "small")) stop("--truth must be default or small")
ncov <- as.integer(arg("ncov", "5"))
if (!ncov %in% c(5L, 10L, 20L)) stop("--ncov must be 5, 10 or 20")
label <- paste0(if (truth == "small") "small-" else "",
                if (ncov != 5L) paste0("p", ncov, "-") else "",
                if (is.na(gt_fit)) "split" else paste0("gt", gt_fit))
move <- arg("move", "no")
if (!move %in% c("no", "yes")) stop("--move must be no or yes")
# "1:5" or "1,3,5"; parsed without evaluating code.
parse_datasets <- function(x) {
  if (grepl("^[0-9]+:[0-9]+$", x)) {
    ends <- as.integer(strsplit(x, ":", fixed = TRUE)[[1]])
    return(seq(ends[1], ends[2]))
  }
  as.integer(strsplit(x, ",", fixed = TRUE)[[1]])
}
datasets <- parse_datasets(arg("datasets"))
workers <- as.integer(arg("workers"))
nburn <- as.integer(arg("nburn", "5000"))
niter <- as.integer(arg("niter", "20000"))

library(occJSDM, lib.loc = lib)
pkg_path <- normalizePath(dirname(system.file(package = "occJSDM")))
if (pkg_path != lib) stop("occJSDM was loaded from ", pkg_path, ", not from ", lib)
RcppParallel::setThreadOptions(numThreads = 1)
lib_has_move <- exists("sigma_b_move", envir = asNamespace("occJSDM"), inherits = FALSE)
if (lib_has_move != (move == "yes"))
  stop("the library ", if (lib_has_move) "has" else "does not have",
       " the sigma_b move, and --move is ", move)
# The package's own numbers of latent traits are only those of the split if
# the library has it.
if (is.na(gt_fit)) {
  probe <- occJSDM:::read_coef_prior(list(), list(embeddingVars = "e1"), 10L, 2L,
                                     data.frame(column = c("m1", "e1"), variable = c("m1", "e1"),
                                                kind = "numeric"))
  if (is.null(probe$q_emb))
    stop("the library has no separate latent traits, and --lattrait is default")
}

# The study directory, found from this script's own path.
script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
study_dir <- dirname(normalizePath(script))
out_dir <- arg("outdir", file.path(study_dir, "..", "results", "split-latent-traits-20261201"))
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
out_dir <- normalizePath(out_dir)

# The commit the library was built from, as given on the command line.
commit <- arg("commit", NA_character_)

now <- function() format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")
power_state <- function() {
  paste(c(system("pmset -g batt", intern = TRUE)[1],
          grep("lowpowermode", system("pmset -g", intern = TRUE), value = TRUE)),
        collapse = "; ")
}

S <- 48L; n <- 256L
datasettings <- list(n = n, S = S, g = 2L, M = rep(1L, n), P = 1L,
                     K = rep(1L, n), ncov_psi = ncov, ncov_theta = 1L)
jsdmParams <- list(gt = 4L, d = 2L, ds = 0, sigma_b = 0.1, sigma_bs = 0.5, sigma_ts = 0.5,
                   sigma_h = 1, sigma_s = 0.5, l_s = 0.3, tau = rep(1, S),
                   useSpatField = FALSE, embedding = list(n_emb = 64L))
if (truth == "small") {
  jsdmParams$gt <- 1L
  jsdmParams$embedding$n_blends <- 1L
}
MCMCparams <- list(nchain = 4L, nburn = nburn, niter = niter, nthin = 1L)

# The largest unsplit coda R-hat among the measured rows of B_output, over all
# chains, and the number of measured coefficients over 1.1. As in repro.R.
measured_rhat <- function(B_output, is_emb, keep) {
  meas <- which(!is_emb)
  nchain <- dim(B_output)[4]
  chains <- lapply(seq_len(nchain), function(ch) {
    draws <- array(B_output[meas, , keep, ch, drop = FALSE],
                   dim = c(length(meas), dim(B_output)[2], length(keep)))
    m <- matrix(aperm(draws, c(3, 1, 2)), nrow = length(keep))   # iterations by coefficients
    coda::mcmc(m)
  })
  r <- coda::gelman.diag(coda::mcmc.list(chains), autoburnin = FALSE,
                         multivariate = FALSE)$psrf[, 1]
  c(max = max(r, na.rm = TRUE), over_1.1 = sum(r > 1.1, na.rm = TRUE))
}

fit_one <- function(k) {
  set.seed(1000L + k)
  sim <- simulateOccJSDMData(datasettings, list(), jsdmParams, model = "binary")
  dat <- sim$data_list
  emb <- dat$embeddingVars
  meas <- setdiff(grep("^X_psi", names(dat$info), value = TRUE), emb)
  occ <- c(meas, emb)
  tp <- sim$true_params$jsdmParams_true
  is_emb_true <- tp$covariate_group == "embedding"
  if (sum(is_emb_true) != length(emb) || nrow(tp$B) != length(tp$covariate_group) ||
      ncol(tp$B) != S)
    stop("the true B does not have one embedding row per embedding column")
  B_emb_true <- tp$B[is_emb_true, , drop = FALSE]
  B_meas_true <- tp$B[!is_emb_true, , drop = FALSE]

  power_start <- power_state()
  started <- now()
  cat(sprintf("%s-d%d started %s; power %s\n", label, k, started, power_start))
  set.seed(2000L + k)
  occJSDM:::setOccJSDMSeed(2000L + k)
  warns <- character()
  t0 <- Sys.time()
  fit <- withCallingHandlers(
    suppressMessages(runOccJSDM(dat,
      listParams = c(list(n_factors = 2L), if (!is.na(gt_fit)) list(n_lattrait = gt_fit),
                     list(embeddingVars = emb)),
      occCovariates = occ, MCMCparams = MCMCparams)),
    warning = function(w) {
      warns <<- c(warns, conditionMessage(w))
      invokeRestart("muffleWarning")
    })
  minutes <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
  finished <- now()
  power_end <- power_state()

  jo <- fit$results_output$jsdm_output
  cp <- fit$infos$coef_prior
  if (!identical(cp$type, "grouped")) stop("the fit's prior is not grouped")
  if (is.null(fit$infos$axis_move$sigma_b_acceptance) == (move == "yes"))
    stop("the fit ", if (move == "yes") "has no" else "has a",
         " sigma_b acceptance record, and --move is ", move)
  is_emb <- cp$is_emb
  if (!identical(colnames(fit$X_psi)[is_emb], emb))
    stop("the embedding columns of X_psi are not the simulated ones in order")
  # With 5 measured covariates the measured block is 6 design columns: 4
  # numeric covariates and the 2 indicator columns of the categorical one. The
  # number of design columns is saved as n_measured. The true B has one row per design
  # column. With the fit's own design matrix, eta - B0 - X B must be the two
  # residual factors alone, so of rank 2; this checks rows, scaling and coding.
  if (!identical(is_emb, is_emb_true)) stop("the fit's columns are not the truth's rows in order")
  X_all <- as.matrix(fit$X_psi)
  left <- tp$eta - matrix(as.numeric(tp$B0), nrow(X_all), S, byrow = TRUE) - X_all %*% tp$B
  sv <- svd(left, nu = 0, nv = 0)$d
  if (sv[3] > 1e-8 * sv[1]) stop("the fit's design matrix does not match the true B")
  if (!identical(as.character(fit$infos$speciesNames), colnames(dat$OTU)))
    stop("the fit's species are not the simulated ones in order")
  if (!identical(dim(jo$B_output)[1:2], c(ncol(fit$X_psi), S)) ||
      dim(jo$B_output)[3] != niter || dim(jo$B_output)[4] != MCMCparams$nchain)
    stop("B_output is not design columns by species by sweeps by chains")
  X_emb <- as.matrix(fit$X_psi[, is_emb, drop = FALSE])

  # B_output is design columns by species by kept sweeps by chains.
  B_emb_mean <- apply(jo$B_output[is_emb, , , , drop = FALSE], c(1, 2), mean)
  rmse_contribution <- sqrt(mean((X_emb %*% (B_emb_mean - B_emb_true))^2))
  B_meas_draws <- jo$B_output[!is_emb, , , , drop = FALSE]
  B_meas_mean <- apply(B_meas_draws, c(1, 2), mean)
  B_meas_lo <- apply(B_meas_draws, c(1, 2), stats::quantile, probs = 0.025)
  B_meas_hi <- apply(B_meas_draws, c(1, 2), stats::quantile, probs = 0.975)
  B_meas_chain_means <- apply(B_meas_draws, c(1, 2, 4), mean)
  rmse_measured <- sqrt(mean((B_meas_mean - B_meas_true)^2))
  coverage_measured <- mean(B_meas_lo <= B_meas_true & B_meas_true <= B_meas_hi)
  width_measured <- mean(B_meas_hi - B_meas_lo)

  first <- seq_len(min(5000L, niter))
  rhat <- rbind(first_5000 = measured_rhat(jo$B_output, is_emb, first),
                all = measured_rhat(jo$B_output, is_emb, seq_len(niter)))
  conv <- tryCatch(returnGroupedConvergence(fit), error = function(e) conditionMessage(e))

  res <- list(
    label = label, dataset = k, n_lattrait = gt_fit, truth = truth, move = move, ncov = ncov,
    true_sigma_b = tp$sigma_b, true_dims = c(A = NCOL(tp$A), C = NROW(tp$C)),
    sigma_b = matrix(jo$sigmab_output, niter, MCMCparams$nchain),
    sigma_emb = matrix(jo$sigmaemb_output, niter, MCMCparams$nchain),
    rhat = rhat, convergence = conv,
    rmse_contribution = rmse_contribution, rmse_measured = rmse_measured,
    coverage_measured = coverage_measured, width_measured = width_measured,
    B_emb_true = B_emb_true, B_emb_mean = B_emb_mean,
    B_meas_true = B_meas_true, B_meas_mean = B_meas_mean,
    B_meas_lo = B_meas_lo, B_meas_hi = B_meas_hi, B_meas_chain_means = B_meas_chain_means,
    q_meas = cp$q_meas, q_emb = cp$q_emb, A_dim = dim(jo$A_output),
    axis_move = fit$infos$axis_move, warnings = warns,
    minutes = minutes, started = started, finished = finished,
    power_start = power_start, power_end = power_end,
    lib = lib, commit = commit, R = as.character(getRversion()),
    n_measured = sum(!is_emb), n_emb = sum(is_emb),
    settings = list(datasettings = datasettings, jsdmParams = jsdmParams,
                    MCMCparams = MCMCparams, data_seed = 1000L + k, fit_seed = 2000L + k,
                    n_factors = 2L, n_lattrait = gt_fit))
  rm(fit, jo, B_meas_draws); gc()
  out_file <- file.path(out_dir, sprintf("%s-d%d.rds", label, k))
  tmp <- paste0(out_file, ".part")
  saveRDS(res, tmp)
  file.rename(tmp, out_file)
  sprintf("%s-d%d finished %s: %.1f minutes, RMSE embedding %.4f, measured %.4f, coverage %.3f, %d warnings; power %s",
          label, k, finished, minutes, rmse_contribution, rmse_measured, coverage_measured,
          length(warns), power_end)
}

cat("occJSDM", as.character(utils::packageVersion("occJSDM", lib.loc = lib)), "from", lib, "\n")
cat("arm", label, "; data sets", paste(datasets, collapse = ","), "; workers", workers,
    "; sweeps", nburn, "+", niter, "; commit", commit, "; output", out_dir, "\n")
cat("started", now(), "\n")
cat("power at start:", power_state(), "\n")
out <- parallel::mclapply(datasets, function(k) {
  tryCatch(fit_one(k), error = function(e) paste0(label, "-d", k, " FAILED: ", conditionMessage(e)))
}, mc.cores = workers, mc.preschedule = FALSE)
cat(unlist(out), sep = "\n")
cat("power at end:", power_state(), "\n")
cat("ended", now(), "\n")
