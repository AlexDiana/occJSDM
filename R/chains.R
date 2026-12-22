# Parallel MCMC chains: core budget, per-chain seeds, the single-chain
# function, the PSOCK driver and the combination helpers.
# Design: dev/superpowers/specs/2026-10-13-parallel-chains-design.md.

# Holds the prepared setup list while chains run, in the parent and in every
# worker. Package level, so that a worker can reach it by name after the task
# function arrives as a reference to the namespace.
chain_env <- new.env(parent = emptyenv())

# `available` is an argument so that the warning can be tested without
# depending on the operating system: parallel::detectCores() is documented to
# return NA when the count is unknown, and then no warning is possible.
resolve_ncores <- function(MCMCparams, available = parallel::detectCores()) {
  ncores <- get_param(MCMCparams, "ncores", 1)
  if (!is.numeric(ncores) || length(ncores) != 1L || !is.finite(ncores) ||
      ncores < 1 || ncores != floor(ncores) || ncores > .Machine$integer.max) {
    stop("MCMCparams$ncores must be a single whole number of at least 1", call. = FALSE)
  }
  ncores <- as.integer(ncores)
  if (!is.na(available) && ncores > available) {
    warning(sprintf("MCMCparams$ncores = %d exceeds the %d cores detected on this machine",
                    ncores, available), call. = FALSE)
  }
  ncores
}

# ncores is the total core budget: workers = min(nchain, ncores), each with
# floor(ncores / workers) RcppParallel threads. ncores = 1 is today's fit and
# leaves the session's thread setting alone ("ambient").
plan_chain_budget <- function(nchain, ncores) {
  workers <- as.integer(min(nchain, ncores))
  list(ncores = as.integer(ncores),
       workers = workers,
       threads_per_worker = max(1L, as.integer(floor(ncores / workers))),
       thread_setting = if (ncores == 1L) "ambient" else "budget")
}

ambient_rcpp_threads <- function() {
  env <- Sys.getenv("RCPP_PARALLEL_NUM_THREADS", unset = "")
  if (nzchar(env)) as.integer(env) else as.integer(RcppParallel::defaultNumThreads())
}

# Merge two Welford accumulators (running mean, M2 and mean likelihood per
# observation, each over n draws) exactly, with the standard pairwise formula.
# Chains are merged in chain order by merge_waic_parts(), so the result cannot
# depend on which worker produced which chain.
merge_waic_pair <- function(a, b) {
  if (is.null(a)) return(b)
  if (is.null(b)) return(a)
  n <- a$n + b$n
  delta <- b$mean_log - a$mean_log
  list(M2 = a$M2 + b$M2 + delta^2 * a$n * b$n / n,
       mean_log = a$mean_log + delta * b$n / n,
       mean_lik = (a$n * a$mean_lik + b$n * b$mean_lik) / n,
       n = n)
}

merge_waic_parts <- function(parts) {
  Reduce(merge_waic_pair, parts, accumulate = FALSE)
}

# Per-chain sums of the retained latent states, added in chain order. A name
# that is NULL or absent on either side comes out NULL, so a shape mismatch
# between chains cannot produce a silently partial sum. The result starts as
# vector("list", n) named by the union of the names, and only the non-NULL
# sums are assigned into it, so a NULL entry keeps its place and the names
# stay the same however many parts are folded in.
add_latent_sums <- function(total, part) {
  if (is.null(part)) return(total)
  if (is.null(total)) return(part)
  nms <- union(names(total), names(part))
  out <- stats::setNames(vector("list", length(nms)), nms)
  for (nm in nms) {
    if (!is.null(total[[nm]]) && !is.null(part[[nm]])) out[[nm]] <- total[[nm]] + part[[nm]]
  }
  out
}

# The fields the chain body reads from runOccJSDM()'s frame. Computed on
# 13 October 2026 with codetools::findGlobals() on the loop body, plus the
# names that analysis misses because the body also assigns them: list_data,
# and the states z and w, which runOccJSDM() sets from y before the loop for
# the binary, continuous and occupancy models (R/runOccJSDM.R:601-604) and
# which the body only assigns for the other models; plus Tr and N3, read
# inside calls. A PSOCK worker enforces completeness: a missing field is an error.
# g_b, Tr_b and coef_prior were added by hand with the occupancy coefficient
# prior (R/coef-prior.R).
chain_setup_fields <- function() c(
  "model", "jsdmModel", "threshold",
  "y", "y_NA", "z", "w", "M", "K", "P", "sumM", "sumP", "sumK", "maxP", "primerId_p",
  "idx_w_k", "idx_p_k", "idx_z_w", "list_idx",
  "n", "N", "N3", "S", "d", "g", "g_b", "gt", "ps", "ncov_theta", "ncov_psi",
  "X_theta", "X_psi", "Tr", "Tr_b",
  "list_Xs", "list_SoRSummaries",
  "list_data", "list_priors", "spatial_sd_prior", "coef_prior",
  "a_theta0", "b_theta0", "a_p", "b_p", "a_q", "b_q", "b_betatheta", "B_betatheta",
  "b0_shift",
  "nburn", "niter", "nthin", "summarisedLatentPresences")

set_chain_setup <- function(setup) {
  assign("setup", setup, envir = chain_env)
  invisible(NULL)
}

clear_chain_setup <- function() {
  if (exists("setup", envir = chain_env, inherits = FALSE)) rm("setup", envir = chain_env)
  invisible(NULL)
}

# Two seeds per chain, drawn in chain order so that chain k's seeds do not
# depend on how many chains follow it. Distinct by construction except for an
# astronomically unlikely collision, which is redrawn.
draw_chain_seeds <- function(nchain) {
  draw <- function() {
    seeds <- matrix(NA_integer_, nrow = 2L, ncol = nchain, dimnames = list(c("r", "cpp"), NULL))
    for (k in seq_len(nchain)) seeds[, k] <- sample.int(.Machine$integer.max, 2L)
    seeds
  }
  seeds <- draw()
  while (anyDuplicated(as.vector(seeds)) > 0L) seeds <- draw()
  seeds
}

save_session_rng <- function() {
  if (!exists(".Random.seed", envir = globalenv(), inherits = FALSE)) invisible(sample.int(1L))
  get(".Random.seed", envir = globalenv(), inherits = FALSE)
}

# Reset first, then restore: set.seed() with the pinned kinds clears R's
# cached Box-Muller deviate the same way in every path, and the saved state
# carries the user's kinds back with it. Registered with on.exit() in
# runOccJSDM() so it runs on every exit. Spec: "After the chains".
restore_session_rng <- function(saved) {
  set.seed(0L, kind = "Mersenne-Twister", normal.kind = "Inversion", sample.kind = "Rejection")
  assign(".Random.seed", saved, envir = globalenv())
  invisible(NULL)
}

seed_chain_rng <- function(seed_r, seed_cpp) {
  set.seed(seed_r, kind = "Mersenne-Twister", normal.kind = "Inversion", sample.kind = "Rejection")
  setOccJSDMSeed(seed_cpp)
  invisible(NULL)
}

chain_failure <- function(k, message) {
  structure(list(chain = k, message = message), class = "occJSDM_chain_failure")
}

stop_if_chain_failed <- function(res) {
  if (inherits(res, "occJSDM_chain_failure")) {
    stop(sprintf("Chain %d failed: %s", res$chain, res$message), call. = FALSE)
  }
  res
}

# The task a worker runs for one chain. Package level, so it crosses the
# socket as a namespace reference; setup is read from chain_env, which
# send_chain_setup() filled. An error comes back as a structured failure that
# names the chain, in place of the generic node error parallel would raise.
run_chain_task <- function(k, seeds) {
  tryCatch(run_one_chain(get("setup", envir = chain_env, inherits = FALSE),
                         seeds["r", k], seeds["cpp", k], k),
           error = function(e) chain_failure(k, conditionMessage(e)))
}

# The task the in-process loop runs for one chain. No tryCatch(): an error
# reaches the caller with its own class and call, so traceback() and
# options(error = recover) still reach the sampler's frame.
run_chain_direct <- function(k, seeds) {
  run_one_chain(get("setup", envir = chain_env, inherits = FALSE),
                seeds["r", k], seeds["cpp", k], k)
}

# With handle = NULL the chains run one after another in this process,
# through run_chain_direct(); otherwise on the cluster, through
# run_chain_task(). `task` is an argument so that tests can inject a failing
# or slow task into either branch.
run_chain_batch <- function(handle, batch, seeds,
                            task = if (is.null(handle)) run_chain_direct else run_chain_task) {
  if (is.null(handle)) return(lapply(batch, task, seeds = seeds))
  parallel::clusterApplyLB(handle$cl, batch, task, seeds = seeds)
}

# Workers are asked to run their BLAS single-threaded whatever ncores is; a
# BLAS thread count that varied with ncores would make results vary with it.
# These are requests the package cannot verify (spec, "Interface").
blas_thread_variables <- function() c(
  OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1", MKL_NUM_THREADS = "1",
  MKL_DOMAIN_NUM_THREADS = "MKL_DOMAIN_ALL=1", VECLIB_MAXIMUM_THREADS = "1")

# Set the thread variables in this process only while expr runs (the workers
# read them at process start), then put the previous values back.
with_worker_environment <- function(expr) {
  vars <- blas_thread_variables()
  old <- Sys.getenv(names(vars), unset = NA_character_, names = TRUE)
  on.exit({
    for (nm in names(old)) {
      if (is.na(old[[nm]])) Sys.unsetenv(nm) else do.call(Sys.setenv, as.list(stats::setNames(old[[nm]], nm)))
    }
  }, add = TRUE)
  do.call(Sys.setenv, as.list(vars))
  force(expr)
}

is_dev_loaded <- function() {
  exists(".__DEVTOOLS__", envir = asNamespace("occJSDM"), inherits = FALSE)
}

# Runs inside a fresh worker before occJSDM exists there, so it is sent with
# globalenv() as its environment and uses only base and, in the dev branch
# only, pkgload.
bootstrap_chain_worker <- function(libpaths, threads, dev_path) {
  .libPaths(libpaths)
  # The environment variable is all RcppParallel consults for the thread
  # count; setThreadOptions() would also unset RCPP_PARALLEL_STACK_SIZE, which
  # the worker inherited from the parent and keeps on purpose.
  Sys.setenv(RCPP_PARALLEL_NUM_THREADS = as.character(threads))
  if (is.null(dev_path)) {
    loadNamespace("occJSDM")
  } else {
    if (!requireNamespace("pkgload", quietly = TRUE)) {
      stop("The parent session loaded occJSDM with pkgload, but pkgload is not installed on the workers' library paths", call. = FALSE)
    }
    # compile = FALSE: never compile in a worker; load the shared object the
    # parent built. quiet = TRUE keeps the load's messages out of the progress
    # file and attach = FALSE leaves the worker's search path alone; both act
    # outside the namespace. Every other argument stays at pkgload's default
    # so that the worker's namespace holds the same functions as a parent
    # loaded with devtools::load_all(); the code fingerprint compares exactly
    # that.
    # (pkgload 1.5.3 sources test helpers into the attached package
    # environment, not the namespace, so the helpers argument cannot
    # change the fingerprint; checked 13 October 2026.)
    pkgload::load_all(dev_path, compile = FALSE, quiet = TRUE, attach = FALSE)
  }
  list(pid = Sys.getpid(), threads = Sys.getenv("RCPP_PARALLEL_NUM_THREADS"))
}

# Start-up owns its own cleanup until it hands the handle to the caller: the
# handle exists, and the on.exit() below is registered, before the cluster
# does, so an error or an interrupt anywhere in start-up reaches
# stop_chain_cluster(). While makeCluster() runs the handle has no cluster
# and no PIDs, and the process-table sweep in stop_chain_cluster() is what
# ends the workers already launched; the PIDs are fetched before the slow
# package loading so that pskill() has exact targets from then on.
# `bootstrap` is an argument only so that tests can inject a failing or slow
# bootstrap. `state` is an environment, so that every copy of the handle sees
# stop_chain_cluster() mark it stopped.
start_chain_cluster <- function(workers, threads, progress_file, bootstrap = bootstrap_chain_worker) {
  handle <- list(cl = NULL, pids = integer(0), worker_threads = character(0),
                 progress_file = progress_file, blas_threads_requested = blas_thread_variables(),
                 threads = as.integer(threads), state = new.env(parent = emptyenv()))
  started <- FALSE
  on.exit(if (!started) stop_chain_cluster(handle), add = TRUE)
  handle$cl <- with_worker_environment(parallel::makeCluster(workers, outfile = progress_file))
  handle$pids <- vapply(parallel::clusterCall(handle$cl, Sys.getpid), as.integer, integer(1))
  boot <- bootstrap
  environment(boot) <- globalenv()
  dev_path <- if (is_dev_loaded()) getNamespaceInfo("occJSDM", "path") else NULL
  info <- parallel::clusterCall(handle$cl, boot, .libPaths(), threads, dev_path)
  handle$worker_threads <- vapply(info, function(x) x$threads, character(1))
  started <- TRUE
  handle
}

send_chain_setup <- function(handle, setup) {
  parallel::clusterCall(handle$cl, set_chain_setup, setup)   # a namespace function, so no frame is serialised
  invisible(NULL)
}

# Four things identify a build: namespace path, version, the loaded shared
# object's md5, and a digest of every function's deparsed code. Functions
# only: native-routine bindings carry process-specific pointers (spec,
# "Build identity check"). The names are sorted by radix, which is the C
# locale's order whatever the session's collation: a parent that changed
# LC_COLLATE would otherwise order them differently from a fresh worker.
# scipen is pinned to its default for the same reason: deparse() formats
# numeric literals through it, so a parent with scipen = 999 would write
# 1e-12 as 0.000000000001 where a fresh worker does not. digits, OutDec,
# width and keep.source do not change deparse()'s output (checked
# 13 October 2026).
package_fingerprint <- function() {
  old <- options(scipen = 0L)
  on.exit(options(old), add = TRUE)
  ns <- asNamespace("occJSDM")
  nms <- sort(ls(ns, all.names = TRUE, sorted = FALSE), method = "radix")
  funs <- nms[vapply(nms, function(n) is.function(get(n, envir = ns)), logical(1))]
  text <- unlist(lapply(funs, function(n) c(n, deparse(get(n, envir = ns)))))
  tmp <- tempfile()
  on.exit(unlink(tmp), add = TRUE)
  writeLines(text, tmp)
  dll <- getLoadedDLLs()[["occJSDM"]]
  list(path = normalizePath(getNamespaceInfo(ns, "path")),
       version = as.character(getNamespaceVersion(ns)),
       dll_md5 = unname(tools::md5sum(dll[["path"]])),
       code_md5 = unname(tools::md5sum(tmp)))
}

compare_fingerprints <- function(parent, worker, index) {
  for (field in c("path", "version", "dll_md5", "code_md5")) {
    if (!identical(parent[[field]], worker[[field]])) {
      stop(sprintf(paste0("Worker %d loaded a different occJSDM build (%s differs): parent %s, worker %s. ",
                          "Reload or reinstall so that the parent and the workers run the same code."),
                   index, field, parent$path, worker$path), call. = FALSE)
    }
  }
  invisible(TRUE)
}

check_worker_builds <- function(handle) {
  parent <- package_fingerprint()
  workers <- parallel::clusterCall(handle$cl, package_fingerprint)
  for (i in seq_along(workers)) compare_fingerprints(parent, workers[[i]], i)
  invisible(TRUE)
}

# On R 4.6.1 stopCluster() sends "DONE" to every node before it closes any
# socket, so a throw at one broken node leaves every socket open; and it then
# waits up to 5 s for the workers to close theirs, which busy workers do not
# do. try() catches the throw but not a second interrupt in that wait, so the
# kill and the socket close are registered with on.exit() before
# stopCluster() is called: pskill() is what guarantees that no worker
# survives, including one that is mid-chain and would otherwise only read the
# stop message when its chain finished. Sockets left open would be closed
# later by the garbage collector, with a warning at some unrelated point.
# A second call returns at once, so a node's stale connection object can
# never write into a connection that has since taken its number. A handle
# whose PIDs were never fetched, because start-up ended inside makeCluster()
# or in the PID call itself, has its workers found by progress file instead.
stop_chain_cluster <- function(handle) {
  if (is.null(handle) || isTRUE(handle$state$stopped)) return(invisible(NULL))
  on.exit({
    assign("stopped", TRUE, envir = handle$state)
    pids <- if (length(handle$pids)) handle$pids else find_chain_workers(handle$progress_file)
    if (length(pids)) tools::pskill(pids)
    for (node in handle$cl) if (is_live_connection(node$con)) try(close(node$con), silent = TRUE)
  }, add = TRUE)
  assign("stopped", TRUE, envir = handle$state)
  if (!is.null(handle$cl)) try(parallel::stopCluster(handle$cl), silent = TRUE)
  invisible(NULL)
}

# The workers of one fit, found in the process table without their PIDs. A
# PSOCK worker's command line names its progress file as OUT=<file>, a fresh
# tempfile for every fit, and calls parallel's socket worker (.workRSOCK;
# .slaveRSOCK before R 4.0); both are required, so that a process whose
# command line merely quotes the file name, such as a shell wrapper around a
# command that names it, cannot match. The guard on the file name matters:
# "OUT=" alone would match every PSOCK worker on the machine. Unix only. On Windows nothing is found,
# and a worker abandoned inside makeCluster() ends by itself: one that never
# connected gives up after parallel's setup_timeout, 120 s by default, and
# one that had connected exits when the parent's garbage collector closes
# its socket.
find_chain_workers <- function(progress_file) {
  if (.Platform$OS.type != "unix" || !is.character(progress_file) ||
      length(progress_file) != 1L || is.na(progress_file) || !nzchar(progress_file)) {
    return(integer(0))
  }
  out <- tryCatch(suppressWarnings(system2("ps", c("-e", "-o", "pid=", "-o", "args="), stdout = TRUE, stderr = FALSE)),
                  error = function(e) character(0))
  hit <- grepl(paste0("OUT=", progress_file), out, fixed = TRUE) & grepl("RSOCK", out, fixed = TRUE)
  pids <- suppressWarnings(as.integer(sub("^[[:space:]]*([0-9]+)[[:space:]].*$", "\\1", out[hit])))
  pids[!is.na(pids) & pids != Sys.getpid()]
}

# TRUE when con is still open as this very connection. R reuses a closed
# connection's number and does not check it, so close() on a stale
# connection object would close whichever connection holds the number now.
is_live_connection <- function(con) {
  current <- tryCatch(getConnection(as.integer(con)), error = function(e) NULL)
  !is.null(current) && identical(attr(current, "conn_id"), attr(con, "conn_id"))
}

# ncores > 1 with one chain runs in process with the session's RcppParallel
# count set to the budget for the fit; the returned function puts it back.
# Only the thread-count variable is touched. RcppParallel::setThreadOptions()
# itself does nothing but set or unset RCPP_PARALLEL_NUM_THREADS and
# RCPP_PARALLEL_STACK_SIZE (checked 13 October 2026), and with its default
# stackSize = "auto" it unsets the stack size, so calling it here would clear
# a custom stack size the session had set for other RcppParallel work.
pin_session_threads <- function(threads) {
  old <- Sys.getenv("RCPP_PARALLEL_NUM_THREADS", unset = NA_character_)
  Sys.setenv(RCPP_PARALLEL_NUM_THREADS = as.character(threads))
  function() {
    if (is.na(old)) Sys.unsetenv("RCPP_PARALLEL_NUM_THREADS") else Sys.setenv(RCPP_PARALLEL_NUM_THREADS = old)
    invisible(NULL)
  }
}

drop_execution <- function(fit) {
  fit$infos$execution <- NULL
  fit
}

# One chain, from its starting values to its last retained draw. Everything
# the body reads arrives in setup and is unpacked into this frame, so the
# moved code runs unchanged. The chain's randomness is fixed by its two seeds
# alone: it does not continue any other chain's stream, in process or not.
run_one_chain <- function(setup, seed_r, seed_cpp, chain) {
  started <- proc.time()[["elapsed"]]
  # Unpack setup, one field per line in the order of chain_setup_fields(), from
  # which this block was generated: keep the two in step when a field changes.
  # Explicit assignments rather than list2env(), so that R CMD check's code
  # analysis sees every name defined here. A NULL field assigns NULL.
  model <- setup$model
  jsdmModel <- setup$jsdmModel
  threshold <- setup$threshold
  y <- setup$y
  y_NA <- setup$y_NA
  z <- setup$z
  w <- setup$w
  M <- setup$M
  K <- setup$K
  P <- setup$P
  sumM <- setup$sumM
  sumP <- setup$sumP
  sumK <- setup$sumK
  maxP <- setup$maxP
  primerId_p <- setup$primerId_p
  idx_w_k <- setup$idx_w_k
  idx_p_k <- setup$idx_p_k
  idx_z_w <- setup$idx_z_w
  list_idx <- setup$list_idx
  n <- setup$n
  N <- setup$N
  N3 <- setup$N3
  S <- setup$S
  d <- setup$d
  g <- setup$g
  g_b <- setup$g_b
  gt <- setup$gt
  ps <- setup$ps
  ncov_theta <- setup$ncov_theta
  ncov_psi <- setup$ncov_psi
  X_theta <- setup$X_theta
  X_psi <- setup$X_psi
  Tr <- setup$Tr
  Tr_b <- setup$Tr_b
  list_Xs <- setup$list_Xs
  list_SoRSummaries <- setup$list_SoRSummaries
  list_data <- setup$list_data
  list_priors <- setup$list_priors
  spatial_sd_prior <- setup$spatial_sd_prior
  coef_prior <- setup$coef_prior
  a_theta0 <- setup$a_theta0
  b_theta0 <- setup$b_theta0
  a_p <- setup$a_p
  b_p <- setup$b_p
  a_q <- setup$a_q
  b_q <- setup$b_q
  b_betatheta <- setup$b_betatheta
  B_betatheta <- setup$B_betatheta
  b0_shift <- setup$b0_shift
  nburn <- setup$nburn
  niter <- setup$niter
  nthin <- setup$nthin
  summarisedLatentPresences <- setup$summarisedLatentPresences
  seed_chain_rng(seed_r, seed_cpp)

  # ---- moved from runOccJSDM(): chain output, starting values, iteration loop ----
  # (lines 1055 to 1366 of R/runOccJSDM.R before this change, edited per the plan)
    # chain output
    {
      if(model %in% c("occupancy","two_stage")){
        beta_theta_output_chain <- array(NA, dim = c(ncov_theta, S, niter))
        theta0_output_chain <- array(NA, dim = c(S, niter))
        if(!summarisedLatentPresences){
          z_output_chain <- array(NA, dim = c(n, S, niter))
          psi_output_chain <- array(NA, dim = c(n, S, niter))
        }
      }

      if(model == "two_stage"){
        p_output_chain <- array(NA, dim = c(maxP, S, niter))
        q_output_chain <- array(NA, dim = c(maxP, S, niter))
      }

      # jsdm params
      {
        B0_output_chain <- array(NA, dim = c(S, niter))
        B_output_chain <- array(NA, dim = c(ncov_psi, S, niter))
        G_output_chain <- array(NA, dim = c(g_b, ncov_psi, niter))
        A_output_chain <- array(NA, dim = c(S, gt, niter))
        C_output_chain <- array(NA, dim = c(gt, ncov_psi, niter))
        Bs_output_chain <- array(NA, dim = c(ps, S, niter))
        Gs_output_chain <- array(NA, dim = c(g, ps, niter))
        As_output_chain <- array(NA, dim = c(S, gt, niter))
        Cs_output_chain <- array(NA, dim = c(gt, ps, niter))
        U_output_chain <- array(NA, dim = c(n, d, niter))
        L_output_chain <- array(NA, dim = c(d, S, niter))
        sigmab_output_chain <- rep(NA, niter)
        sigmabs_output_chain <- rep(NA, niter)
        sigmah_output_chain <- rep(NA, niter)
        idx_ls_output_chain <- rep(NA, niter)
        tau_output_chain <- matrix(NA, S, niter)
        varPart_output_chain <-  array(NA, dim = c(S, 4, niter))
        # Only b0_prior = "community" estimates mu_b0.
        community_b0 <- identical(list_priors$intercept_prior$type, "community")
        mu_b0_output_chain <- if (community_b0) rep(NA, niter) else NULL
        estimate_sigma_b0 <- isTRUE(list_priors$intercept_prior$estimate_sd)
        sigma_b0_output_chain <- if (estimate_sigma_b0) rep(NA, niter) else NULL
        # Count fits only: each species' size, and the number of zeros in one
        # replicate dataset drawn at each kept iteration.
        if (model == "counts") {
          size_output_chain <- matrix(NA, S, niter)
          zeros_output_chain <- matrix(NA, S, niter)
          if (identical(list_data$count[["size_prior"]], "community")) {
            size_mean_output_chain <- rep(NA, niter)
            size_sd_output_chain <- rep(NA, niter)
          }
          tau0_community <- identical(list_data$count[["tau0_prior"]], "community")
          if (tau0_community) {
            tau0_mean_output_chain <- rep(NA, niter)
            tau0_sd_output_chain <- rep(NA, niter)
          }
        }
        # The shared-predictor count model (countModel$occupancy = TRUE):
        # tau_0 and tau, and the occupancy state and probability stored as an
        # occupancy fit stores them, with the expected count where present
        # per unit of effort beside psi.
        count_occ <- identical(jsdmModel, "counts_occupancy")
        if (count_occ) {
          count_tau0_output_chain <- matrix(NA, S, niter)
          count_tau_output_chain <- matrix(NA, S, niter)
          if (!summarisedLatentPresences) {
            z_output_chain <- array(NA, dim = c(n, S, niter))
            psi_output_chain <- array(NA, dim = c(n, S, niter))
            count_present_output_chain <- array(NA, dim = c(n, S, niter))
          }
        }
        # Only a fit with embedding columns estimates their scales.
        embedding_b <- identical(coef_prior$type, "grouped") && any(coef_prior$is_emb)
        sigmaemb_output_chain <- if (embedding_b) rep(NA, niter) else NULL
        lambda_output_chain <- if (embedding_b)
          array(NA, dim = c(sum(coef_prior$is_emb), niter)) else NULL
      }

    }

    # Per-chain sums of the retained latent states and per-chain WAIC
    # accumulators. The parent combines them in chain order.
    z_sum <- psi_sum <- theta_sum <- w_sum <- count_present_sum <- NULL
    if (model %in% c("occupancy", "two_stage")) {
      if (summarisedLatentPresences) {
        z_sum <- matrix(0, n, S)
        psi_sum <- matrix(0, n, S)
      }
      theta_sum <- matrix(0, N, S)
    }
    if (model == "two_stage") w_sum <- matrix(0, N, S)
    if (count_occ && summarisedLatentPresences) {
      z_sum <- matrix(0, n, S)
      psi_sum <- matrix(0, n, S)
      count_present_sum <- matrix(0, n, S)
    }
    # A count fit has one WAIC term per observed cell (sample row and species),
    # at the same places in every iteration; a missing count has none. A
    # shared-predictor fit has one per site and species with at least one
    # count that is not missing, with the occupancy state summed out.
    count_observed <- if (model == "counts") which(!is.na(as.vector(list_data$count$y))) else NULL
    if (count_occ) {
      count_observed <- which(as.vector(count_site_sum(1 * !is.na(list_data$count$y),
                                                       list_data$count$site_index, n) > 0))
    }
    list_waic_jsdm <- create_waic_quantities(if (model == "counts") length(count_observed) else n * S)
    list_waic_w <- if (model %in% c("occupancy", "two_stage")) create_waic_quantities(N * S) else NULL
    list_waic_y <- if (model == "two_stage") create_waic_quantities(N3 * S) else NULL
    currentWAICiter <- 1

    # starting values
    {
      if(model == "two_stage"){

        w <- matrix(NA, N, S)

        for (s in 1:S) {
          for (i in 1:n) {
            for (m in 1:M[i]) {
              idx_im1 <- sumK[sumP[sumM[i] + m] + 1] + 1
              idx_im2 <- sumK[sumP[sumM[i] + m] + P[sumM[i] + m]] +
                K[sumP[sumM[i] + m] + P[sumM[i] + m]]
              y_subset <- y[idx_im1:idx_im2,s]
              y_subset <- y_subset[!is.na(y_subset)]
              if(length(y_subset) > 0){
                w[sumM[i] + m,s] <- as.numeric(any(y_subset > 0))
              } else {
                w[sumM[i] + m,s] <- 1
              }
            }
          }
        }

        c_imk <- array(as.numeric(y > 0), dim = dim(y), dimnames = dimnames(y))

        p <- matrix(.9, maxP, S)
        q <- matrix(.05, maxP, S)

        y_pos <- (y > 0)

      }

      if(model %in% c("occupancy","two_stage")){

        z <- matrix(NA, n, S)

        for (s in 1:S) {
          for (i in 1:n) {
            idx_i1 <- sumM[i] + 1
            idx_i2 <- sumM[i] + M[i]

            z[i,s] <- as.numeric(any(w[idx_i1:idx_i2, s] > 0))
          }
        }

        beta_theta <- matrix(0, ncov_theta, S)
        theta <- computeTheta(X_theta, beta_theta)
        theta0 <- rep(.05, S)
      }

      # jsdmParams
      {
        B0 <- rep(0, S)
        B <- matrix(0, ncov_psi, S)
        Bs <- matrix(0, ps, S)
        L <- matrix(1, d, S)
        diag(L) <- 1
        L[lower.tri(L)] <- 0
        G <- matrix(0, g_b, ncov_psi)
        C <- matrix(1, gt, ncov_psi)
        diag(C) <- 1
        C[lower.tri(C)] <- 0
        A <- matrix(0, S, gt)
        Gs <- matrix(0, g, ps)
        Cs <- matrix(1, gt, ps)
        diag(Cs) <- 1
        Cs[lower.tri(Cs)] <- 0
        As <- matrix(0, S, gt)
        U <- matrix(0, n, d)
        sigma_b <- 1
        list_scales <- coef_scales_start(coef_prior, ncov_psi)
        # Grouped prior only: embedding columns of C start at their prior
        # scale. Under the fixed prior C comes back as it went in.
        C <- coef_C_start(coef_prior, C, list_scales$lambda)
        sigma_bs <- if (identical(spatial_sd_prior$type,"half_cauchy"))
          spatial_sd_prior$scale else .001
        sigma_h <- 1
        idx_ls <- 3 # dim(list_SoRSummaries$Ks_all)[3][5]
        tau <- rep(1, S)

        Bt <- t(B) - computeBtcoef(G, Tr_b, A, C, matrix(0, S, ncov_psi))
        Bst <- t(Bs) - computeBtcoef(Gs, Tr, As, Cs, matrix(0, S, ps))

        Ks <- matrix(list_SoRSummaries$Ks_all[,,idx_ls],nrow=n)

        list_jSDMparams <- list(
          "B0" = B0,
          "B" = B,
          "G" = G,
          "A" = A,
          "C" = C,
          "Bt" = Bt,
          "Bs" = Bs,
          "Gs" = Gs,
          "As" = As,
          "Cs" = Cs,
          "Bst" = Bst,
          "U" = U,
          "L" = L,
          "sigma_b" = sigma_b,
          "sigma_emb" = list_scales$sigma_emb,
          "lambda" = list_scales$lambda,
          "sigma_bs" = sigma_bs,
          "sigma_h" = sigma_h,
          "idx_ls" = idx_ls,
          "tau" = tau,
          "mu_b0" = 0
        )
        # The scale-expansion moves (R/coef-prior.R). NULL, so no element
        # is added, unless this is a grouped binary fit with embedding columns.
        list_jSDMparams$axis_move <- axis_move_start(coef_prior, model)
        axis_on <- !is.null(list_jSDMparams$axis_move)
        if (axis_on) {
          axis_accepted <- list(burnin = integer(sum(coef_prior$is_emb)),
                                kept = integer(sum(coef_prior$is_emb)))
          sigma_accepted <- list(burnin = 0L, kept = 0L)
          sigma_b_accepted <- list(burnin = integer(2), kept = integer(2))
          # The staged burn-in: sigma_emb starts at, and is held at, a small
          # value for the first half of burn-in (axis_hold_sweeps()).
          axis_hold <- axis_hold_sweeps(nburn)
          if (axis_hold > 0L) list_jSDMparams$sigma_emb <- axis_hold_value(coef_prior)
        }

        list_psiCoef <- computePsiCoef(
          X_psi, Ks, list_Xs$Xs_centers, Tr,
          B0, G, A, C, Bt,
          Gs, As, Cs, Bst,
          U, L, Tr_b = Tr_b)

      }

      psi <- logistic(list_psiCoef$eta)
      eta <- list_psiCoef$eta

      # The negative-binomial size of a count fit, one per species
      # (R/count_pieces.R). Its random-walk step adapts during burn-in; the
      # accepted proposals are counted after burn-in.
      if (model == "counts") {
        count_data <- list_data$count
        count_include <- matrix(TRUE, nrow(count_data$y), S)
        list_jSDMparams$size <- rep(1, S)
        size_step <- rep(count_size_initial_step, S)
        size_t <- 0L
        size_accepted_kept <- integer(S)
        # The community prior on the log sizes: its mean and variance start
        # at the mean of their hyperpriors and 1.
        size_community <- identical(count_data[["size_prior"]], "community")
        if (size_community) {
          size_m <- count_size_community_hyper$m_mean
          size_s2 <- 1
        }
      }
      # The shared-predictor count model: tau_0 and tau start at 0 and 1.
      if (count_occ) {
        list_jSDMparams$count_tau0 <- rep(0, S)
        list_jSDMparams$count_tau <- rep(1, S)
        # The mean of the tau_0 prior: 0, or under count_tau0_prior =
        # "community" its current draw (updated after each coefficient update).
        count_tau0_mean <- if (is.null(count_data$tau0_mean)) 0 else count_data$tau0_mean
        count_zeros <- if (is.null(count_data$zeros)) "mixed" else count_data$zeros
        # The interweaving step for tau (R/count_moves.R): one step per
        # species, adapted during burn-in; acceptances counted after burn-in.
        interweave_on <- isTRUE(count_data$moves$interweave)
        interweave_step <- rep(count_interweave_initial_step, S)
        interweave_t <- 0L
        interweave_accepted_kept <- integer(S)
        centre_on <- isTRUE(count_data$moves$centre)
        centre_step <- rep(count_interweave_initial_step, S)
        centre_t <- 0L
        centre_accepted_kept <- integer(S)
        # The intercept shift moves (R/count_moves.R): "compensated" runs
        # the compensated move, "both" that and then the recomputing move.
        # Each makes b0_shift's default number of proposals per iteration
        # with a proposal sd that starts at b0_shift_initial_sd(S) and adapts
        # during burn-in.
        count_shift_mode <- count_data$moves$shift
        count_shift_proposals <- 5L
        shift_moves <- switch(count_shift_mode, none = character(0),
                              compensated = "compensated", both = c("compensated", "recompute"))
        count_shift_state <- lapply(stats::setNames(shift_moves, shift_moves), function(move)
          list(sd = b0_shift_initial_sd(S), t = 0L,
               accepted = c(burnin = 0L, kept = 0L), proposed = c(burnin = 0L, kept = 0L)))
      }

      # The collapsed shift of mu_b0 and the B0 (R/b0_shift.R), on only with
      # b0_prior = "community" in an occupancy or two-stage fit. Its proposal
      # sd starts at b0_shift_initial_sd(S) and adapts during burn-in unless
      # the user set it; the counters feed infos$b0_shift.
      shift_on <- isTRUE(b0_shift$enabled)
      if (shift_on) {
        shift_adapt <- is.null(b0_shift$sd)
        shift_sd <- if (shift_adapt) b0_shift_initial_sd(S) else b0_shift$sd
        shift_t <- 0L
        shift_accepted <- c(burnin = 0L, kept = 0L)
        shift_proposed <- c(burnin = 0L, kept = 0L)
      }

    }

    for (iter in 1:(nburn + niter * nthin)) {

      if(iter > nburn){
        currentIter <- (iter - nburn) / nthin
        if(currentIter %% 100 == 0){
          message(paste0("Chain ", chain, " - Iteration ",currentIter))
        }
      } else {
        if(iter %% 100 == 0){
          message(paste0("Chain ", chain, " - Burn in Iteration ",iter))
        }
      }

      # shift mu_b0 and every B0 together, with z integrated out, so that the
      # z draw that follows comes from its full conditional at the shifted
      # predictor
      if (shift_on) {
        pair <- b0_shift_pair_loglik(w, theta, theta0, idx_z_w, n)
        st <- b0_shift_step(list_jSDMparams$B0, list_jSDMparams$mu_b0, eta,
                            pair$l1, pair$l0, list_priors$intercept_prior,
                            sd = shift_sd, proposals = b0_shift$proposals,
                            adapt = shift_adapt && iter <= nburn, t = shift_t)
        list_jSDMparams$B0 <- st$B0
        list_jSDMparams$mu_b0 <- st$mu_b0
        eta <- st$eta
        psi <- logistic(eta)
        list_jSDMparams$eta <- eta
        list_jSDMparams$psi <- psi
        shift_sd <- st$sd
        shift_t <- st$t
        phase <- if (iter <= nburn) "burnin" else "kept"
        shift_accepted[[phase]] <- shift_accepted[[phase]] + st$accepted
        shift_proposed[[phase]] <- shift_proposed[[phase]] + b0_shift$proposals
      }

      # The shared-predictor count model: the log-likelihood of each site's
      # counts given presence and given absence, at the current state; then
      # the occupancy state from its full conditional.
      if (count_occ) {
        count_ll <- count_occupancy_loglik(
          count_data$y,
          count_log_mean(count_abundance_predictor(eta, list_jSDMparams$count_tau0,
                                                   list_jSDMparams$count_tau),
                         count_data$site_index, count_data$log_effort),
          list_jSDMparams$size, count_data$site_index, n, zeros = count_zeros)
        # The interweaving step, with the occupancy state summed out. It
        # rescales each species' own coefficients and predictor against its
        # tau; the trait regression and the community mean are held and
        # enter through the prior means, laid out as spatial_range_logweights()
        # lays out the prior of the same rows.
        if (interweave_on) {
          p_cov <- ncol(X_psi)
          p_sp <- nrow(list_jSDMparams$Bs)
          zero_Bt <- matrix(0, S, p_cov)
          zero_Bst <- matrix(0, S, p_sp)
          M_B <- t(computeBtcoef(list_jSDMparams$G, Tr_b, list_jSDMparams$A,
                                 list_jSDMparams$C, zero_Bt))
          M_Bs <- t(computeBtcoef(list_jSDMparams$Gs, Tr, list_jSDMparams$As,
                                  list_jSDMparams$Cs, zero_Bst))
          own_sds <- coef_prior_sds(coef_prior, list_jSDMparams$sigma_b, list_jSDMparams$sigma_emb,
                                    list_jSDMparams$lambda, ncol(Tr_b), p_cov)
          own <- rbind(as.vector(list_jSDMparams$B0), list_jSDMparams$B, list_jSDMparams$L, list_jSDMparams$Bs)
          own_mean <- rbind(rep(list_jSDMparams$mu_b0, S), matrix(M_B, p_cov, S),
                            matrix(0, d, S), matrix(M_Bs, p_sp, S))
          own_sd <- c(list_priors$intercept_prior$sd, rep_len(own_sds$b, p_cov), rep(1, d),
                      rep(list_jSDMparams$sigma_bs, p_sp))
          st_iw <- count_interweave_step(own, list_jSDMparams$count_tau, eta,
                                         count_ll$l1, count_ll$l0, own_mean, own_sd,
                                         count_data$tau_sd, interweave_step,
                                         adapt = iter <= nburn, t = interweave_t)
          own <- st_iw$own
          list_jSDMparams$B0[] <- own[1, ]
          list_jSDMparams$B <- own[1 + seq_len(p_cov), , drop = FALSE]
          list_jSDMparams$L <- own[1 + p_cov + seq_len(d), , drop = FALSE]
          list_jSDMparams$Bs <- own[1 + p_cov + d + seq_len(p_sp), , drop = FALSE]
          list_jSDMparams$Bt <- t(list_jSDMparams$B) -
            computeBtcoef(list_jSDMparams$G, Tr_b, list_jSDMparams$A, list_jSDMparams$C, zero_Bt)
          list_jSDMparams$Bst <- t(list_jSDMparams$Bs) -
            computeBtcoef(list_jSDMparams$Gs, Tr, list_jSDMparams$As, list_jSDMparams$Cs, zero_Bst)
          list_jSDMparams$count_tau <- st_iw$tau
          eta <- st_iw$eta
          psi <- logistic(eta)
          list_jSDMparams$eta <- eta
          list_jSDMparams$psi <- psi
          interweave_step <- st_iw$step
          interweave_t <- st_iw$t
          if (iter > nburn) interweave_accepted_kept <- interweave_accepted_kept + st_iw$accepted
        }
        # The centring move, per species, with the occupancy state summed
        # out: the intercept and the predictor move by d and tau_0 by
        # -tau * d, so l1 does not change.
        if (centre_on) {
          st_ce <- count_centre_step(as.vector(list_jSDMparams$B0), list_jSDMparams$count_tau0,
                                     list_jSDMparams$count_tau, eta, count_ll$l1, count_ll$l0,
                                     list_jSDMparams$mu_b0, list_priors$intercept_prior$sd,
                                     count_data$tau0_sd, centre_step,
                                     adapt = iter <= nburn, t = centre_t,
                                     tau0_mean = count_tau0_mean)
          list_jSDMparams$B0[] <- st_ce$b0
          list_jSDMparams$count_tau0 <- st_ce$tau0
          eta <- st_ce$eta
          psi <- logistic(eta)
          list_jSDMparams$eta <- eta
          list_jSDMparams$psi <- psi
          centre_step <- st_ce$step
          centre_t <- st_ce$t
          if (iter > nburn) centre_accepted_kept <- centre_accepted_kept + st_ce$accepted
        }
        # The intercept shift moves, with the occupancy state summed out:
        # the compensated move leaves tau_0 + tau * eta and so l1 alone; the
        # recomputing move changes l1, which the occupancy draw then uses.
        shift_phase <- if (iter <= nburn) "burnin" else "kept"
        if ("compensated" %in% shift_moves) {
          cs <- count_shift_state$compensated
          st_cs <- count_shift_compensated(list_jSDMparams$B0, list_jSDMparams$mu_b0,
                                           list_jSDMparams$count_tau0, list_jSDMparams$count_tau,
                                           eta, count_ll$l1, count_ll$l0, list_priors$intercept_prior,
                                           count_data$tau0_sd, sd = cs$sd,
                                           proposals = count_shift_proposals,
                                           adapt = iter <= nburn, t = cs$t,
                                           tau0_mean = count_tau0_mean)
          list_jSDMparams$B0 <- st_cs$B0
          list_jSDMparams$mu_b0 <- st_cs$mu_b0
          list_jSDMparams$count_tau0 <- st_cs$tau0
          eta <- st_cs$eta
          cs$sd <- st_cs$sd
          cs$t <- st_cs$t
          cs$accepted[[shift_phase]] <- cs$accepted[[shift_phase]] + st_cs$accepted
          cs$proposed[[shift_phase]] <- cs$proposed[[shift_phase]] + count_shift_proposals
          count_shift_state$compensated <- cs
        }
        if ("recompute" %in% shift_moves) {
          cr <- count_shift_state$recompute
          shift_loglik <- function(e) count_occupancy_loglik(
            count_data$y,
            count_log_mean(count_abundance_predictor(e, list_jSDMparams$count_tau0,
                                                     list_jSDMparams$count_tau),
                           count_data$site_index, count_data$log_effort),
            list_jSDMparams$size, count_data$site_index, n, zeros = count_zeros)
          st_cr <- count_shift_recompute(list_jSDMparams$B0, list_jSDMparams$mu_b0, eta,
                                         shift_loglik, list_priors$intercept_prior, sd = cr$sd,
                                         proposals = count_shift_proposals,
                                         adapt = iter <= nburn, t = cr$t)
          list_jSDMparams$B0 <- st_cr$B0
          list_jSDMparams$mu_b0 <- st_cr$mu_b0
          eta <- st_cr$eta
          count_ll$l1 <- st_cr$l1
          cr$sd <- st_cr$sd
          cr$t <- st_cr$t
          cr$accepted[[shift_phase]] <- cr$accepted[[shift_phase]] + st_cr$accepted
          cr$proposed[[shift_phase]] <- cr$proposed[[shift_phase]] + count_shift_proposals
          count_shift_state$recompute <- cr
        }
        if (length(shift_moves)) {
          psi <- logistic(eta)
          list_jSDMparams$eta <- eta
          list_jSDMparams$psi <- psi
        }
        # Zeros as absences: the state is fixed by the data (present exactly
        # where a count is positive), and m, the number of all-zero copies of
        # each present site, is drawn at the current state for the working
        # response (R/count_occupancy.R).
        if (count_zeros == "absence") {
          count_ll <- count_occupancy_loglik(
            count_data$y,
            count_log_mean(count_abundance_predictor(eta, list_jSDMparams$count_tau0,
                                                     list_jSDMparams$count_tau),
                           count_data$site_index, count_data$log_effort),
            list_jSDMparams$size, count_data$site_index, n, zeros = count_zeros)
        }
        z <- count_occupancy_z(eta, count_ll$l1, count_ll$l0)
        if (count_zeros == "absence") {
          list_data$count_m <- count_truncation_draw(count_ll$log_p0) * z
        }
      }

      # sample z
      if(model %in% c("occupancy","two_stage")){
        z <- sample_z_cpp_parallel(w, psi, theta, theta0, M, sumM)
      }

      # sample jsdm coef
      {
        list_data$z <- z
        if (axis_on) {
          list_jSDMparams$axis_move$adapt <- iter <= nburn
          list_jSDMparams$axis_move$hold <- iter <= axis_hold
        }

        list_jSDMparams <- update_jSDMcoef(
          list_data,
          list_jSDMparams,
          list_priors,
          list_Xs,
          list_SoRSummaries,
          model = jsdmModel,
          computeVarPart = (iter > nburn & (iter - nburn) %% nthin == 0)
        )
        psi <- list_jSDMparams$psi
        eta <- list_jSDMparams$eta
        # sigma_b0 = "estimate": every later step reads the prior sd from here.
        if (estimate_sigma_b0) list_priors$intercept_prior$sd <- list_jSDMparams$sigma_b0
        # count_tau0_prior = "community": the mean and sd of the tau_0 prior,
        # from the tau_0 just drawn; the moves below and the next tau draw
        # read them from count_data and list_data$count.
        if (count_occ && tau0_community) {
          st_t0 <- count_tau0_community_draw(list_jSDMparams$count_tau0, count_data$tau0_sd^2)
          count_data$tau0_mean <- list_data$count$tau0_mean <- st_t0$m
          count_data$tau0_sd <- list_data$count$tau0_sd <- sqrt(st_t0$s2)
        }
        if (count_occ && tau0_community) count_tau0_mean <- count_data$tau0_mean
        if (axis_on) {
          axis_phase <- if (iter <= nburn) "burnin" else "kept"
          axis_accepted[[axis_phase]] <- axis_accepted[[axis_phase]] +
            list_jSDMparams$axis_move$accepted
          sigma_accepted[[axis_phase]] <- sigma_accepted[[axis_phase]] +
            list_jSDMparams$axis_move$sigma_accepted
          sigma_b_accepted[[axis_phase]] <- sigma_b_accepted[[axis_phase]] +
            list_jSDMparams$axis_move$sigma_b_accepted
        }
      }

      # sample the size of a count fit, with the Polya-Gamma weights summed
      # out. update_jSDMcoef() draws fresh weights from the new size at its
      # next call, so no step uses the old weights after this one.
      if (model == "counts") {
        if (count_occ) {
          # the size of the shared-predictor model, over the occupied cells
          log_mean <- count_log_mean(count_abundance_predictor(eta, list_jSDMparams$count_tau0,
                                                               list_jSDMparams$count_tau),
                                     count_data$site_index, count_data$log_effort)
          count_include <- z[count_data$site_index, , drop = FALSE] == 1
          size_site_index <- if (count_zeros == "absence") count_data$site_index else NULL
        } else {
          log_mean <- count_log_mean(eta, count_data$site_index, count_data$log_effort)
        }
        st_size <- count_size_step(list_jSDMparams$size, count_data$y, log_mean, count_include,
                                   count_data$size_prior_sd, size_step,
                                   adapt = iter <= nburn, t = size_t,
                                   site_index = if (count_occ) size_site_index else NULL,
                                   prior = if (size_community) list(mean = size_m, sd = sqrt(size_s2)))
        list_jSDMparams$size <- st_size$r
        if (size_community) {
          st_m <- count_size_community_draw(list_jSDMparams$size, size_s2)
          size_m <- st_m$m
          size_s2 <- st_m$s2
        }
        size_step <- st_size$step
        size_t <- st_size$t
        if (iter > nburn) size_accepted_kept <- size_accepted_kept + st_size$accepted
      }

      # sample w
      if(model == "two_stage"){
        if(threshold > 0){

          w <- sample_w_cim_cipp_parallel(y, y_NA, theta, theta0, p, q,
                                 M, K, sumP, sumM, sumK, P, primerId_p, maxP, z)

        }
      }

      # sample cimk
      if(model == "two_stage"){
        if (threshold > 0) {

          w_all <- w[idx_w_k,,drop=F]

          # faster way to assign c_imk to 1 if logy1 > 0 for w_all = 1 and to 2
          # if log1 > 0 when w_all = 0
          c_imk <- y_pos * (2 - (w_all == 1))

        }
      }

      # sample theta
      if(model %in% c("occupancy","two_stage")){
        # beta_theta <- sample_betatheta_cpp(w, z, beta_theta, idx_z_w, X_theta,
        #                                    b_betatheta, B_betatheta)
        beta_theta <- sample_betatheta_cpp_parallel(w, z, beta_theta, idx_z_w, X_theta,
                                           b_betatheta, B_betatheta)
        theta <- computeTheta(X_theta, beta_theta)
      }

      # sample pq
      if(model == "two_stage"){
        list_pq <- sample_pq_cpp_parallel(c_imk, y_NA, w, idx_p_k, idx_w_k, maxP, a_p, b_p, a_q, b_q)
        p <- list_pq$p
        q <- list_pq$q
      }

      # sample theta0
      if(model %in% c("occupancy","two_stage")){
        theta0 <- sample_theta0(z, w, idx_z_w, a_theta0, b_theta0)
      }

      {

        if(iter > nburn & (iter - nburn) %% nthin == 0){
          currentIter <- (iter - nburn) / nthin

          if(model %in% c("occupancy","two_stage")){
            beta_theta_output_chain[,,currentIter] <- beta_theta
            theta0_output_chain[,currentIter] <- theta0
            if(summarisedLatentPresences){
              z_sum <- z_sum + z
              psi_sum <- psi_sum + psi
            } else {
              z_output_chain[,,currentIter] <- z
              psi_output_chain[,,currentIter] <- psi
            }
            theta_sum <- theta_sum + theta
          }

          if (count_occ) {
            count_present <- exp(count_abundance_predictor(eta, list_jSDMparams$count_tau0,
                                                           list_jSDMparams$count_tau))
            if (summarisedLatentPresences) {
              z_sum <- z_sum + z
              psi_sum <- psi_sum + psi
              count_present_sum <- count_present_sum + count_present
            } else {
              z_output_chain[,,currentIter] <- z
              psi_output_chain[,,currentIter] <- psi
              count_present_output_chain[,,currentIter] <- count_present
            }
          }

          if(model == "two_stage"){
            p_output_chain[,,currentIter] <- p
            q_output_chain[,,currentIter] <- q
            w_sum <- w_sum + w
          }

          # save jsdm params
          {
            B0_output_chain[,currentIter] <- list_jSDMparams$B0
            B_output_chain[,,currentIter] <- list_jSDMparams$B
            G_output_chain[,,currentIter] <- list_jSDMparams$G
            A_output_chain[,,currentIter] <- list_jSDMparams$A
            C_output_chain[,,currentIter] <- list_jSDMparams$C
            Bs_output_chain[,,currentIter] <- list_jSDMparams$Bs
            Gs_output_chain[,,currentIter] <- list_jSDMparams$Gs
            As_output_chain[,,currentIter] <- list_jSDMparams$As
            Cs_output_chain[,,currentIter] <- list_jSDMparams$Cs
            U_output_chain[,,currentIter] <- list_jSDMparams$U
            L_output_chain[,,currentIter] <- list_jSDMparams$L
            sigmab_output_chain[currentIter] <- list_jSDMparams$sigma_b
            sigmabs_output_chain[currentIter] <- list_jSDMparams$sigma_bs
            sigmah_output_chain[currentIter] <- list_jSDMparams$sigma_h
            idx_ls_output_chain[currentIter] <- list_jSDMparams$idx_ls
            if(model == "continuous") tau_output_chain[,currentIter] <- list_jSDMparams$tau
            if(community_b0) mu_b0_output_chain[currentIter] <- list_jSDMparams$mu_b0
            if(estimate_sigma_b0) sigma_b0_output_chain[currentIter] <- list_priors$intercept_prior$sd
            if (model == "counts" && !count_occ) {
              size_output_chain[, currentIter] <- list_jSDMparams$size
              if (size_community) {
                size_mean_output_chain[currentIter] <- size_m
                size_sd_output_chain[currentIter] <- sqrt(size_s2)
              }
              # Drawn for every cell, with probability 0 at a missing count.
              zero_prob <- exp(nbLogPmf_cpp(0 * count_data$y, log_mean, list_jSDMparams$size))
              zero_prob[is.na(count_data$y)] <- 0
              zero_prob[] <- stats::rbinom(length(zero_prob), 1L, zero_prob)
              zeros_output_chain[, currentIter] <- colSums(zero_prob)
            }
            if (count_occ) {
              size_output_chain[, currentIter] <- list_jSDMparams$size
              if (size_community) {
                size_mean_output_chain[currentIter] <- size_m
                size_sd_output_chain[currentIter] <- sqrt(size_s2)
              }
              count_tau0_output_chain[, currentIter] <- list_jSDMparams$count_tau0
              if (tau0_community) {
                tau0_mean_output_chain[currentIter] <- count_data$tau0_mean
                tau0_sd_output_chain[currentIter] <- count_data$tau0_sd
              }
              count_tau_output_chain[, currentIter] <- list_jSDMparams$count_tau
              # One replicate dataset: a fresh occupancy state from psi, then a
              # cell is a zero when its site is unoccupied or its fresh
              # negative-binomial count is 0. A missing count is never a zero.
              z_rep <- matrix(as.numeric(stats::runif(n * S) < psi), n, S)
              zero_prob <- exp(nbLogPmf_cpp(0 * count_data$y, log_mean, list_jSDMparams$size))
              zero_prob[is.na(count_data$y)] <- 0
              nb_zero <- stats::rbinom(length(zero_prob), 1L, zero_prob)
              if (count_zeros == "absence") {
                # Under zeros = "absence" the counts of a present site are
                # drawn conditioned on at least one being positive.
                is_zero <- (z_rep[count_data$site_index, , drop = FALSE] == 0 & !is.na(count_data$y)) |
                  count_zero_replicate_absence(zero_prob, !is.na(count_data$y),
                                               count_data$site_index, z_rep == 1)
              } else {
                is_zero <- (nb_zero == 1 | z_rep[count_data$site_index, , drop = FALSE] == 0) &
                  !is.na(count_data$y)
              }
              zeros_output_chain[, currentIter] <- colSums(is_zero)
            }
            if(embedding_b){
              sigmaemb_output_chain[currentIter] <- list_jSDMparams$sigma_emb
              lambda_output_chain[,currentIter] <- list_jSDMparams$lambda[coef_prior$is_emb]
            }

            varPart_output_chain[,,currentIter] <-
              as.matrix(list_jSDMparams$variancePartitioning)
          }

          # update WIAC
          {

            if (count_occ) {
              ll_now <- count_occupancy_loglik(count_data$y, log_mean, list_jSDMparams$size,
                                               count_data$site_index, n, zeros = count_zeros)
              loglik_jsdm <- as.vector(count_occupancy_marginal(eta, ll_now$l1,
                                                                ll_now$l0))[count_observed]
            } else if (model == "counts") {
              loglik_jsdm <- as.vector(nbLogPmf_cpp(count_data$y, log_mean,
                                                    list_jSDMparams$size))[count_observed]
            } else {
              loglik_jsdm <- computeModelLoglikJSDM_cpp(z, eta, jsdmModel, tau)
            }
            list_waic_jsdm <- update_waic_summary(loglik_jsdm, list_waic_jsdm, currentWAICiter)

            if(model %in% c("occupancy","two_stage")){
              logliks_firststage <- computeModelLoglikFirstStage_cpp(w, z, theta, theta0,
                                                                 list_idx$idx_z_w)
              list_waic_w <- update_waic_summary(logliks_firststage, list_waic_w, currentWAICiter)
            }

            if(model == "two_stage"){
              logliks_secondstage <- computeModelLoglikSecondStage_cpp(y, w, p, q,
                                                                   list_idx$idx_w_k,
                                                                   list_idx$idx_p_k)
              list_waic_y <- update_waic_summary(logliks_secondstage, list_waic_y, currentWAICiter)
            }

            currentWAICiter <- currentWAICiter + 1

          }

        }

      }

    }
  # ---- end of moved code ----

  if (!model %in% c("occupancy", "two_stage")) {
    beta_theta_output_chain <- NULL; theta0_output_chain <- NULL
    if (!count_occ || summarisedLatentPresences) {
      z_output_chain <- NULL; psi_output_chain <- NULL
    }
  }
  if (model != "two_stage") { p_output_chain <- NULL; q_output_chain <- NULL }
  if (model %in% c("occupancy", "two_stage") && summarisedLatentPresences) {
    z_output_chain <- NULL; psi_output_chain <- NULL
  }

  # The number of WAIC accumulator updates that actually happened. The parent
  # checks it against niter for every part before merging by it.
  n_waic <- currentWAICiter - 1

  out <- list(
    chain = chain, seed_r = seed_r, seed_cpp = seed_cpp,
    elapsed = proc.time()[["elapsed"]] - started,
    b0_shift = if (shift_on) list(
      sd = shift_sd,
      accepted_burnin = shift_accepted[["burnin"]], proposals_burnin = shift_proposed[["burnin"]],
      accepted_kept = shift_accepted[["kept"]], proposals_kept = shift_proposed[["kept"]]) else NULL,
    axis_move = if (axis_on) list(
      step = list_jSDMparams$axis_move$step,
      sigma_step = list_jSDMparams$axis_move$sigma_step,
      hold_sweeps = axis_hold, hold_value = axis_hold_value(coef_prior),
      sigma_accepted_burnin = sigma_accepted$burnin, sigma_accepted_kept = sigma_accepted$kept,
      sigma_b_step = list_jSDMparams$axis_move$sigma_b_step,
      sigma_b_accepted_burnin = sigma_b_accepted$burnin,
      sigma_b_accepted_kept = sigma_b_accepted$kept,
      accepted_burnin = axis_accepted$burnin, sweeps_burnin = nburn,
      accepted_kept = axis_accepted$kept, sweeps_kept = niter * nthin) else NULL,
    draws = list(
      beta_theta = beta_theta_output_chain, theta0 = theta0_output_chain,
      z = z_output_chain, psi = psi_output_chain,
      p = p_output_chain, q = q_output_chain,
      B0 = B0_output_chain, B = B_output_chain, G = G_output_chain, A = A_output_chain,
      C = C_output_chain, Bs = Bs_output_chain, Gs = Gs_output_chain, As = As_output_chain,
      Cs = Cs_output_chain, U = U_output_chain, L = L_output_chain,
      sigmab = sigmab_output_chain, sigmabs = sigmabs_output_chain, sigmah = sigmah_output_chain,
      idx_ls = idx_ls_output_chain, varPart = varPart_output_chain, tau = tau_output_chain,
      mu_b0 = mu_b0_output_chain, sigma_b0 = sigma_b0_output_chain,
      sigmaemb = sigmaemb_output_chain, lambda = lambda_output_chain),
    latent_sums = list(z = z_sum, psi = psi_sum, theta = theta_sum, w = w_sum,
                       count_present = count_present_sum),
    waic = list(jsdm = c(list_waic_jsdm, list(n = n_waic)),
                w = if (is.null(list_waic_w)) NULL else c(list_waic_w, list(n = n_waic)),
                y = if (is.null(list_waic_y)) NULL else c(list_waic_y, list(n = n_waic))))
  if (model == "counts") {
    out$count <- list(size = size_output_chain, zeros = zeros_output_chain, step = size_step,
                      accepted_kept = size_accepted_kept)
    if (size_community) {
      out$count$size_mean <- size_mean_output_chain
      out$count$size_sd <- size_sd_output_chain
    }
    if (count_occ) {
      out$count$tau0 <- count_tau0_output_chain
      if (tau0_community) {
        out$count$tau0_mean <- tau0_mean_output_chain
        out$count$tau0_sd <- tau0_sd_output_chain
      }
      out$count$interweave <- list(step = interweave_step, accepted_kept = interweave_accepted_kept)
      if (centre_on) out$count$centre <- list(step = centre_step, accepted_kept = centre_accepted_kept)
      out$count$shift <- count_shift_state
      out$count$tau <- count_tau_output_chain
      if (!summarisedLatentPresences) out$count$present <- count_present_output_chain
    }
  }
  out
}
