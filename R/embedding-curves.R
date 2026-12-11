# Curved species responses along a few axes in embedding space (experimental).
# Design: dev/superpowers/specs/2026-12-10-nonlinear-embedding-design.md.
#
# For each axis z (a site-level score, by default a gradient of a previous
# linear grouped fit), a natural cubic spline basis of z is projected
# orthogonal to the intercept and to every column of the occupancy design
# matrix, and what is left is turned into a few orthogonal columns with
# standard deviation 1 across the fitted sites. These "curve" columns are
# appended to the design matrix. Because they are orthogonal to everything
# linear, they hold only what the linear covariates and embedding cannot
# express. Their coefficients get the structure of every other column (a
# community average, trait and blend terms, and leftovers) under one scale per
# axis, the curve scale (coef-prior.R).

# A basis column is kept when the part of it left after the projection has a
# singular value at least this share of the basis's whole size. Below it, a
# direction is mostly something the linear design can already express.
CURVE_KEEP <- 0.05

# The axes as a numeric matrix with one row per fitted site, in the order of
# `site_names`, from a matrix or data frame whose rows are named by site (row
# names, or a column `Site`). Every fitted site must be present.
curve_axes_matrix <- function(axes, site_names) {
  if (is.data.frame(axes)) {
    if ("Site" %in% names(axes)) {
      rn <- as.character(axes$Site)
      axes <- axes[setdiff(names(axes), "Site")]
    } else rn <- rownames(axes)
    if (!all(vapply(axes, is.numeric, logical(1))))
      stop("embeddingCurves$axes must hold numeric columns only (besides Site)")
    axes <- as.matrix(axes); rownames(axes) <- rn
  }
  if (!is.matrix(axes) || !is.numeric(axes) || ncol(axes) < 1L)
    stop("embeddingCurves$axes must be a numeric matrix or data frame with one column per axis")
  if (is.null(rownames(axes)) || anyDuplicated(rownames(axes)))
    stop("embeddingCurves$axes must name its sites: unique row names, or a Site column")
  if (is.null(colnames(axes)) || anyNA(colnames(axes)) || anyDuplicated(colnames(axes)) ||
      any(!nzchar(colnames(axes))))
    stop("embeddingCurves$axes must have unique column names")
  idx <- match(as.character(site_names), rownames(axes))
  if (anyNA(idx))
    stop("embeddingCurves$axes has no row for ", sum(is.na(idx)), " fitted site(s), e.g. ",
         as.character(site_names)[which(is.na(idx))[1]])
  out <- axes[idx, , drop = FALSE]
  if (any(!is.finite(out))) stop("embeddingCurves$axes must be finite at every fitted site")
  if (any(apply(out, 2, function(v) length(unique(v)) < 4L)))
    stop("each embeddingCurves axis needs at least 4 distinct values across the fitted sites")
  rownames(out) <- as.character(site_names)
  out
}

# The curve columns of one axis. `z` is the axis at the fitted sites, `X` the
# occupancy design matrix (numeric, sites by columns, without the intercept)
# and `df` the degrees of freedom of the natural spline. Returns the columns
# D (sites by kept directions) and what is needed to rebuild them from z and
# X: D = (ns(z) - [1, X] %*% gamma) %*% W.
curve_basis <- function(z, X, df, name) {
  basis <- splines::ns(z, df = df)
  Bz <- unclass(basis)[, seq_len(df), drop = FALSE]
  X1 <- cbind(1, X)
  qx <- qr(X1)
  gamma <- qr.coef(qx, Bz); gamma[is.na(gamma)] <- 0
  R <- Bz - X1 %*% gamma
  s <- svd(R)
  rel <- s$d / sqrt(sum(Bz^2))
  keep <- which(rel > CURVE_KEEP)
  if (length(keep) == 0L)
    stop("embeddingCurves: nothing is left of the curve basis of axis '", name,
         "' after removing what the linear covariates can express (with ", nrow(X),
         " sites and ", ncol(X), " covariate columns). Use fewer embedding columns or more sites.")
  n <- length(z)
  W <- s$v[, keep, drop = FALSE] %*% diag(sqrt(n - 1) / s$d[keep], nrow = length(keep))
  D <- R %*% W
  colnames(D) <- paste0("curve.", name, ".", seq_along(keep))
  list(D = D, gamma = gamma, W = W, knots = attr(basis, "knots"),
       boundary = attr(basis, "Boundary.knots"), df = df, rel = rel,
       kept = length(keep), z = z)
}

# Read listParams$embeddingCurves and build the curve columns, or NULL when it
# is not given. `X` is the occupancy design matrix as built (sites by columns).
# Returns `D`, all axes' columns side by side, `variable`, the axis of each
# column, and `axes`, one curve_basis() record per axis (without D).
read_embedding_curves <- function(params, X, site_names) {
  spec <- get_param(params, "embeddingCurves", NULL)
  if (is.null(spec)) return(NULL)
  if (!is.list(spec) || is.data.frame(spec) || is.null(spec$axes))
    stop("embeddingCurves must be a list with an element `axes`")
  extra <- setdiff(names(spec), c("axes", "df"))
  if (length(extra)) stop("unknown embeddingCurves element(s): ", paste(extra, collapse = ", "))
  df <- if (is.null(spec$df)) 4L else spec$df
  if (!is.numeric(df) || length(df) != 1L || !is.finite(df) || df != round(df) ||
      df < 2 || df > 10)
    stop("embeddingCurves$df must be a whole number from 2 to 10")
  if (is.null(get_param(params, "embeddingVars", NULL)))
    stop("embeddingCurves requires embeddingVars")
  Z <- curve_axes_matrix(spec$axes, site_names)
  X <- as.matrix(X)
  parts <- lapply(colnames(Z), function(a) curve_basis(Z[, a], X, as.integer(df), a))
  names(parts) <- colnames(Z)
  D <- do.call(cbind, lapply(parts, `[[`, "D"))
  variable <- rep(colnames(Z), vapply(parts, `[[`, integer(1), "kept"))
  list(D = D, variable = variable,
       axes = lapply(parts, function(p) p[setdiff(names(p), "D")]))
}

# The message runOccJSDM() prints for a fit with curves: how many columns each
# axis kept.
curve_note <- function(curves) {
  if (is.null(curves)) return(NULL)
  kept <- vapply(curves$axes, `[[`, integer(1), "kept")
  paste0("embeddingCurves (experimental): ",
         paste0(names(kept), " ", kept, " column", ifelse(kept == 1L, "", "s"), collapse = ", "),
         " after removing what the linear covariates can express.")
}

is_curve_fit <- function(fitModel) {
  isTRUE(any(fitModel$infos$coef_prior$is_curve))
}

# The curve columns at new sites, for predictNewSites(). `X_new` is the
# standardised occupancy design matrix of the new sites without the curve
# columns (as transform_new_covariates() returns it) and `axes` the axis
# values there: a numeric matrix or data frame with one row per new site, in
# the order of `X_new`, and a column named for each axis of the fit (other
# columns, such as Site, are ignored). Rebuilds D = (ns(z) - [1, X] gamma) W
# with the knots, gamma and W of the fit, so a fitted site gets back exactly
# its fitted curve columns. An axis value outside the fitted range is
# extrapolated linearly, as a natural spline does.
curve_columns_new <- function(fitModel, X_new, axes) {
  info <- fitModel$infos$embedding_curves
  if (is.null(axes))
    stop("this fit was made with embeddingCurves: give curveAxes, the value of each axis (",
         paste(names(info$axes), collapse = ", "), ") at the new sites", call. = FALSE)
  if (!is.data.frame(axes) && !is.matrix(axes))
    stop("curveAxes must be a matrix or data frame", call. = FALSE)
  axes <- as.data.frame(axes)
  miss <- setdiff(names(info$axes), names(axes))
  if (length(miss))
    stop("curveAxes has no column for axis ", paste(miss, collapse = ", "), call. = FALSE)
  if (nrow(axes) != nrow(X_new))
    stop("curveAxes has ", nrow(axes), " rows but there are ", nrow(X_new),
         " new sites: give one row per new site, in the order of X_psi", call. = FALSE)
  X1 <- cbind(1, as.matrix(X_new))
  parts <- lapply(names(info$axes), function(a) {
    ax <- info$axes[[a]]
    z <- axes[[a]]
    if (!is.numeric(z) || any(!is.finite(z)))
      stop("curveAxes$", a, " must be numeric and finite", call. = FALSE)
    if (ncol(X1) != nrow(ax$gamma))
      stop("the new sites' covariates have ", ncol(X1) - 1L, " columns but the fit's curve ",
           "basis was built on ", nrow(ax$gamma) - 1L, call. = FALSE)
    Bz <- unclass(splines::ns(z, knots = ax$knots, Boundary.knots = ax$boundary))
    Bz <- Bz[, seq_len(ax$df), drop = FALSE]
    D <- (Bz - X1 %*% ax$gamma) %*% ax$W
    colnames(D) <- paste0("curve.", a, ".", seq_len(ncol(D)))
    D
  })
  do.call(cbind, parts)
}

#' returnEmbeddingCurves
#'
#' Curved responses along axes in embedding space, from a fit made with
#' `embeddingCurves` (experimental).
#'
#' @details
#' With `listParams$embeddingCurves = list(axes = A, df = 4)`, each species'
#' occupancy logit gains a smooth function of each axis, beyond its straight-
#' line response to the covariates and the embedding. `A` is a numeric matrix
#' (or data frame) with one column per axis and one row per site, named by
#' site through its row names or a `Site` column. The usual axis is a
#' gradient of a previous fit of the same data with the linear embedding,
#' `returnEmbeddingGradients(fit_linear, n_gradients = 1)$site_scores`.
#'
#' For each axis, a natural spline of the axis with `df` degrees of freedom is
#' made orthogonal to the intercept and to every occupancy covariate column,
#' so the curve holds only what the straight-line terms cannot express. Each
#' axis has one scale, with a half-Cauchy prior of scale
#' `listPriors$curve_scale`, shared by its columns; the columns' coefficients
#' have the same community-average, trait, blend and leftover structure as the
#' other covariates.
#'
#' A curve is defined only up to a straight line in the covariates: adding
#' one to the curve and subtracting it from the linear coefficients gives the
#' same fit. This function therefore reports two things. `departure` is the
#' curve term exactly as it enters the model at the fitted sites. `curve` is
#' the smooth function of the axis it comes from, on a grid, with its own
#' best straight line in the axis removed, so it shows the shape (a hump, a
#' plateau, a steepening) and not the slope, which belongs to the linear
#' part.
#'
#' If the axis came from the same data (a gradient of a fit to the same
#' sites), the data chose which direction gets a curve. The curve terms
#' cannot change the linear fit, but treat curves on such an axis as
#' exploratory until checked at held-out sites.
#'
#' @param fitModel Output from [runOccJSDM()] made with `embeddingCurves`.
#' @param n_grid Number of grid points along each axis for `curve`.
#' @param confidence Width of the credible intervals.
#'
#' @return A list with one entry per axis, each a list of:
#' * `size`: a data frame with one row per species: `species`, and the
#'   posterior median and interval of the standard deviation across the
#'   fitted sites of that species' departure (logit scale), the size of its
#'   curve.
#' * `curve`: a data frame with `species`, `z` (the grid), and `median`,
#'   `lower`, `upper` of the species' curve along the axis with its straight
#'   line removed; species `"community"` is the community-average curve.
#' * `departure`: sites by species, the posterior mean of the departure at the
#'   fitted sites.
#' * `scale`: posterior median and interval of the axis's curve scale.
#'
#' @md
#' @export
returnEmbeddingCurves <- function(fitModel, n_grid = 50L, confidence = 0.9) {
  if (!is_curve_fit(fitModel))
    stop("returnEmbeddingCurves() needs a fit made with listParams$embeddingCurves")
  if (!is.numeric(confidence) || length(confidence) != 1L || confidence <= 0 || confidence >= 1)
    stop("confidence must be a number between 0 and 1")
  cp <- fitModel$infos$coef_prior
  info <- fitModel$infos$embedding_curves
  jo <- fitModel$results_output$jsdm_output
  X <- as.matrix(fitModel$X_psi)
  B <- jo$B_output; p <- dim(B)[1]; S <- dim(B)[2]
  nd <- dim(B)[3] * dim(B)[4]
  dim(B) <- c(p, S, nd)
  G <- jo$G_output; dim(G) <- c(dim(G)[1], p, nd)
  probs <- c(0.5, (1 - confidence) / 2, 1 - (1 - confidence) / 2)
  species <- as.character(fitModel$infos$speciesNames)
  out <- lapply(seq_along(cp$curve_axes), function(t) {
    a <- cp$curve_axes[t]
    J <- which(cp$curve_axis == t)
    ax <- info$axes[[a]]
    dep_sd <- vapply(seq_len(nd), function(d) apply(X[, J, drop = FALSE] %*% B[J, , d], 2, stats::sd),
                     numeric(S))
    dep_sd <- matrix(dep_sd, S, nd)
    q <- t(apply(dep_sd, 1, stats::quantile, probs))
    size <- data.frame(species = species, median = q[, 1], lower = q[, 2], upper = q[, 3])
    departure <- X[, J, drop = FALSE] %*% apply(B[J, , , drop = FALSE], c(1, 2), mean)
    dimnames(departure) <- list(as.character(fitModel$infos$siteNames), species)
    zg <- seq(min(ax$z), max(ax$z), length.out = n_grid)
    Bg <- splines::ns(zg, knots = ax$knots, Boundary.knots = ax$boundary)
    Fg <- Bg %*% ax$W                                   # grid by kept columns
    Fg <- Fg - cbind(1, zg) %*% qr.coef(qr(cbind(1, zg)), Fg)  # remove its straight line
    curve_for <- function(coefs) {                      # kept columns by draws
      vals <- Fg %*% coefs
      t(apply(vals, 1, stats::quantile, probs))
    }
    curves <- lapply(seq_len(S), function(s) {
      q <- curve_for(matrix(B[J, s, ], length(J), nd))
      data.frame(species = species[s], z = zg, median = q[, 1], lower = q[, 2], upper = q[, 3])
    })
    qc <- curve_for(matrix(G[1, J, ], length(J), nd))
    curves[[S + 1L]] <- data.frame(species = "community", z = zg, median = qc[, 1],
                                   lower = qc[, 2], upper = qc[, 3])
    sc <- as.vector(jo$curvescale_output[t, , ])
    list(size = size, curve = do.call(rbind, curves), departure = departure,
         scale = stats::setNames(stats::quantile(sc, probs), c("median", "lower", "upper")))
  })
  names(out) <- cp$curve_axes
  out
}

#' plotEmbeddingCurves
#'
#' Plot the curves of the species with the largest curves along one axis, from
#' [returnEmbeddingCurves()].
#'
#' @param fitModel Output from [runOccJSDM()] made with `embeddingCurves`.
#' @param axis Name of the axis (default the first).
#' @param n_species Number of species, those with the largest median curve
#'   size.
#' @param curves Optional result of [returnEmbeddingCurves()], to avoid
#'   recomputing it.
#'
#' @return A ggplot object.
#' @md
#' @export
plotEmbeddingCurves <- function(fitModel, axis = NULL, n_species = 12L, curves = NULL) {
  if (is.null(curves)) curves <- returnEmbeddingCurves(fitModel)
  if (is.null(axis)) axis <- names(curves)[1]
  if (!axis %in% names(curves)) stop("axis must be one of: ", paste(names(curves), collapse = ", "))
  cu <- curves[[axis]]
  top <- cu$size$species[order(cu$size$median, decreasing = TRUE)][seq_len(min(n_species, nrow(cu$size)))]
  d <- cu$curve[cu$curve$species %in% c("community", top), ]
  d$species <- factor(d$species, levels = c("community", top))
  ggplot2::ggplot(d, ggplot2::aes(x = .data$z, y = .data$median)) +
    ggplot2::geom_hline(yintercept = 0, colour = "grey70") +
    ggplot2::geom_ribbon(ggplot2::aes(ymin = .data$lower, ymax = .data$upper), fill = "steelblue", alpha = 0.25) +
    ggplot2::geom_line(colour = "steelblue4") +
    ggplot2::facet_wrap(~ species) +
    ggplot2::labs(x = axis, y = "curve, straight line removed (logit scale)") +
    ggplot2::theme_bw()
}
