# Reading and validating the count model's inputs for runOccJSDM(): the
# countModel argument, the count response and the size prior
# (dev/superpowers/specs/2026-11-12-count-model-design.md).
#
# Nothing here is exported. read_count_model() returns NULL when countModel is
# NULL, so a fit without it takes no new path.

# The entries a countModel list may hold.
count_model_entries <- c("family", "occupancy", "offset")

# The default standard deviation of the half-normal prior on 1 / sqrt(size).
count_size_prior_default <- 0.5

# Validate countModel against the sample table data$info. Returns NULL, or a
# list of family, occupancy, offset (a column name or NULL) and log_effort,
# one value per row of data_info.
read_count_model <- function(countModel, data_info) {
  if (is.null(countModel)) return(NULL)
  if (!is.list(countModel))
    stop("countModel must be NULL or a list; see ?countModel", call. = FALSE)
  nms <- names(countModel)
  if (length(countModel) > 0 && is.null(nms)) nms <- rep("", length(countModel))
  unknown <- unique(nms[!nms %in% count_model_entries])
  if (length(unknown) > 0)
    stop("countModel has unknown entries: ",
         paste(ifelse(unknown == "", "(unnamed)", unknown), collapse = ", "),
         call. = FALSE)
  occupancy <- countModel$occupancy
  if (!is.logical(occupancy) || length(occupancy) != 1 || is.na(occupancy))
    stop("countModel$occupancy must be TRUE or FALSE: TRUE fits the shared-predictor ",
         "model, in which the covariates act on occupancy; FALSE fits the plain count ",
         "JSDM, in which they act on the expected count", call. = FALSE)
  if (occupancy)
    stop("countModel$occupancy = TRUE (the shared-predictor model) is not available ",
         "yet; use occupancy = FALSE", call. = FALSE)
  family <- if (is.null(countModel$family)) "negbin" else countModel$family
  if (!identical(family, "negbin"))
    stop("countModel$family must be \"negbin\"", call. = FALSE)
  offset <- countModel$offset
  if (is.null(offset)) {
    log_effort <- rep(0, nrow(data_info))
  } else {
    if (!is.character(offset) || length(offset) != 1 || is.na(offset) ||
        !offset %in% names(data_info))
      stop("countModel$offset must name one column of data$info", call. = FALSE)
    effort <- data_info[[offset]]
    if (!is.numeric(effort) || !all(is.finite(effort)) || any(effort <= 0))
      stop("The effort in data$info$", offset, " must be finite and positive",
           call. = FALSE)
    log_effort <- log(effort)
  }
  list(family = "negbin", occupancy = FALSE, offset = offset, log_effort = log_effort)
}

# Stop unless the response is whole numbers of at least 0 with none missing.
check_count_response <- function(OTU) {
  y <- as.matrix(OTU)
  if (!is.numeric(y) || anyNA(y) || any(!is.finite(y)) || any(y < 0) ||
      any(y != floor(y)))
    stop("With countModel set, data$OTU must hold whole numbers of at least 0, ",
         "with no missing values", call. = FALSE)
  invisible(TRUE)
}

# The standard deviation of the half-normal prior on 1 / sqrt(size). `counts`
# says whether this is a count fit. NULL for a non-count fit without the setting.
read_size_prior <- function(listPriors, counts) {
  value <- listPriors$size_prior_sd
  if (!counts) {
    if (!is.null(value))
      stop("size_prior_sd requires countModel", call. = FALSE)
    return(NULL)
  }
  if (is.null(value)) return(count_size_prior_default)
  if (!is.numeric(value) || length(value) != 1 || !is.finite(value) || value <= 0)
    stop("size_prior_sd must be a finite positive number", call. = FALSE)
  value
}
