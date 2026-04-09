# To Do:
# - add a freq.xts function
# - make the function workable even if np is not defined
# Include the robust option

#' STL Decomposition (Fortran-style, all R)
#'
#' Decompose a time series into seasonal, trend, and remainder components using a robust STL algorithm.
#'
#' @param y Numeric vector or time series.
#' @param np Seasonal period. If NULL and y is ts, uses frequency(y).
#' @param multiplicative Logical. If TRUE a multiplicative decomposition is calculated, additive otherwise.
#' @param s_window Seasonal window (odd integer >= 3).
#' @param t_window Trend window (odd integer >= 3). If NULL, uses default.
#' @param l_window Low-pass window (odd integer >= 3). If NULL, uses default.
#' @param s_degree Degree of locally-fitted polynomial in seasonal smoothing (0 or 1).
#' @param t_degree Degree of locally-fitted polynomial in trend smoothing (0 or 1).
#' @param l_degree Degree of locally-fitted polynomial in low-pass smoothing (0 or 1).
#' @param s_jump Seasonal jump (integer >= 1). If NULL, uses default.
#' @param t_jump Trend jump (integer >= 1). If NULL, uses default.
#' @param l_jump Low-pass jump (integer >= 1). If NULL, uses default.
#' @param inner Number of inner iterations. If NULL, uses default.
#' @param outer Number of outer robustifying iterations (default 0).
#' @param s_window_candidates candidates for cross-validation based selection of s_window
#' @param error_metric error metric used for cross-validation, "MAE" or "RMSE"
#' @return A list with components: seasonal, trend, remainder, weights, call.
#' @author Daniel Ollech
#' @export
#'
stl <- function(y,
                np = NULL,
                multiplicative = FALSE ,
                s_window = NULL,
                t_window = NULL,
                l_window = NULL,
                s_degree = 0,
                t_degree = 1,
                l_degree = 1,
                s_jump = NULL,
                t_jump = NULL,
                l_jump = NULL,
                inner = NULL,
                outer = 0,
                s_window_candidates = c(7, 9, 13, 19, 37),
                #c(7,9,11,13,17,23,33,59, 1001),
                error_metric = "RMSE") {
  # Input checks
  if (is.ts(y) && is.null(np)) {
    np <- stats::frequency(y)
  }
  if (is.null(np) || !is.finite(np) || np < 2) {
    stop("`np` (period) must be >= 2")
  }
  if (all(is.na(y))) {
    stop("`y` cannot be all missing values")
  }

  # Define operators
  if (multiplicative) {
    `%+*%` <- function(a, b) a * b
    `%-/%` <- function(a, b) a / b
  } else {
    `%+*%` <- function(a, b) a + b
    `%-/%` <- function(a, b) a - b
  }

  y <- as.numeric(y)
  n <- length(y)
  np <- as.integer(max(2, np))

  # Helper: force odd integer >= 3
  make_odd_atleast3 <- function(x) {
    x <- as.integer(max(3, x))
    if (x %% 2 == 0)
      x <- x + 1L
    x
  }

  if (!is.null(s_window) && is.numeric(s_window)) {
    s_window <- make_odd_atleast3(s_window)
  }

  # Derive t_window and l_window if missing (classic STL defaults)
  if (is.null(t_window)) {
    if (!is.null(s_window) && is.numeric(s_window)) {
      tw <- ceiling((1.5 * np) / (1 - 1.5 / s_window))
      t_window <- make_odd_atleast3(tw)
    } else {
      tw <- ceiling((1.5 * np) / (1 - 1.5 / 13)) # NOTE(DO): If s_window is undefined, we will use s_window=13 in the definition of t_window
      t_window <- make_odd_atleast3(tw)
    }
  } else {
    if (!is.numeric(t_window) ||
        length(t_window) != 1L || !is.finite(t_window)) {
      stop("`t_window` must be numeric or NULL")
    }
    t_window <- make_odd_atleast3(t_window)
  }

  if (is.null(l_window)) {
    l_window <- make_odd_atleast3(np)
  } else {
    if (!is.numeric(l_window) ||
        length(l_window) != 1L || !is.finite(l_window)) {
      stop("`l_window` must be a numeric odd span")
    }
    l_window <- make_odd_atleast3(l_window)
  }

  # Jumps (defaults as in original: floor(len/10 + 0.9), at least 1)
  default_jump <- function(len)  max(1L, as.integer(floor(len / 10 + 0.9)))

  if (!is.null(s_window) && is.numeric(s_window)) {
    if (is.null(s_jump))
      s_jump <- default_jump(s_window)
  } else {
    if (is.null(s_jump))
      s_jump <- 1
  }

  if (is.null(t_jump))
    t_jump <- default_jump(t_window)
  if (is.null(l_jump))
    l_jump <- default_jump(l_window)

  # Inner iterations default: if robust outer > 0, inner = 1 else 2
  if (is.null(inner))
    inner <- if (outer > 0)
      1L
  else
    2L

  if (is.null(s_window) && inner == 1L && outer < 2L) {
    warning(
      "We are using cross-validation and the number of iterations for inner + outer should be more than 1 for helpful results"
    )
  }

  # Degrees (0 or 1)
  s_degree <- as.integer(s_degree)
  t_degree <- as.integer(t_degree)
  l_degree <- as.integer(l_degree)
  if (!s_degree %in% c(0L, 1L) ||
      !t_degree %in% c(0L, 1L) || !l_degree %in% c(0L, 1L)) {
    stop("degrees must be 0 or 1")
  }
  # Iteration driver
  trend <- rep(ifelse(multiplicative, 1, 0), n)
  season <- rep(ifelse(multiplicative, 1, 0), n)
  rw <- rep(1, n)
  userw <- FALSE

  # Outer robust loops
  for (k in 0:outer) {
    for (j in seq_len(inner)) {
      if (!exists("upd")) {
        first_round = TRUE
      } else {
        first_round = FALSE
      }

      upd <- single_stl_run(
        y,
        trend,
        userw,
        rw,
        np,
        s_window,
        s_degree,
        s_jump,
        l_window,
        l_degree,
        l_jump,
        t_window,
        t_degree,
        t_jump,
        s_window_candidates,
        error_metric,
        first_round,
        multiplicative
      )

      season <- upd$season
      trend <- upd$trend
    }
    if (k == outer)
      break
    fit <- trend %+*% season
    rw <- stl_robustness_weights(y, fit)
    userw <- TRUE
  }

  if (outer <= 0)
    rw <- rep(1, n)

  remainder <- y %-/% season %-/% trend

  out <- list(
    seasonal = season,
    trend = trend,
    remainder = remainder,
    weights = rw,
    call = list(
      np = np,
      s_window = s_window,
      s_window_used = upd$use_swindow,
      t_window = t_window,
      l_window = l_window,
      s_degree = s_degree,
      t_degree = t_degree,
      l_degree = l_degree,
      s_jump = s_jump,
      t_jump = t_jump,
      l_jump = l_jump,
      inner = inner,
      outer = outer
    ),
    cv_results = upd$cv_results
  )
  out
}
