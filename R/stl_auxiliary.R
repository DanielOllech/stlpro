#' Single STL decomposition run with optional seasonal window cross-validation
#'
#' Performs one STL-like decomposition step given a current trend estimate,
#' optionally choosing the seasonal window via cross-validation.
#'
#' @param y Numeric vector. Original time series.
#' @param trend Numeric vector of the same length as \code{y}. Current trend estimate.
#' @param userw Logical. If \code{TRUE}, robustness weights \code{rw} are used in the local regressions.
#' @param rw Numeric vector of robustness weights, same length as \code{y}.
#' @param np Integer. Seasonal period (e.g., 12 for monthly data, 4 for quarterly).
#' @param s_window Either an integer seasonal window length, \code{"cv"} to select
#'   the window by cross-validation, or \code{NULL}/missing to trigger cross-validation.
#' @param s_degree Integer (0 or 1). Degree of local polynomial for seasonal smoothing.
#' @param s_jump Integer. Jump (subsampling) parameter for seasonal smoothing.
#' @param l_window Integer. Window length for the low-pass smoother applied to the preliminary seasonal component.
#' @param l_degree Integer (0 or 1). Degree of local polynomial for the low-pass smoother.
#' @param l_jump Integer. Jump (subsampling) parameter for the low-pass smoother.
#' @param t_window Integer. Window length for the trend smoother.
#' @param t_degree Integer (0 or 1). Degree of local polynomial for the trend smoother.
#' @param t_jump Integer. Jump (subsampling) parameter for the trend smoother.
#' @param s_window_candidates Integer vector of candidate seasonal window lengths
#'   to be evaluated when \code{s_window} is \code{NULL} or \code{"cv"}.
#' @param error_metric Character string specifying the error metric used in
#'   cross-validation. One of \code{"rmse"}, \code{"mse"}, or \code{"mae"} (case-insensitive).
#' @param first_round Logical. If \code{TRUE} \code{s_window}=13 will be used
#' @param multiplicative Logical. If \code{TRUE} a multiplicative adjustment will be employ, otherwise additive.
#'
#' @details
#' The function:
#' \enumerate{
#'   \item Computes a trend-adjusted series \eqn{Y - T}.
#'   \item Obtains a preliminary seasonal component via \code{\link{stl_subseries_smoother}}.
#'   \item Applies a low-pass filter and smoothing to obtain a smooth seasonal mean.
#'   \item Derives the seasonal component as the difference between the preliminary
#'         seasonal and the low-pass component.
#'   \item Computes the seasonally adjusted series \eqn{Y - S}.
#'   \item Re-estimates the trend via \code{\link{stl_full_smoother}}.
#' }
#'
#' If \code{s_window} is \code{NULL} or \code{"cv"}, the seasonal window is chosen
#' by \code{\link{run_cross_validation}} using \code{s_window_candidates}.
#'
#' @return A list with components:
#' \item{season}{Numeric vector of seasonal component estimates.}
#' \item{trend}{Numeric vector of trend estimates.}
#' \item{use_swindow}{Integer. Seasonal window length actually used.}
#' \item{cv_results}{Object of class \code{"cv_results"} with cross-validation results,
#'   or \code{NULL} if cross-validation was not used.}
#'
#' @seealso \code{\link{stl_subseries_smoother}}, \code{\link{stl_full_smoother}},
#'   \code{\link{run_cross_validation}}
#'
#' @author Daniel Ollech

single_stl_run <- function(y, trend, userw, rw, np,
                          s_window, s_degree, s_jump,
                          l_window, l_degree, l_jump,
                          t_window, t_degree, t_jump,
                          s_window_candidates, error_metric,
                          first_round,
                          multiplicative) {
  n <- length(y)

  # Define operators
  if (multiplicative) {
    `%-/%` <- function(a, b) a / b
  } else {
    `%-/%` <- function(a, b) a - b
  }


  # step 1: Trend-adjustment: (Y - T = S + I)
  work1 <- y %-/% trend

  if (missing(s_window) || is.null(s_window)) {
    if (first_round){
      s_window = 13
    }

    # If s_window is missing or NULL, run cross-validation
    cv_results <- run_cross_validation(work1, np, s_window_candidates, s_degree, s_jump, userw, rw, error_metric)
    use_swindow <- cv_results$cv_choice

    } else if (tolower(s_window) == "cv") {
    # If s_window is not missing or NULL and is "cv", run cross-validation
    cv_results <- run_cross_validation(work1, np, s_window_candidates, s_degree, s_jump, userw, rw, error_metric)
    use_swindow <- cv_results$cv_choice

  } else {
    # If s_window is not missing, not NULL, and not "cv", use the provided s_window
    use_swindow <- s_window
    cv_results <- NULL
  }

  # step 2: Periodwise smoothing: Loess(S + I) = S_pre
  season_full <- stl_subseries_smoother(work1, np, ns = use_swindow, s_degree, s_jump, userw, rw)

  # step 3: Smoothing preliminary-component: f(S_pre) = L
  lowpass <- stl_lowpassfilter(season_full, np)
  lowpass_sm <- stl_full_smoother(lowpass, l_window, l_degree, l_jump, userw = FALSE, rw = rep(1, length(lowpass)))

  # step 4: Seasonal component: S = S_pre - L
  season <- season_full[(np + 1L):(np + n)] %-/% lowpass_sm

  # step 5: Seasonal adjustment: SA = Y - S
  work1 <- y %-/% season

  # step 6: Trend estimation: Loess(SA)
  trend <- stl_full_smoother(work1, t_window, t_degree, t_jump, userw, rw)

  if (first_round) {use_swindow = NULL}

  list(season = season, trend = trend, use_swindow = use_swindow, cv_results = cv_results)
}



#' Compute robustness weights for STL
#'
#' Computes robustness weights based on residuals between the observed series
#' and a fitted component, following the robust STL scheme.
#'
#' @param y Numeric vector. Observed series.
#' @param fit Numeric vector. Fitted values (e.g., trend + seasonal).
#'
#' @details
#' The weights are based on the absolute residuals \eqn{|y - fit|} and a
#' scaled median absolute deviation. Observations with small residuals get
#' weight 1, and those with large residuals are down-weighted smoothly.
#'
#' @return Numeric vector of robustness weights in \eqn{[0, 1]}, same length as \code{y}.
#'
#' @author Daniel Ollech

stl_robustness_weights <- function(y, fit) { # Correct
  e <- abs(y - fit)
  M <- stats::median(e)
  cmad <- 6 * M
  if (!is.finite(cmad) || cmad <= 0) return(rep(1, length(y)))
  c9 <- 0.999 * cmad
  c1 <- 0.001 * cmad
  rw <- numeric(length(y))

  rw <- numeric(length(e))
  rw[e <= c1] <- 1
  mid <- e > c1 & e <= c9
  rw[mid] <- (1 - (e[mid] / cmad)^2)^2
  rw
  rw
}


#' Seasonal subseries smoother
#'
#' Applies a local regression smoother to each seasonal subseries (e.g., all Januaries,
#' all Februaries, etc.) and returns a smoothed seasonal component extended at both ends.
#'
#' @param y Numeric vector. Input time series.
#' @param np Integer. Seasonal period (e.g., 12 for monthly data).
#' @param ns Integer. Window length for the local regression within each subseries.
#' @param isdeg Integer (0 or 1). Degree of local polynomial for the subseries smoother.
#' @param nsjump Integer. Jump (subsampling) parameter for the subseries smoother.
#' @param userw Logical. If \code{TRUE}, robustness weights \code{rw} are used.
#' @param rw Numeric vector of robustness weights, same length as \code{y}.
#'
#' @details
#' For each seasonal position \code{j = 1, ..., np}, the function extracts the
#' subseries \code{y[j], y[j + np], ...} and smooths it using
#' \code{\link{stl_full_smoother}} and boundary corrections via
#' \code{\link{local_regression}}. The result is written into a seasonal
#' component vector of length \code{length(y) + 2 * np}.
#'
#' @return Numeric vector of length \code{length(y) + 2 * np} containing the
#'   smoothed seasonal component with extra values at both ends.
#'
#' @seealso \code{\link{stl_full_smoother}}, \code{\link{local_regression}}
#'
#' @author Daniel Ollech

# Seasonal subseries smoother
stl_subseries_smoother <- function(y, np, ns, isdeg, nsjump, userw, rw) {
  stl_subseries_smoother_cpp(
    y = as.numeric(y),
    np = as.integer(np),
    ns = as.integer(ns),
    isdeg = as.integer(isdeg),
    nsjump = as.integer(nsjump),
    userw = isTRUE(userw),
    rw = as.numeric(rw)
  )
}


#' Loess smoother over an entire series with optional skipping
#'
#' Applies a local regression smoother over a univariate series, optionally
#' evaluating the smoother only at every \code{njump}-th point and linearly
#' interpolating in between.
#'
#' @param y Numeric vector. Input time series.
#' @param len Integer. Window length for the local regression.
#' @param ideg Integer (0 or 1). Degree of local polynomial (0 = local mean, 1 = local linear).
#' @param njump Integer. Jump (subsampling) parameter. If \code{1}, the smoother
#'   is evaluated at every point; if greater than 1, only every \code{njump}-th
#'   point is smoothed and the rest are linearly interpolated.
#' @param userw Logical. If \code{TRUE}, robustness weights \code{rw} are used.
#' @param rw Numeric vector of robustness weights, same length as \code{y}.
#'
#' @details
#' The function calls \code{\link{local_regression}} at selected indices and
#' fills in skipped points by linear interpolation when \code{njump > 1}.
#'
#' @return Numeric vector of smoothed values, same length as \code{y}.
#'
#' @seealso \code{\link{local_regression}}
#'
#' @author Daniel Ollech

stl_full_smoother <- function(y, len, ideg, njump, userw, rw) {
  stl_full_smoother_cpp(
    y = as.numeric(y),
    len = as.integer(len),
    ideg = as.integer(ideg),
    njump = as.integer(njump),
    userw = isTRUE(userw),
    rw = as.numeric(rw)
  )
}

#' Local regression at a single point
#'
#' Performs a local regression (degree 0 or 1) at a single target index using
#' tricube weights and optional robustness weights.
#'
#' @param y Numeric vector. Input time series.
#' @param len Integer. Window length for the local regression.
#' @param ideg Integer (0 or 1). Degree of local polynomial (0 = local mean, 1 = local linear).
#' @param xs Integer. Target index at which the fit is evaluated (1-based).
#' @param nleft Integer. Left bound of the window (1-based).
#' @param nright Integer. Right bound of the window (1-based).
#' @param userw Logical. If \code{TRUE}, robustness weights \code{rw} are used.
#' @param rw Numeric vector of robustness weights, same length as \code{y}.
#' @param omit Optional integer vector of indices to exclude from the fit
#'   (e.g., for cross-validation).
#'
#' @details
#' The function constructs a local neighborhood around \code{xs}, computes
#' tricube distance weights, optionally multiplies them by robustness weights,
#' and then fits either a local mean or local linear model. Missing values in
#' \code{y} are automatically excluded.
#'
#' @return A list with components:
#' \item{ok}{Logical. \code{TRUE} if a valid fit was obtained, \code{FALSE} otherwise.}
#' \item{ys}{Numeric scalar. Fitted value at \code{xs} (or \code{NA_real_} if \code{ok = FALSE}).}
#' \item{weights}{Numeric vector of normalized weights used in the fit.}
#'
#' @author Daniel Ollech

local_regression <- function(y, len, ideg, xs, nleft, nright, userw, rw) {
  local_regression_cpp(
    y = as.numeric(y),
    len = as.integer(len),
    ideg = as.integer(ideg),
    xs = as.integer(xs),
    nleft = as.integer(nleft),
    nright = as.integer(nright),
    userw = isTRUE(userw),
    rw = as.numeric(rw)
  )
}


#' Impute missing values using local regression
#'
#' Replaces \code{NA} values in a series by local regression estimates based on
#' neighboring observations.
#'
#' @param y Numeric vector possibly containing \code{NA}s.
#' @param window Integer. Window length used for the local regression around
#'   each missing value.
#' @param ideg Integer (0 or 1). Degree of local polynomial (0 = local mean, 1 = local linear).
#' @param userw Logical. If \code{TRUE}, robustness weights \code{rw} are used.
#' @param rw Optional numeric vector of robustness weights, same length as \code{y}.
#'   If \code{NULL}, all weights are set to 1.
#'
#' @details
#' For each missing value, a local regression is fitted using
#' \code{\link{local_regression}} on the available neighbors within the
#' specified window, and the missing value is replaced by the fitted value.
#'
#' @return Numeric vector of the same length as \code{y}, with missing values imputed.
#'
#' @seealso \code{\link{local_regression}}
#'
#' @author Daniel Ollech

impute_missing_localreg <- function(y, window = 7, ideg = 0, userw = FALSE, rw = NULL) {
  n <- length(y)
  y_imp <- y
  if (is.null(rw)) rw <- rep(1, n)
  for (i in which(is.na(y))) {
    nleft <- max(1, i - (window-1)%/%2)
    nright <- min(n, i + (window-1)%/%2)
    res <- local_regression(y, window, ideg, i, nleft, nright, userw, rw)
    if (res$ok) y_imp[i] <- res$ys
  }
  y_imp
}


#' STL low-pass filter
#'
#' Applies a low-pass filter used in STL decomposition, consisting of two
#' moving averages of length \code{np} followed by a moving average of length 3.
#'
#' @param x Numeric vector. Input series.
#' @param np Integer. Seasonal period (e.g., 12 for monthly data).
#'
#' @details
#' The filter is:
#' \enumerate{
#'   \item Moving average of length \code{np}.
#'   \item Moving average of length \code{np} of the result.
#'   \item Moving average of length 3 of the result.
#' }
#'
#' @return Numeric vector of filtered values.
#'
#' @seealso \code{\link{simple_moving_average}}
#'
#' @author Daniel Ollech

stl_lowpassfilter <- function(x, np) {
  t1 <- simple_moving_average(x, np)  # Moving average of length np (observations per year)
  w <- simple_moving_average(t1, np)  # Moving average of length np (observations per year)
  simple_moving_average(w, 3L)  # Moving average of length 3
}



#' Simple moving average
#'
#' Computes a simple moving average of a numeric vector with a fixed window length.
#'
#' @param x Numeric vector.
#' @param len Integer. Window length for the moving average.
#'
#' @details
#' The result has length \code{length(x) - len + 1}. If \code{len} is larger
#' than \code{length(x)}, an error is thrown.
#'
#' @return Numeric vector of moving average values.
#'
#' @author Daniel Ollech

simple_moving_average <- function(x, len) {
  simple_moving_average_cpp(as.numeric(x), as.integer(len))
}


#' Seasonal subseries smoother for cross-validation
#'
#' Variant of \code{\link{stl_subseries_smoother}} used for cross-validation,
#' returning a seasonal component of the same length as the input series.
#'
#' @param y Numeric vector. Input time series.
#' @param np Integer. Seasonal period (e.g., 12 for monthly data).
#' @param ns Integer. Window length for the local regression within each subseries.
#' @param isdeg Integer (0 or 1). Degree of local polynomial for the subseries smoother.
#' @param nsjump Integer. Jump (subsampling) parameter for the subseries smoother.
#' @param userw Logical. If \code{TRUE}, robustness weights \code{rw} are used.
#' @param rw Numeric vector of robustness weights, same length as \code{y}.
#'
#' @return Numeric vector of length \code{length(y)} containing the smoothed
#'   seasonal component.
#'
#' @seealso \code{\link{stl_subseries_smoother}}, \code{\link{stl_full_smoother_cv}}
#'
#' @author Daniel Ollech

stl_subseries_smoother_cv <- function(y, np, ns, isdeg, nsjump, userw, rw) {
  n <- length(y)
  if (np < 1) return(rep(0, n))
  #season <- numeric(n + 2L * np)
  season <- rep(0, n)
  for (j in seq_len(np)) {  # runs for each month.
    idx <- seq(j, n, by = np)
    k <- length(idx)
    work1 <- if (k > 0) y[idx] else numeric(0)  # relevant period specific values
    work3 <- if (userw && k > 0) rw[idx] else if (k > 0) rep(1, k) else numeric(0)  #weights of points
    work2 <- numeric(k)

    if (k > 0) {
      ys_mid <- stl_full_smoother_cv(work1, ns, isdeg, nsjump, userw, work3)
      work2 <- ys_mid

    }

    pos <- j + (0:(k-1)) * np
    season[pos] <- work2
  }
  season
}



#' Full-series smoother for cross-validation
#'
#' Variant of \code{\link{stl_full_smoother}} used for cross-validation, where
#' each fitted value is obtained by leaving out the target observation.
#'
#' @param y Numeric vector. Input time series.
#' @param len Integer. Window length for the local regression.
#' @param ideg Integer (0 or 1). Degree of local polynomial (0 = local mean, 1 = local linear).
#' @param njump Integer. Jump (subsampling) parameter.
#' @param userw Logical. If \code{TRUE}, robustness weights \code{rw} are used.
#' @param rw Numeric vector of robustness weights, same length as \code{y}.
#'
#' @details
#' For each evaluation point, the corresponding observation in \code{y} is set
#' to \code{NA} before calling \code{\link{local_regression}}, implementing a
#' leave-one-out style cross-validation smoother.
#'
#' @return Numeric vector of smoothed values, same length as \code{y}.
#'
#' @seealso \code{\link{stl_full_smoother}}, \code{\link{local_regression}}
#'
#' @author Daniel Ollech

stl_full_smoother_cv <- function(y, len, ideg, njump, userw, rw) {
  n <- length(y)
  if (n < 2) return(y)

  njump <- suppressWarnings(as.integer(njump))
  if (length(njump) == 0L || is.na(njump) || !is.finite(njump) || njump < 1L) njump <- 1L
  newnj <- min(njump, n - 1L)

  ys <- rep(0, n)

  #   if window size is greater than total length of the time series, then
  #   using the whole series for every regression.
  if (len >= n) {
    nleft <- 1L; nright <- n
    for (i in seq(1L, n, by = newnj)) {
      # Omit target value
      y_xi <- y
      y_xi[i] <- NA

      # Run local_regression without target value
      fit <- local_regression(y_xi, len, ideg, xs = i, nleft, nright, userw, rw)
      ys[i] <- if (fit$ok) fit$ys else y[i]
    }
  } else {

    # Window is smaller than the series (normal case)
    # there is no jump and smoothing needed for entire series
    if (newnj == 1L) {
      nsh <- (len + 1L) %/% 2L
      nleft <- 1L; nright <- len
      for (i in seq_len(n)) {
        if (i > nsh && nright != n) {
          nleft <- nleft + 1L
          nright <- nright + 1L
        }

        # Omit target value
        y_xi <- y
        y_xi[i] <- NA

        # Run local_regression without target value
        fit <- local_regression(y_xi, len, ideg, xs = i, nleft, nright, userw, rw)
        ys[i] <- if (fit$ok) fit$ys else y[i]
      }
    } else {

      # Window is smaller than the series (normal case) but we have jump value
      # window is centered as much as possible because of the jump
      nsh <- (len + 1L) %/% 2L
      for (i in seq(1L, n, by = newnj)) {
        if (i < nsh) {
          nleft <- 1L; nright <- len
        } else if (i >= n - nsh + 1L) {
          nleft <- n - len + 1L; nright <- n
        } else {
          nleft <- i - nsh + 1L; nright <- len + i - nsh
        }

        # Omit target value
        y_xi <- y
        y_xi[i] <- NA

        # Run local_regression without target value
        fit <- local_regression(y_xi, len, ideg, xs = i, nleft, nright, userw, rw)
        ys[i] <- if (fit$ok) fit$ys else y[i]
      }
    }
  }

  # Linear interpolation for jump skipped points and last point
  if (newnj != 1L) {
    i <- 1L
    while (i <= (n - newnj)) {
      delta <- (ys[i + newnj] - ys[i]) / newnj
      if (newnj > 1L) {
        for (j in (i + 1L):(i + newnj - 1L)) {
          ys[j] <- ys[i] + delta * (j - i)
        }
      }
      i <- i + newnj
    }

    # if the last smoothed point is not n then we need to calculate the smoothed value for that
    k <- ((n - 1L) %/% newnj) * newnj + 1L
    if (k != n) {
      if (len >= n) {
        nl <- 1L; nr <- n
      } else {
        nl <- n - len + 1L; nr <- n
      }
      nl <- max(1L, nl)
      nr <- min(n, nr)

      # Omit target value
      y_xi <- y
      y_xi[n] <- NA

      # Run local_regression without target value
      fitn <- local_regression(y_xi, len, ideg, xs = n, nleft = nl, nright = nr, userw, rw)
      ys[n] <- if (fitn$ok) fitn$ys else y[n]
      if (k != n - 1L) {
        delta <- (ys[n] - ys[k]) / (n - k)

        # finding Linear interpolation for jump skipped points between last skipped point k and n
        for (j in (k + 1L):(n - 1L)) {
          ys[j] <- ys[k] + delta * (j - k)
        }
      }
    }
  }
  ys
}


#' Run cross-validation for the seasonal window
#'
#' Evaluates several candidate seasonal window lengths via cross-validation and
#' selects the one that minimizes a chosen error metric.
#'
#' @param work1 Numeric vector. Trend-adjusted series (e.g., \code{y - trend}).
#' @param np Integer. Seasonal period (e.g., 12 for monthly data).
#' @param s_window_candidates Integer vector of candidate seasonal window lengths.
#' @param s_degree Integer (0 or 1). Degree of local polynomial for the seasonal smoother.
#' @param s_jump Integer. Jump (subsampling) parameter for the seasonal smoother.
#' @param userw Logical. If \code{TRUE}, robustness weights \code{rw} are used.
#' @param rw Numeric vector of robustness weights, same length as \code{work1}.
#' @param error_metric Character string specifying the error metric. One of
#'   \code{"rmse"}, \code{"mse"}, or \code{"mae"} (case-insensitive).
#'
#' @details
#' For each candidate window length, the function computes a seasonal component
#' using \code{\link{stl_subseries_smoother_cv}} and evaluates the discrepancy
#' between the seasonal component and \code{work1} using
#' \code{\link{calculate_error_metric}}.
#'
#' @return An object of class \code{"cv_results"}, which is a list with components:
#' \item{cv_choice}{Integer. Selected seasonal window length.}
#' \item{error_metrics}{Named numeric vector of error metric values for each candidate.}
#'
#' @seealso \code{\link{stl_subseries_smoother_cv}}, \code{\link{calculate_error_metric}},
#'   \code{\link{print.cv_results}}
#'
#' @author Daniel Ollech

run_cross_validation <- function(work1, np, s_window_candidates, s_degree, s_jump, userw, rw, error_metric) {

  em_candidates <- rep(NA, length(s_window_candidates))
  names(em_candidates) <- s_window_candidates

  for (j in seq.int(s_window_candidates)) {
    season_full_cv <- stl_subseries_smoother_cv(work1, np, ns=s_window_candidates[j], s_degree, s_jump, userw, rw)

    em_candidates[j] <- calculate_error_metric(x = season_full_cv, y = work1, error_metric = error_metric)
  }

  cv_choice <- s_window_candidates[which.min(em_candidates)]

  out <- list(cv_choice = cv_choice, error_metrics = em_candidates)
  class(out) <- "cv_results"

  return(out)
}

#' Print method for cross-validation results
#'
#' Pretty-prints an object of class \code{"cv_results"}.
#'
#' @param x Object of class \code{"cv_results"} as returned by
#'   \code{\link{run_cross_validation}}.
#' @param ... Currently ignored.
#'
#' @return Invisibly returns the printed character string.
#' @author Daniel Ollech
#' @export

print.cv_results <- function(x) {
out <- paste0("Choice: ",
              x$cv_choice,
              "\n",
              "Metrics",
              "\n\t",
              paste(names(x$error_metrics), collapse = "\t"),
              "\n\t",
              paste(round(x$error_metrics, 3), collapse = "\t"),
              "\n\n"
              )
cat(out)
invisible(out)
}

#' Calculate an error metric between two series
#'
#' Computes a scalar error metric between two numeric vectors, such as MAE, MSE, or RMSE.
#'
#' @param x Numeric vector of fitted or predicted values.
#' @param y Numeric vector of observed values, same length as \code{x}.
#' @param error_metric Character string specifying the error metric. One of
#'   \code{"rmse"}, \code{"mse"}, or \code{"mae"} (case-insensitive).
#'
#' @details
#' The metrics are defined as:
#' \itemize{
#'   \item \code{"mae"}: mean absolute error.
#'   \item \code{"mse"}: mean squared error.
#'   \item \code{"rmse"}: root mean squared error.
#' }
#' Missing values are removed via \code{na.rm = TRUE}.
#'
#' @return Numeric scalar, the value of the chosen error metric.
#' @author Daniel Ollech

calculate_error_metric <- function(x, y, error_metric = "RMSE"){
  if (tolower(error_metric) == "mae") {
    em <- mean(abs(x - y), na.rm = TRUE)
  }

  if (tolower(error_metric) == "mse") {
    em <- mean((x - y)^2, na.rm = TRUE)
  }

  if (tolower(error_metric) == "rmse") {
    em <- sqrt(mean((x - y)^2, na.rm = TRUE))
  }

  return(em)
}




