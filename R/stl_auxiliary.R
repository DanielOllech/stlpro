#' Single STL decomposition run with optional seasonal window cross-validation
#'
#' Performs one STL-like decomposition step given a current trend estimate,
#' optionally choosing the seasonal window via cross-validation.
#'
#' @param y Numeric vector. Original time series.
#' @param trend Numeric vector of the same length as \code{y}. Current trend estimate.
#' @param userw Logical. If \code{TRUE}, robustness weights \code{rw} are used in the local regressions.
#' @param rw Numeric vector of robustness weights, same length as \code{y}.
#' @param period Numeric. Seasonal period (e.g., 12 for monthly data, 4 for quarterly).
#'   May be non-integer, e.g. \code{365.25 / 7} for weekly data.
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
#' @param multiplicative Logical. If \code{TRUE} a multiplicative adjustment will be employed, otherwise additive.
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
#' 
#' @keywords internal

single_stl_run <- function(y, trend, userw, rw, period,
                           s_window, s_degree, s_jump,
                           l_window, l_degree, l_jump,
                           t_window, t_degree, t_jump,
                           s_window_candidates, error_metric,
                           first_round,
                           multiplicative) {
  n <- length(y)
  period <- stl_period(period)
  n_ext <- ceiling(period)  # values added at each end in step 2 (= period if integer)
  
  # Define operators
  if (multiplicative) {
    `%-/%` <- function(a, b) a / b
  } else {
    `%-/%` <- function(a, b) a - b
  }
  
  
  # step 1: Trend-adjustment: (Y - T = S + I)
  work1 <- y %-/% trend
  
  is_cv <- is.character(s_window) &&  
    length(s_window) == 1L &&  
    identical(tolower(s_window), "cv")  
  
  if (is.null(s_window) || is_cv) {  
    
    if (isTRUE(first_round) && is.null(s_window)) {  
      s_window <- 13L  
    }  
    
    if (is.null(s_window)) {  
      cv_results <- run_cross_validation(  
        work1,  
        period,  
        s_window_candidates,  
        s_degree,  
        s_jump,  
        userw,  
        rw,  
        error_metric  
      )  
      use_swindow <- cv_results$cv_choice  
    } else {  
      use_swindow <- s_window  
      cv_results <- NULL  
    }  
    
  } else {  
    
    if (!is.numeric(s_window) ||  
        length(s_window) != 1L ||  
        !is.finite(s_window)) {  
      stop("`s_window` must be a single numeric value, `\"cv\"`, or NULL.",  
           call. = FALSE)  
    }  
    
    use_swindow <- s_window  
    cv_results <- NULL  
  }  
  
  # step 2: Periodwise smoothing: Loess(S + I) = S_pre
  season_full <- stl_subseries_smoother(work1, period, ns = use_swindow, s_degree, s_jump, userw, rw,
                                        n_ext = n_ext)
  
  # step 3: Smoothing preliminary-component: f(S_pre) = L
  lowpass <- stl_lowpassfilter(season_full, period)  # length n + 2 * n_ext -> n
  lowpass_sm <- stl_full_smoother(lowpass, l_window, l_degree, l_jump, userw = FALSE, rw = rep(1, length(lowpass)))
  
  # step 4: Seasonal component: S = S_pre - L
  season <- season_full[n_ext + seq_len(n)] %-/% lowpass_sm
  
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
#' @keywords internal
#' 
#' @author Daniel Ollech

stl_robustness_weights <- function(y, fit) { # Correct
  e <- abs(y - fit)

  e[is.na(e)] <- 0 # Filling up missings with 0, which should not matter 
                   # for the median, but ensures that no additional weight 
                   # is attached (it should be zero in the loess 
                   # regressions anyway)
  
  M <- stats::median(e, na.rm = TRUE)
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
}


#' Seasonal subseries smoother
#'
#' Smooths every cycle-subseries with loess and extrapolates `n_ext` values at
#' both ends. The `period` may be non-integer (e.g. `365.25 / 7` for weekly
#' data): then the subseries through each time point t consists of the values
#' at t + k * period, interpolated linearly where they fall between two
#' observations, and the smooth is evaluated at t.
#'
#' @param y Numeric vector. Input time series.
#' @param period Numeric. Seasonal period (e.g., 12 for monthly data); may be non-integer.
#' @param ns Integer. Window length for the local regression within each subseries.
#' @param isdeg Integer (0 or 1). Degree of local polynomial for the subseries smoother.
#' @param nsjump Integer. Jump (subsampling) parameter for the subseries smoother.
#' @param userw Logical. If \code{TRUE}, robustness weights \code{rw} are used.
#' @param rw Numeric vector of robustness weights, same length as \code{y}.
#' @param n_ext Integer number of extension values at each end. Defaults to  
#'   `ceiling(period)`.
#' @param loo Logical. If \code{TRUE}, each fitted value leaves out its own
#'   observation (leave-one-out, for cross-validation of \code{ns}).
#'
#' @details
#' For integer \code{period}, the function extracts for each seasonal position
#' \code{j = 1, ..., period} the subseries \code{y[j], y[j + period], ...}, smooths it
#' with loess and extrapolates one value at both ends.
#'
#' For non-integer \code{period} (and for \code{loo = TRUE} or
#' \code{n_ext != period}), every time point t gets its own subseries
#' \code{t + k * period}; positions between two observations are interpolated
#' linearly. For integer \code{period} both ways give the same result.
#'
#' @return Numeric vector of length \code{length(y) + 2 * n_ext} containing the
#'   smoothed seasonal component with extra values at both ends; element m
#'   belongs to time point m - n_ext.
#'
#' @seealso \code{\link{stl_full_smoother}}, \code{\link{local_regression}}
#'
#' @author Daniel Ollech
#' 
#' @keywords internal


stl_subseries_smoother <- function(y, period, ns, isdeg, nsjump, userw, rw,
                                   n_ext = NULL, loo = FALSE) {
  period <- stl_period(period)
  if (is.null(n_ext)) n_ext <- ceiling(period)
  stl_subseries_smoother_frac_cpp(
    y = as.numeric(y), period = as.numeric(period), ns = as.integer(ns),
    isdeg = as.integer(isdeg), nsjump = as.integer(nsjump),
    userw = isTRUE(userw), rw = if (isTRUE(userw)) as.numeric(rw) else numeric(0),
    n_ext = as.integer(n_ext), loo = isTRUE(loo)
  )
}


#' Check and normalize the seasonal period
#'
#' Periods within 1e-8 of an integer are treated as that integer, so that
#' e.g. \code{12.000000001} takes the faster integer code paths.
#'
#' @param period Numeric scalar, the seasonal period (> 1).
#' @return \code{period}, rounded if it is numerically an integer.
#' @author Daniel Ollech
#' 
#' @keywords internal

stl_period <- function(period) {
  if (!is.numeric(period) || length(period) != 1L || !is.finite(period) || period <= 1) {
    stop("period must be a single number greater than 1")
  }
  if (abs(period - round(period)) < 1e-8) round(period) else period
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
#' 
#' @keywords internal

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
#' @keywords internal
#'
#' @param y Numeric vector. Input time series.
#' @param len Integer. Window length for the local regression.
#' @param ideg Integer (0 or 1). Degree of local polynomial (0 = local mean, 1 = local linear).
#' @param xs Integer. Target index at which the fit is evaluated (1-based).
#' @param nleft Integer. Left bound of the window (1-based).
#' @param nright Integer. Right bound of the window (1-based).
#' @param userw Logical. If \code{TRUE}, robustness weights \code{rw} are used.
#' @param rw Numeric vector of robustness weights, same length as \code{y}.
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
#' 
#' @keywords internal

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
#' moving averages of length \code{period} followed by a moving average of length 3.
#'
#' @param x Numeric vector. Input series.
#' @param period Numeric. Seasonal period (e.g., 12 for monthly data); may be non-integer.
#'
#' @details
#' The filter is:
#' \enumerate{
#'   \item Moving average of length \code{period}.
#'   \item Moving average of length \code{period} of the result.
#'   \item Moving average of length 3 of the result.
#' }
#' For non-integer \code{period}, a moving average of length \code{period} averages
#' \code{ceiling(period)} observations, the last one with the weight of the
#' fractional part only (see \code{\link{fractional_moving_average}}). The
#' second average is mirrored, so the combined filter stays centred.
#' For integer \code{period} this is exactly the classic STL low-pass filter.
#'
#' @return Numeric vector of filtered values, of length
#'   \code{length(x) - 2 * ceiling(period)}.
#'
#' @seealso \code{\link{simple_moving_average}}, \code{\link{fractional_moving_average}}
#'
#' @author Daniel Ollech
#' 
#' @keywords internal

stl_lowpassfilter <- function(x, period) {
  t1 <- fractional_moving_average(x, period)                  # Moving average of length period (observations per year)
  w <- fractional_moving_average(t1, period, reverse = TRUE)  # Moving average of length period, mirrored
  simple_moving_average(w, 3L)  # Moving average of length 3
}


#' Moving average over a non-integer number of observations
#'
#' @param x Numeric vector.
#' @param p Numeric (>= 1). Span of the moving average in observations.
#' @param reverse Logical. If \code{TRUE}, the observation with the fractional
#'   weight comes first instead of last.
#'
#' @details
#' Averages \code{floor(p)} observations with weight \code{1 / p} each and one
#' further observation with weight \code{(p - floor(p)) / p}. For integer
#' \code{p} this equals \code{\link{simple_moving_average}}.
#'
#' @return Numeric vector of length \code{length(x) - ceiling(p) + 1}.
#'
#' @author Daniel Ollech
#' 
#' @keywords internal

fractional_moving_average <- function(x, p, reverse = FALSE) {
  fractional_moving_average_cpp(as.numeric(x), as.numeric(p), isTRUE(reverse))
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
#' 
#' @keywords internal

simple_moving_average <- function(x, len) {
  simple_moving_average_cpp(as.numeric(x), as.integer(len))
}


#' Seasonal subseries smoother for cross-validation
#'
#' Variant of \code{\link{stl_subseries_smoother}} used for cross-validation,
#' returning a seasonal component of the same length as the input series.
#'
#' @param y Numeric vector. Input time series.
#' @param period Numeric. Seasonal period (e.g., 12 for monthly data); may be non-integer.
#' @param ns Integer. Window length for the local regression within each subseries.
#' @param isdeg Integer (0 or 1). Degree of local polynomial for the subseries smoother.
#' @param nsjump Integer. Jump (subsampling) parameter for the subseries smoother.
#' @param userw Logical. If \code{TRUE}, robustness weights \code{rw} are used.
#' @param rw Numeric vector of robustness weights, same length as \code{y}.
#'
#' @details
#' Each fitted value is obtained by leaving out its own observation
#' (leave-one-out). With \code{nsjump > 1}, values between the fitted points
#' are interpolated linearly, as in \code{\link{stl_full_smoother}}. If a
#' leave-one-out fit fails (no other observation with positive weight in the
#' window), the observation itself is returned.
#'
#' @return Numeric vector of length \code{length(y)} containing the smoothed
#'   seasonal component.
#'
#' @seealso \code{\link{stl_subseries_smoother}}
#'
#' @author Daniel Ollech
#' 
#' @keywords internal

stl_subseries_smoother_cv <- function(y, period, ns, isdeg, nsjump, userw, rw) {
  stl_subseries_smoother(y, period, ns, isdeg, nsjump, userw, rw,
                         n_ext = 0L, loo = TRUE)
}


#' Run cross-validation for the seasonal window
#'
#' Evaluates several candidate seasonal window lengths via cross-validation and
#' selects the one that minimizes a chosen error metric.
#'
#' @param work1 Numeric vector. Trend-adjusted series (e.g., \code{y - trend}).
#' @param period Numeric. Seasonal period (e.g., 12 for monthly data); may be non-integer.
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
#' \code{\link{calculate_error_metric}}. It will never approve s_window = 3, because this window size does not smooth the data, the weights in the local regression is (0,1,0), so no smoothing occurs. Technically s_window = 3 drops out, because for the comparison of the cross-validation errors only time points that could be removed and still be smoothed are considered.
#'
#' @return An object of class \code{"cv_results"}, which is a list with components:
#' \item{cv_choice}{Integer. Selected seasonal window length.}
#' \item{error_metrics}{Named numeric vector of error metric values for each candidate.}
#'
#' @seealso \code{\link{stl_subseries_smoother_cv}}, \code{\link{calculate_error_metric}},
#'   \code{\link{print.cv_results}}
#'
#' @author Daniel Ollech
#' 
#' @keywords internal

run_cross_validation <- function(  
    work1,  
    period,  
    s_window_candidates,  
    s_degree,  
    s_jump,  
    userw,  
    rw,  
    error_metric  
) {  
  if (!is.numeric(s_window_candidates) ||  
      length(s_window_candidates) == 0L ||  
      any(!is.finite(s_window_candidates))) {  
    stop("`s_window_candidates` must contain finite numeric values.",  
         call. = FALSE)  
  }  
  
  s_window_candidates <- as.integer(s_window_candidates)  
  
  fits <- vapply(  
    s_window_candidates,  
    function(ns) {  
      stl_subseries_smoother_cv(  
        work1,  
        period,  
        ns,  
        s_degree,  
        s_jump,  
        userw,  
        rw  
      )  
    },  
    numeric(length(work1))  
  )  
  
  fits <- as.matrix(fits)  
  
  coverage <- colMeans(is.finite(fits))  
  eligible <- coverage >= 0.6  
  
  if (!any(eligible)) {  
    stop(  
      "No `s_window` candidate can be cross-validated for this series.",  
      call. = FALSE  
    )  
  }  
  
  common <- is.finite(work1) &  
    apply(  
      fits[, eligible, drop = FALSE],  
      1L,  
      function(r) all(is.finite(r))  
    )  
  
  if (!any(common)) {  
    stop(  
      "No common finite observations are available for cross-validation.",  
      call. = FALSE  
    )  
  }  
  
  error_metrics <- rep(  
    NA_real_,  
    length(s_window_candidates)  
  )  
  names(error_metrics) <- s_window_candidates  
  
  error_metrics[eligible] <- vapply(  
    which(eligible),  
    function(i) {  
      calculate_error_metric(  
        x = fits[common, i],  
        y = work1[common],  
        error_metric = error_metric  
      )  
    },  
    numeric(1)  
  )  
  
  if (all(!is.finite(error_metrics))) {  
    stop(  
      "Cross-validation produced no finite error metrics.",  
      call. = FALSE  
    )  
  }  
  
  out <- list(  
    cv_choice = s_window_candidates[which.min(error_metrics)],  
    error_metrics = error_metrics,  
    coverage = coverage  
  )  
  
  class(out) <- "cv_results"  
  out  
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

print.cv_results <- function(x, ...) {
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
#' Non-finite values are omitted from the calculation. If no finite paired  
#' observations remain, \code{NA} is returned.  
#'
#' @return Numeric scalar, the value of the chosen error metric.
#' @author Daniel Ollech
#' 
#' @keywords internal

calculate_error_metric <- function(x, y, error_metric = "RMSE") {  
  
  if (!is.character(error_metric) ||  
      length(error_metric) != 1L ||  
      is.na(error_metric)) {  
    stop("`error_metric` must be one of: 'MAE', 'MSE', or 'RMSE'.",  
         call. = FALSE)  
  }  
  
  error_metric <- tolower(error_metric)  
  
  if (!error_metric %in% c("mae", "mse", "rmse")) {  
    stop("`error_metric` must be one of: 'MAE', 'MSE', or 'RMSE'.",  
         call. = FALSE)  
  }  
  
  if (length(x) != length(y)) {  
    stop("`x` and `y` must have the same length.", call. = FALSE)  
  }  
  
  ok <- is.finite(x) & is.finite(y)  
  
  if (!any(ok)) {  
    return(NA)  
  }  
  
  error <- x[ok] - y[ok]  
  
  switch(  
    error_metric,  
    mae = mean(abs(error)),  
    mse = mean(error^2),  
    rmse = sqrt(mean(error^2))  
  )  
}  

#' Plot an STL decomposition fitted by stlpro  
#'  
#' Plot the reconstructed observed series and its seasonal, trend, and  
#' remainder components.  
#'  
#' @param x An object returned by [stlpro::stl()].  
#' @param plot_type Either `"multiple"` for one panel per component or  
#'   `"single"` for one plot containing all components.  
#' @param multiplicative Logical. Is the decomposition multiplicative?  
#'   If `NULL`, the method looks for `x$call$multiplicative`. If this is not  
#'   available, as in older `stlpro` objects, an additive decomposition is  
#'   assumed.  
#' @param xlab Label for the x-axis.  
#' @param ylab Label for the y-axis of the observed-data panel.  
#' @param main Optional overall plot title.  
#' @param labels Optional character vector of length four giving labels for  
#'   the observed, seasonal, trend, and remainder panels.  
#' @param col Colours used for the observed, seasonally adjusted, seasonal,  
#'   trend, and remainder series, respectively.  
#' @param lwd Line width.  
#' @param ... Further graphical parameters passed to [graphics::plot()].  
#'  
#' @return Invisibly returns `x`.  
#'  
#' @method plot stlpro  
#' @export  

plot.stlpro <- function(  
    x,  
    plot_type = c("multiple", "single"),  
    multiplicative = NULL,  
    xlab = "",  
    ylab = "data",  
    main = NULL,  
    labels = c(  
      "Unadjusted and adjusted series",  
      "Seasonal component",  
      "Trend component",  
      "Remainder component"  
    ),  
    col = c("#071108", "#D31B0D", "#d35e13", "#417246", "#2274A5"),  
    lwd = 1,  
    ...) {  
  
  plot_type <- match.arg(plot_type)  
  
  ## Validate the object structure.  
  if (is.null(x$seasonal) || is.null(x$trend) || is.null(x$remainder) || is.null(x$sa)) {  
    stop(  
      "Object must contain 'seasonal', 'trend', 'remainder', and 'sa' components.",  
      call. = FALSE  
    )  
  }  
  
  seasonal <- x$seasonal  
  trend <- x$trend  
  remainder <- x$remainder  
  sa <- x$sa
  
  n <- length(seasonal)  
  
  if (length(trend) != n || length(remainder) != n) {  
    stop(  
      "The seasonal, trend, and remainder components must have equal length.",  
      call. = FALSE  
    )  
  }  
  
  ## Determine whether this was additive or multiplicative.  
  ##  
  ## Current stlpro objects shown in the question do not store this  
  ## information, so additive is the safe default.  
  if (is.null(multiplicative)) {  
    multiplicative <- isTRUE(x$call$multiplicative)  
  }  
  
  ## Reconstruct the observed series because the current stlpro object  
  ## does not retain the original input data.  
  observed <- if (isTRUE(multiplicative)) {  
    seasonal * trend * remainder  
  } else {  
    seasonal + trend + remainder  
  }  
  
  if (!stats::is.ts(observed) || !stats::is.ts(sa)) {
    observed <- stats::ts(observed)
    sa <- stats::ts(sa)
  }
  
  ## Use the time scale of a ts component, where available.  
  ##  
  ## Usually all components should have the same tsp attributes. We prefer  
  ## seasonal, then trend, then remainder.  
  component_for_time <- if (stats::is.ts(seasonal)) {  
    seasonal  
  } else if (stats::is.ts(trend)) {  
    trend  
  } else if (stats::is.ts(remainder)) {  
    remainder  
  } else {  
    NULL  
  }  
  
  if (!is.null(component_for_time)) {  
    time_index <- as.numeric(stats::time(component_for_time))  
  } else {  
    time_index <- seq_len(n)  
  }  
  
  ## Labels and colours must have one entry per component.  
  if (length(labels) != 4L) {  
    stop("'labels' must be a character vector of length 4.", call. = FALSE)  
  }  
  
  ## Colours are ordered as:  
  ## observed, seasonally adjusted, seasonal, trend, remainder.
  if (length(col) != 5L) {  
    stop(  
      "'col' must be a character vector of length 5: observed, seasonally adjusted, seasonal, trend, and remainder.",  
      call. = FALSE  
    )  
  }  
  
  if (is.null(main)) {  
    period <- x$call$period  
    
    period_text <- if (!is.null(period)) {  
      paste0(", period = ", format(period, trim = TRUE))  
    } else {  
      ""  
    }  
    
    decomposition_text <- if (isTRUE(multiplicative)) {  
      "Multiplicative STL decomp."  
    } else {  
      "Additive STL decomp."  
    } 
    
    s_window_text <- paste(", s_window:", x$call$s_window_used)
    
    main <- paste0(decomposition_text, period_text, s_window_text)  
  }  
  
  ## Seasonal and remainder components should be centred at zero for an  
  ## additive model and around one for a multiplicative model.  
  reference <- if (isTRUE(multiplicative)) 1 else 0  
  
  draw_panel <- function(y, panel_main, panel_col,  
                         show_x_axis = FALSE, reference_line = FALSE) {  
    
    graphics::plot(  
      time_index,  
      y,  
      type = "l",  
      col = panel_col,  
      lwd = lwd,  
      xlab = if (show_x_axis) xlab else "",  
      ylab = "",  
      main = panel_main,  
      xaxt = if (show_x_axis) "s" else "n",  
      ...  
    )  
    
    if (reference_line) {  
      graphics::abline(  
        h = reference,  
        col = "grey70",  
        lty = 2  
      )  
    }  
  }  
  
  if (identical(plot_type, "multiple")) {  
    old_par <- graphics::par(no.readonly = TRUE)  
    on.exit(graphics::par(old_par), add = TRUE)  
    
    graphics::par(  
      mfrow = c(4, 1),  
      mar = c(2.5, 4, 2.5, 0),  
      oma = c(1, 0, 2, 0)  
    )  

    stats::ts.plot(  
      observed, sa,  
      main = labels[1],  
      xlab = "",
      ylab = "",  
      col = c(col[1], col[2])
    )  
    
    graphics::legend(  
      "topleft",  
      legend = c("Observed", "Seasonally adjusted"),  
      col = c(col[1], col[2]),  
      lty = 1,   
      bty = "n"  
    )  
    
    draw_panel(  
      seasonal,  
      panel_main = labels[2],   
      panel_col = col[3],  
      show_x_axis = FALSE,  
      reference_line = TRUE  
    )  
    
    draw_panel(  
      trend,  
      panel_main = labels[3], 
      panel_col = col[4],  
      show_x_axis = FALSE  
    )  
    
    draw_panel(  
      remainder,  
      panel_main = labels[4],    
      panel_col = col[5],  
      show_x_axis = TRUE,  
      reference_line = TRUE  
    )  
    
    graphics::mtext(  
      main,  
      side = 3,  
      outer = TRUE,  
      line = 0,  
      font = 2  
    )  
  }  
  
  if (identical(plot_type, "single")) {  
    component_col <- col[c(1, 2, 4)]  
    
    ## Initialise the plot with the unadjusted series.  
    graphics::plot(  
      x = time_index,  
      y = as.numeric(observed),  
      type = "l",  
      lty = 1,  
      lwd = lwd,  
      col = component_col[1],  
      xlab = xlab,  
      ylab = ylab,  
      main = main,  
      ...  
    ) 
    
    ## Add the seasonally adjusted series and trend explicitly.  
    graphics::lines(  
      x = time_index,  
      y = as.numeric(sa),  
      lty = 1,  
      lwd = lwd,  
      col = component_col[2]  
    )  
    
    graphics::lines(  
      x = time_index,  
      y = as.numeric(trend),  
      lty = 1,  
      lwd = lwd,  
      col = component_col[3]  
    )   
    
    graphics::legend(  
      "topleft",  
      legend = c("Unadjusted", "Seasonally adjusted", "Trend"),  
      col = component_col,  
      lty = 1,  
      lwd = lwd,  
      bty = "n"  
    )  
  }  
  
  invisible(x)   
}  