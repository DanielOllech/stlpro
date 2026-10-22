#' Enhanced STL Decomposition 
#'
#' Decompose a time series into seasonal, trend, and remainder components using  
#' STL, optionally with robust fitting. Compare to stats::stl it included cross-validation,
#' multiplicative decompositions, allows non-integer seasonal periods and can handle 
#' missing values. 
#'
#' @param y Numeric vector or time series.
#' @param period Seasonal period, can be non-integer. If NULL and y is ts, uses frequency(y).
#' @param multiplicative Logical. If TRUE a multiplicative decomposition is calculated, additive otherwise.
#' @param s_window Seasonal window (odd integer >= 3). If NULL, is set using cross-validation.
#' @param t_window Trend window (odd integer >= 3). If NULL, uses the default, namely nextodd(ceiling((1.5*period) / (1-(1.5/s_window)))).
#' @param l_window Low-pass window (odd integer >= 3). If NULL, uses default.
#' @param s_degree Degree of locally-fitted polynomial in seasonal smoothing (0 or 1).
#' @param t_degree Degree of locally-fitted polynomial in trend smoothing (0 or 1).
#' @param l_degree Degree of locally-fitted polynomial in low-pass smoothing (0 or 1).
#' @param s_jump Seasonal jump (integer >= 1). If NULL, uses default.
#' @param t_jump Trend jump (integer >= 1). If NULL, uses default.
#' @param l_jump Low-pass jump (integer >= 1). If NULL, uses default.
#' @param inner Number of inner iterations. If `NULL`, uses a default determined  
#'   by `outer`: one inner iteration when `outer > 0`, otherwise two. Ignored  
#'   when `robust` is not `NULL`.  
#' @param outer Number of outer robustifying iterations (default `0`). Ignored  
#'   when `robust` is not `NULL`.  
#' @param robust Logical scalar controlling the robustness iteration settings.  
#'  
#'   If `TRUE`, robust fitting is used with `inner = 1` and `outer = 15`.  
#'   If `FALSE`, non-robust fitting is used with `inner = 2` and `outer = 0`.  
#'   If `NULL` (the default), `inner` and `outer` are used as supplied.  
#' @param s_window_candidates Candidates for cross-validation based selection  
#'   of `s_window`.  
#' @param error_metric Error metric used for cross-validation: `"MAE"`, `"MSE"` or  
#'   `"RMSE"`.  
#' @details  
#' Values of `period` that are within `1e-8` of an integer are rounded to that  
#' integer. Values must be finite scalars greater than 1.  
#' @return A list with components: seasonal, trend, remainder, sa, weights, call, cv_results.
#' @examples
#' 
#' set.seed(3012)  
#'
#' # -----------------------------------------------------------------------------  
#' # Monthly series: additive, customised, and multiplicative decompositions  
#' # -----------------------------------------------------------------------------  
#' 
#' # Generate a series with multiplicative trend, seasonality, and noise.  
#' # The seasonal amplitude therefore changes with the level of the series.  
#' n <- 480  
#' 
#' trend <- 100 + 0.2 * seq_len(n)  
#' season <- exp(0.2 * sin(2 * pi * seq_len(n) / 12))  
#' noise <- exp(rnorm(n, sd = 0.06))  
#' 
#' y <- ts(  
#'   trend * season * noise,  
#'   frequency = 12,  
#'   start = c(2010, 1)  
#' )  
#' 
#' # By default, stlpro fits an additive decomposition and performs  
#' # cross-validation for the relevant settings.  
#' fit_additive <- stl(y)  
#' 
#' # Inspect the cross-validation results.  
#' fit_additive$cv_results  
#' 
#' # Plot the original series, estimated trend, and seasonally adjusted series.  
#' plot(fit_additive, plot_type = "single")  
#' 
#' # Window and jump parameters are analogous to those in stats::stl(),  
#' # but stlpro uses snake_case argument names.  
#' fit_custom <- stl(  
#' y,  
#' s_window = 101,  
#' t_window = 13,  
#' s_jump = 3  
#' )  
#' 
#' # Plot the complete decomposition.  
#' plot(fit_custom)  
#' 
#' # The data-generating process is multiplicative: both the seasonal  
#' # component and the noise are multiplied by the trend. A multiplicative  
#' # decomposition is therefore expected to be more appropriate here.  
#' fit_multiplicative <- stl(y, multiplicative = TRUE)  
#' 
#' # Compare the seasonally adjusted series. Additive adjustment removes  
#' # seasonality by subtraction, whereas multiplicative adjustment removes  
#' # seasonality by division.  
#' ts.plot(  
#' y,  
#' fit_additive$sa,  
#' fit_multiplicative$sa,  
#' col = c("grey40", "orange", "steelblue"),  
#' lwd = 1.75,  
#' xlab = "",  
#' ylab = "Value",  
#' main = "Additive and multiplicative seasonal adjustment"  
#' )  
#' 
#' graphics::legend(  
#'   "topleft",  
#'   legend = c(  
#' "Unadjusted",  
#' "Additive adjustment",  
#' "Multiplicative adjustment"  
#' ),  
#' col = c("grey40", "orange", "steelblue"),  
#' lty = 1,  
#' lwd = 1.75,  
#' bty = "n"  
#' )  
#' 
#' # -----------------------------------------------------------------------------  
#' # Non-integer seasonal periods  
#' # -----------------------------------------------------------------------------  
#' 
#' # stlpro can also handle non-integer seasonal periods.  
#' 
#' # Generate a series with a seasonal period of 4.6 observations.  
#' n <- 120  
#' 
#' trend <- 100 + 0.2 * seq_len(n)  
#' season <- exp(0.2 * sin(2 * pi * seq_len(n) / 4.6))  
#' noise <- exp(rnorm(n, sd = 0.06))  
#' 
#' y_noninteger <- ts(  
#' trend * season * noise,  
#' frequency = 4.6  
#' )  
#' 
#' # Fit a model using the correct non-integer seasonal period.  
#' fit_noninteger <- stl(y_noninteger)  
#' 
#' plot(fit_noninteger)  
#' 
#' # For comparison, deliberately specify an incorrect integer period.  
#' # Rounding the true 4.6-observation cycle to 5 can distort the estimated  
#' # seasonal adjustment.  
#' fit_period_5 <- stl(y_noninteger, period = 5)  
#' 
#' plot(fit_period_5)  
#' 
#' # Compare the seasonally adjusted series obtained under the correct  
#' # non-integer period and the incorrectly rounded integer period.  
#' ts.plot(  
#' y_noninteger,  
#' fit_noninteger$sa,  
#' fit_period_5$sa,  
#' col = c("grey40", "steelblue", "firebrick"),  
#' lwd = 1.75,  
#' xlab = "",  
#' ylab = "Value",  
#' main = "Effect of specifying an incorrect seasonal period"  
#' )  
#' 
#' graphics::legend(  
#' "topleft",  
#' legend = c(  
#' "Unadjusted",  
#' "Adjustment using period = 4.6",  
#' "Adjustment using period = 5"  
#' ),  
#' col = c("grey40", "steelblue", "firebrick"),  
#' lty = 1,  
#' lwd = 1.75,  
#' bty = "n"  
#' )  
#' 
#' @author Daniel Ollech
#' @export

stl <- function(y,
                period = NULL,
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
                robust = NULL,  
                s_window_candidates = c(7, 9, 13, 19, 37), 
                error_metric = "RMSE") {
  # Input checks
  if (stats::is.ts(y) && is.null(period)) {
    period <- stats::frequency(y)
  }
  if (is.null(period) || !is.finite(period) || period < 2) {
    stop("`period` must be >= 2")
  }
  if (all(is.na(y))) {
    stop("`y` cannot be all missing values")
  }
  
  # Robustness shortcut. When specified, `robust` overrides `inner` and `outer`.  
  if (!is.null(robust)) {  
    if (!is.logical(robust) || length(robust) != 1L || is.na(robust)) {  
      stop("`robust` must be NULL, TRUE, or FALSE")  
    }  
    
    if (robust) {  
      inner <- 1L  
      outer <- 15L  
    } else {  
      inner <- 2L  
      outer <- 0L  
    }  
  }  

  # Define operators
  if (multiplicative) {
    `%+*%` <- function(a, b) a * b
    `%-/%` <- function(a, b) a / b
  } else {
    `%+*%` <- function(a, b) a + b
    `%-/%` <- function(a, b) a - b
  }
  
  # Preserving the properties of the input series
  y_input <- y 
  
  restore_time_class <- function(x, template) {  
    if (stats::is.ts(template) || inherits(template, "xts")) {  
      out <- template  
      out[] <- x  
      return(out)  
    }  
    
    x  
  } 

  y <- as.numeric(y)
  n <- length(y)
  period <- stl_period(max(2, period))

  # Helper: force odd integer >= 3
  make_odd_atleast3 <- function(x) {
    x <- as.integer(max(3, x))
    if (x %% 2 == 0)
      x <- x + 1L
    x
  }
  
  make_odd_atleast5 <- function(x) {
    x <- as.integer(max(5, x))
    if (x %% 2 == 0)
      x <- x + 1L
    x
  }

  if (!is.null(s_window) && is.numeric(s_window)) {
    s_window <- make_odd_atleast5(s_window) # s_window has to be at least 5
  }

  # Derive t_window and l_window if missing (classic STL defaults)
  if (is.null(t_window)) {
    if (!is.null(s_window) && is.numeric(s_window)) {
      tw <- ceiling((1.5 * period) / (1 - 1.5 / s_window))
      t_window <- make_odd_atleast3(tw)
    } else {
      tw <- ceiling((1.5 * period) / (1 - 1.5 / 13)) # NOTE(DO): If s_window is undefined, we will use s_window=13 in the definition of t_window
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
    l_window <- make_odd_atleast3(period)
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

      
      first_round <- (k == 0 && j == 1)

      upd <- single_stl_run(
        y,
        trend,
        userw,
        rw,
        period,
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
  
  # Restore format of time series object, if available
  season <- restore_time_class(season, y_input)  
  trend <- restore_time_class(trend, y_input)  
  remainder <- restore_time_class(remainder, y_input)  
  sa <- restore_time_class(y %-/% season, y_input)  
  rw <- restore_time_class(rw, y_input) 
  # Output object

  out <- structure(
    list(
      seasonal = season,
      trend = trend,
      remainder = remainder,
      sa = y %-/% season,
      weights = rw,
      call = list(
        period = period,
        multiplicative = multiplicative,
        s_window = s_window,
        s_window_used = upd$use_swindow, # Only relevant, when cross-validation is used; though it is also available in cv_results
        t_window = t_window,
        l_window = l_window,
        s_degree = s_degree,
        t_degree = t_degree,
        l_degree = l_degree,
        s_jump = s_jump,
        t_jump = t_jump,
        l_jump = l_jump,
        inner = inner,
        outer = outer,
        robust = robust,
        s_window_candidates = s_window_candidates,
        error_metric = error_metric
      ),
      cv_results = upd$cv_results
    ),
    class = ("stlpro")
  )
  
  
  
  out
}
