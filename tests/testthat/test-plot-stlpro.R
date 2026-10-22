

## Run plotting tests on a temporary PDF device. This avoids opening a  
## graphical window during R CMD check and on continuous-integration systems.  
with_plot_device <- function(expr) {  
  file <- tempfile(fileext = ".pdf")  
  
  grDevices::pdf(file = file)  
  on.exit({  
    grDevices::dev.off()  
    unlink(file)  
  }, add = TRUE)  
  
  force(expr)  
}  


make_additive_stlpro <- function(as_ts = FALSE) {  
  n <- 48  
  tt <- seq_len(n)  
  
  seasonal <- 2 * sin(2 * pi * tt / 12)  
  trend <- 20 + 0.1 * tt  
  remainder <- rep(0, n)  
  sa <- trend + remainder
  
  if (as_ts) {  
    seasonal <- stats::ts(  
      seasonal,  
      start = c(2020, 1),  
      frequency = 12  
    )  
    trend <- stats::ts(  
      trend,  
      start = c(2020, 1),  
      frequency = 12  
    )  
    remainder <- stats::ts(  
      remainder,  
      start = c(2020, 1),  
      frequency = 12  
    )  
  }  
  
  structure(  
    list(  
      seasonal = seasonal,  
      trend = trend,  
      remainder = remainder, 
      sa = sa,
      weights = rep(1, n),  
      call = list(  
        period = 12,  
        s_window = 13,  
        s_window_used = 13,  
        t_window = 21,  
        l_window = 13,  
        s_degree = 1,  
        t_degree = 1,  
        l_degree = 1,  
        s_jump = 1,  
        t_jump = 1,  
        l_jump = 1,  
        inner = 2,  
        outer = 0,  
        robust = FALSE  
      ),  
      cv_results = NULL  
    ),  
    class = "stlpro"  
  )  
}  


make_multiplicative_stlpro <- function() {  
  n <- 48  
  tt <- seq_len(n)  
  
  seasonal <- exp(0.15 * sin(2 * pi * tt / 12))  
  trend <- exp(4 + 0.005 * tt)  
  remainder <- rep(1, n)  
  sa <- trend * remainder
  
  structure(  
    list(  
      seasonal = seasonal,  
      trend = trend,  
      remainder = remainder,  
      sa = sa,
      weights = rep(1, n),  
      call = list(  
        period = 12,  
        s_window = 13,  
        s_window_used = 13,  
        t_window = 21,  
        l_window = 13,  
        s_degree = 1,  
        t_degree = 1,  
        l_degree = 1,  
        s_jump = 1,  
        t_jump = 1,  
        l_jump = 1,  
        inner = 2,  
        outer = 0,  
        robust = FALSE,  
        multiplicative = TRUE  
      ),  
      cv_results = NULL  
    ),  
    class = "stlpro"  
  )  
}  


test_that("plot.stlpro is registered as an S3 method", {  
  method <- utils::getS3method(  
    "plot",  
    "stlpro",  
    optional = TRUE  
  )  
  
  expect_true(is.function(method))  
})  


test_that("additive decomposition can be plotted in multiple panels", {  
  fit <- make_additive_stlpro()  
  
  returned <- with_plot_device(  
    plot(fit)  
  )  
  
  expect_identical(returned, fit)  
})  


test_that("additive decomposition can be plotted in a single panel", {  
  fit <- make_additive_stlpro()  
  
  returned <- with_plot_device(  
    plot(fit, plot_type = "single")  
  )  
  
  expect_identical(returned, fit)  
})  


test_that("plot method accepts ts components", {  
  fit <- make_additive_stlpro(as_ts = TRUE)  
  
  expect_true(stats::is.ts(fit$seasonal))  
  expect_true(stats::is.ts(fit$trend))  
  expect_true(stats::is.ts(fit$remainder))  
  
  returned <- with_plot_device(  
    plot(fit)  
  )  
  
  expect_identical(returned, fit)  
})  


test_that("multiplicative decomposition is detected from the fitted object", {  
  fit <- make_multiplicative_stlpro()  
  
  expect_true(isTRUE(fit$call$multiplicative))  
  
  returned <- with_plot_device(  
    plot(fit)  
  )  
  
  expect_identical(returned, fit)  
})  


test_that("multiplicative decomposition can be requested explicitly", {  
  fit <- make_multiplicative_stlpro()  
  
  ## Remove stored information so that the function argument is tested.  
  fit$call$multiplicative <- NULL  
  
  returned <- with_plot_device(  
    plot(fit, multiplicative = TRUE)  
  )  
  
  expect_identical(returned, fit)  
})  


test_that("custom plotting arguments are accepted", {  
  fit <- make_additive_stlpro()  
  
  returned <- with_plot_device(  
    plot(  
      fit,  
      plot_type = "multiple",  
      main = "Test decomposition",  
      xlab = "Time",  
      ylab = "Observed",  
      labels = c(  
        "Data",  
        "Seasonality",  
        "Trend",  
        "Irregular"  
      ),  
      col = c(  
        "black",  
        "steelblue",  
        "firebrick",  
        "grey40", 
        "yellow"
      ),  
      lwd = 2  
    )  
  )  
  
  expect_identical(returned, fit)  
})  


test_that("a single plotting colour is recycled", {  
  fit <- make_additive_stlpro()  
  
  returned <- with_plot_device(  
    plot(  
      fit,  
      col = rep("black", 5)
    )  
  )  
  
  expect_identical(returned, fit)  
})  


test_that("plot method rejects an object with a missing component", {  
  fit <- make_additive_stlpro()  
  fit$seasonal <- NULL  
  
  expect_error(  
    with_plot_device(plot(fit)),  
    "seasonal.*trend.*remainder"  
  )  
})  


test_that("plot method rejects components of unequal length", {  
  fit <- make_additive_stlpro()  
  fit$trend <- fit$trend[-1]  
  
  expect_error(  
    with_plot_device(plot(fit)),  
    "equal length"  
  )  
})  


test_that("plot method rejects invalid labels", {  
  fit <- make_additive_stlpro()  
  
  expect_error(  
    with_plot_device(  
      plot(  
        fit,  
        labels = c("Observed", "Seasonal")  
      )  
    ),  
    "length 4"  
  )  
})  


test_that("plot method rejects an invalid plot type", {  
  fit <- make_additive_stlpro()  
  
  expect_error(  
    with_plot_device(  
      plot(fit, plot_type = "invalid")  
    ),  
    "arg.*should be one of"  
  )  
})  
