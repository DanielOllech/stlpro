test_that("stl returns a valid additive decomposition", {  
  y <- make_additive_series(n = 120, period = 12)  
  
  result <- stlpro::stl(  
    y = y,  
    period = 12,  
    multiplicative = FALSE,  
    s_window = 13,  
    inner = 2,  
    outer = 0  
  )  
  
  expect_type(result, "list")  
  
  expect_named(  
    result,  
    c(  
      "seasonal",  
      "trend",  
      "remainder", 
      "sa",
      "weights",  
      "call",  
      "cv_results"  
    )  
  )  
  
  expect_length(result$seasonal, length(y))  
  expect_length(result$trend, length(y))  
  expect_length(result$remainder, length(y))  
  expect_length(result$weights, length(y))  
  
  expect_true(all(is.finite(result$seasonal)))  
  expect_true(all(is.finite(result$trend)))  
  expect_true(all(is.finite(result$remainder)))  
})  

test_that("additive STL components reconstruct the input series", {  
  y <- make_additive_series(n = 120, period = 12)  
  
  result <- stlpro::stl(  
    y = y,  
    period = 12,  
    multiplicative = FALSE,  
    s_window = 13,  
    inner = 2,  
    outer = 0  
  )  
  
  reconstructed <- result$seasonal +  
    result$trend +  
    result$remainder  
  
  expect_equal(reconstructed, y, tolerance = 1e-8)  
})  

test_that("stl returns a valid multiplicative decomposition", {  
  y <- make_multiplicative_series(n = 120, period = 12)  
  
  result <- stlpro::stl(  
    y = y,  
    period = 12,  
    multiplicative = TRUE,  
    s_window = 13,  
    inner = 2,  
    outer = 0  
  )  
  
  expect_length(result$seasonal, length(y))  
  expect_length(result$trend, length(y))  
  expect_length(result$remainder, length(y))  
  
  expect_true(all(is.finite(result$seasonal)))  
  expect_true(all(is.finite(result$trend)))  
  expect_true(all(is.finite(result$remainder)))  
  
  expect_true(all(result$seasonal > 0))  
  expect_true(all(result$trend > 0))  
  expect_true(all(result$remainder > 0))  
})  

test_that("multiplicative STL components reconstruct the input series", {  
  y <- make_multiplicative_series(n = 120, period = 12)  
  
  result <- stlpro::stl(  
    y = y,  
    period = 12,  
    multiplicative = TRUE,  
    s_window = 13,  
    inner = 2,  
    outer = 0  
  )  
  
  reconstructed <- result$seasonal *  
    result$trend *  
    result$remainder  
  
  expect_equal(reconstructed, y, tolerance = 1e-8)  
})  

test_that("stl accepts a ts object and uses its frequency when period is NULL", {  
  y <- stats::ts(  
    make_additive_series(n = 120, period = 12),  
    frequency = 12  
  )  
  
  result <- stlpro::stl(  
    y = y,  
    period = NULL,  
    s_window = 13  
  )  
  
  expect_equal(result$call$period, 12)  
})  

test_that("stl supports a fractional seasonal period", {  
  y <- make_additive_series(n = 140, period = 3.5)  
  
  result <- stlpro::stl(  
    y = y,  
    period = 3.5,  
    multiplicative = FALSE,  
    s_window = 13,  
    inner = 2,  
    outer = 0  
  )  
  
  expect_length(result$seasonal, length(y))  
  expect_true(all(is.finite(result$seasonal)))  
})  

test_that("stl robust TRUE forces classic robust iteration settings", {  
  y <- make_additive_series(n = 120, period = 12)  
  
  result <- stlpro::stl(  
    y = y,  
    period = 12,  
    s_window = 13,  
    inner = 9,  
    outer = 4,  
    robust = TRUE  
  )  
  
  expect_equal(result$call$inner, 1L)  
  expect_equal(result$call$outer, 15L)  
  expect_true(result$call$robust)  
})  

test_that("stl robust FALSE forces non-robust iteration settings", {  
  y <- make_additive_series(n = 120, period = 12)  
  
  result <- stlpro::stl(  
    y = y,  
    period = 12,  
    s_window = 13,  
    inner = 9,  
    outer = 4,  
    robust = FALSE  
  )  
  
  expect_equal(result$call$inner, 2L)  
  expect_equal(result$call$outer, 0L)  
  expect_false(result$call$robust)  
})  

test_that("stl robust NULL preserves supplied iteration settings", {  
  y <- make_additive_series(n = 120, period = 12)  
  
  result <- stlpro::stl(  
    y = y,  
    period = 12,  
    s_window = 13,  
    inner = 3,  
    outer = 2,  
    robust = NULL  
  )  
  
  expect_equal(result$call$inner, 3L)  
  expect_equal(result$call$outer, 2L)  
  expect_null(result$call$robust)  
})  

test_that("stl uses expected defaults for inner iterations", {  
  y <- make_additive_series(n = 120, period = 12)  
  
  non_robust <- stlpro::stl(  
    y = y,  
    period = 12,  
    s_window = 13,  
    inner = NULL,  
    outer = 0  
  )  
  
  robust <- stlpro::stl(  
    y = y,  
    period = 12,  
    s_window = 13,  
    inner = NULL,  
    outer = 1  
  )  
  
  expect_equal(non_robust$call$inner, 2L)  
  expect_equal(robust$call$inner, 1L)  
})  

test_that("stl rejects invalid input", {  
  y <- make_additive_series(n = 120, period = 12)  
  
  expect_error(  
    stlpro::stl(y, period = 1),  
    "period"  
  )  
  
  expect_error(  
    stlpro::stl(y, period = Inf),  
    "period"  
  )  
  
  expect_error(  
    stlpro::stl(rep(NA_real_, 100), period = 12),  
    "cannot be all missing"  
  )  
  
  expect_error(  
    stlpro::stl(y, period = 12, robust = NA),  
    "robust"  
  )  
  
  expect_error(  
    stlpro::stl(y, period = 12, robust = c(TRUE, FALSE)),  
    "robust"  
  )  
})  