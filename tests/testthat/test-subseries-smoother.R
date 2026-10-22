test_that("stl_subseries_smoother returns extended output", {  
  stl_subseries_smoother <- stlpro_internal("stl_subseries_smoother")  
  
  y <- make_additive_series(n = 120, period = 12)  
  rw <- rep(1, length(y))  
  
  out <- stl_subseries_smoother(  
    y = y,  
    period = 12,  
    ns = 13,  
    isdeg = 0,  
    nsjump = 1,  
    userw = FALSE,  
    rw = rw  
  )  
  
  expect_length(out, length(y) + 2 * 12)  
  expect_true(all(is.finite(out)))  
})  

test_that("stl_subseries_smoother supports fractional periods", {  
  stl_subseries_smoother <- stlpro_internal("stl_subseries_smoother")  
  
  y <- make_additive_series(n = 120, period = 3.5)  
  rw <- rep(1, length(y))  
  
  out <- stl_subseries_smoother(  
    y = y,  
    period = 3.5,  
    ns = 13,  
    isdeg = 0,  
    nsjump = 1,  
    userw = FALSE,  
    rw = rw  
  )  
  
  expect_length(out, length(y) + 2 * ceiling(3.5))  
  expect_true(all(is.finite(out)))  
})  

test_that("stl_subseries_smoother_cv returns same-length output", {  
  stl_subseries_smoother_cv <- stlpro_internal("stl_subseries_smoother_cv")  
  
  y <- make_additive_series(n = 120, period = 12)  
  rw <- rep(1, length(y))  
  
  out <- stl_subseries_smoother_cv(  
    y = y,  
    period = 12,  
    ns = 13,  
    isdeg = 0,  
    nsjump = 1,  
    userw = FALSE,  
    rw = rw  
  )  
  
  expect_length(out, length(y))  
})  

test_that("subseries smoothing uses robustness weights when requested", {  
  stl_subseries_smoother <- stlpro_internal("stl_subseries_smoother")  
  
  y <- make_additive_series(n = 120, period = 12)  
  rw <- rep(1, length(y))  
  rw[40] <- 0  
  
  out <- stl_subseries_smoother(  
    y = y,  
    period = 12,  
    ns = 13,  
    isdeg = 0,  
    nsjump = 1,  
    userw = TRUE,  
    rw = rw  
  )  
  
  expect_length(out, length(y) + 2 * 12)  
  expect_true(all(is.finite(out)))  
})  