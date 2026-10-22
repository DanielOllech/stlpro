test_that("simple_moving_average calculates expected values", {  
  simple_moving_average <- stlpro_internal("simple_moving_average")  
  
  x <- 1:5  
  
  expect_equal(  
    simple_moving_average(x, 3),  
    c(2, 3, 4)  
  )  
  
  expect_length(simple_moving_average(x, 2), 4)  
})  

test_that("fractional_moving_average calculates expected values", {  
  fractional_moving_average <- stlpro_internal("fractional_moving_average")  
  
  x <- 1:5  
  
  # Span 2.5:  
  # forward first result = (1 + 2 + 0.5 * 3) / 2.5 = 1.8  
  expect_equal(  
    fractional_moving_average(x, p = 2.5),  
    c(1.8, 2.8, 3.8),  
    tolerance = 1e-10  
  )  
  
  # Reverse first result = (0.5 * 1 + 2 + 3) / 2.5 = 2.2  
  expect_equal(  
    fractional_moving_average(x, p = 2.5, reverse = TRUE),  
    c(2.2, 3.2, 4.2),  
    tolerance = 1e-10  
  )  
})  

test_that("fractional moving average agrees with simple moving average for integer spans", {  
  simple_moving_average <- stlpro_internal("simple_moving_average")  
  fractional_moving_average <- stlpro_internal("fractional_moving_average")  
  
  x <- c(2, 5, 1, 7, 4, 6, 3)  
  
  expect_equal(  
    fractional_moving_average(x, 3),  
    simple_moving_average(x, 3),  
    tolerance = 1e-10  
  )  
})  

test_that("stl_lowpassfilter has the expected output length", {  
  stl_lowpassfilter <- stlpro_internal("stl_lowpassfilter")  
  
  x <- make_additive_series(n = 100)  
  
  out_integer <- stl_lowpassfilter(x, period = 12)  
  expect_length(out_integer, 100 - 2 * 12)  
  expect_true(all(is.finite(out_integer)))  
  
  out_fractional <- stl_lowpassfilter(x, period = 3.5)  
  expect_length(out_fractional, 100 - 2 * ceiling(3.5))  
  expect_true(all(is.finite(out_fractional)))  
})  

test_that("stl_lowpassfilter preserves a constant series", {  
  stl_lowpassfilter <- stlpro_internal("stl_lowpassfilter")  
  
  x <- rep(5, 100)  
  
  expect_equal(  
    stl_lowpassfilter(x, 12),  
    rep(5, 100 - 24),  
    tolerance = 1e-10  
  )  
})  