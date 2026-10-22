test_that("calculate_error_metric calculates MAE correctly", {  
  calculate_error_metric <- stlpro_internal("calculate_error_metric")  
  
  x <- c(1, 2, 3)  
  y <- c(2, 4, 3)  
  
  expect_equal(  
    calculate_error_metric(x, y, "MAE"),  
    mean(c(1, 2, 0))  
  )  
})  

test_that("calculate_error_metric calculates MSE correctly", {  
  calculate_error_metric <- stlpro_internal("calculate_error_metric")  
  
  x <- c(1, 2, 3)  
  y <- c(2, 4, 3)  
  
  expect_equal(  
    calculate_error_metric(x, y, "MSE"),  
    mean(c(1, 4, 0))  
  )  
})  

test_that("calculate_error_metric calculates RMSE correctly", {  
  calculate_error_metric <- stlpro_internal("calculate_error_metric")  
  
  x <- c(1, 2, 3)  
  y <- c(2, 4, 3)  
  
  expect_equal(  
    calculate_error_metric(x, y, "RMSE"),  
    sqrt(mean(c(1, 4, 0)))  
  )  
})  

test_that("calculate_error_metric is case-insensitive", {  
  calculate_error_metric <- stlpro_internal("calculate_error_metric")  
  
  x <- c(1, 2, 3)  
  y <- c(2, 4, 3)  
  
  expect_equal(  
    calculate_error_metric(x, y, "mae"),  
    calculate_error_metric(x, y, "MAE")  
  )  
  
  expect_equal(  
    calculate_error_metric(x, y, "rmse"),  
    calculate_error_metric(x, y, "RMSE")  
  )  
})  

test_that("calculate_error_metric handles missing values", {  
  calculate_error_metric <- stlpro_internal("calculate_error_metric")  
  
  x <- c(1, NA, 3)  
  y <- c(2, 4, 3)  
  
  expect_equal(  
    calculate_error_metric(x, y, "MAE"),  
    mean(c(1, 0))  
  )  
})  

test_that("calculate_error_metric rejects unsupported metrics", {  
  calculate_error_metric <- stlpro_internal("calculate_error_metric")  
  
  expect_error(  
    calculate_error_metric(1:3, 1:3, "not-a-metric"),  
    "error_metric"  
  )  
})  

test_that("calculate_error_metric rejects unequal lengths", {  
  calculate_error_metric <- stlpro_internal("calculate_error_metric")  
  
  expect_error(  
    calculate_error_metric(1:3, 1:4, "RMSE")  
  )  
})  