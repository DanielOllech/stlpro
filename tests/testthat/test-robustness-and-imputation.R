test_that("stl_robustness_weights returns values between zero and one", {  
  stl_robustness_weights <- stlpro_internal("stl_robustness_weights")  
  
  y <- c(0, 0.1, 0.2, 0.3, 10)  
  fit <- rep(0, length(y))  
  
  rw <- stl_robustness_weights(y, fit)  
  
  expect_length(rw, length(y))  
  expect_true(all(rw >= 0))  
  expect_true(all(rw <= 1))  
  
  # The large outlier should receive zero or very low weight.  
  expect_equal(rw[5], 0)  
})  

test_that("stl_robustness_weights gives unit weights for exact fits", {  
  stl_robustness_weights <- stlpro_internal("stl_robustness_weights")  
  
  y <- c(1, 2, 3, 4, 5)  
  rw <- stl_robustness_weights(y, y)  
  
  expect_equal(rw, rep(1, length(y)))  
})  

test_that("impute_missing_localreg imputes a missing central value", {  
  impute_missing_localreg <- stlpro_internal("impute_missing_localreg")  
  
  y <- seq_len(20)  
  y[10] <- NA_real_  
  
  out <- impute_missing_localreg(  
    y = y,  
    window = 7,  
    ideg = 1  
  )  
  
  expect_length(out, length(y))  
  expect_true(is.finite(out[10]))  
  
  # Since the original series is exactly linear, the imputed value should be 10.  
  expect_equal(out[10], 10, tolerance = 1e-8)  
})  

test_that("impute_missing_localreg leaves observed values unchanged", {  
  impute_missing_localreg <- stlpro_internal("impute_missing_localreg")  
  
  y <- seq_len(20)  
  y[10] <- NA_real_  
  
  out <- impute_missing_localreg(y, window = 7, ideg = 1)  
  
  expect_equal(out[-10], y[-10])  
})  

test_that("impute_missing_localreg accepts supplied robustness weights", {  
  impute_missing_localreg <- stlpro_internal("impute_missing_localreg")  
  
  y <- seq_len(20)  
  y[10] <- NA_real_  
  
  rw <- rep(1, length(y))  
  rw[9] <- 0  
  
  out <- impute_missing_localreg(  
    y = y,  
    window = 7,  
    ideg = 1,  
    userw = TRUE,  
    rw = rw  
  )  
  
  expect_true(is.finite(out[10]))  
})  