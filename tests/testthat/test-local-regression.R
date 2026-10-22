test_that("local_regression fits a linear series", {  
  local_regression <- stlpro_internal("local_regression")  
  
  y <- seq_len(20)  
  rw <- rep(1, length(y))  
  
  fit <- local_regression(  
    y = y,  
    len = 7,  
    ideg = 1,  
    xs = 10,  
    nleft = 7,  
    nright = 13,  
    userw = FALSE,  
    rw = rw  
  )  
  
  expect_true(fit$ok)  
  expect_equal(fit$ys, 10, tolerance = 1e-10)  
  expect_true(all(is.finite(fit$weights)))  
})  

test_that("local_regression can use robustness weights", {  
  local_regression <- stlpro_internal("local_regression")  
  
  y <- seq_len(20)  
  rw <- rep(1, length(y))  
  rw[10] <- 0  
  
  fit <- local_regression(  
    y = y,  
    len = 7,  
    ideg = 1,  
    xs = 10,  
    nleft = 7,  
    nright = 13,  
    userw = TRUE,  
    rw = rw  
  )  
  
  expect_true(fit$ok)  
  expect_true(is.finite(fit$ys))  
})  

test_that("stl_full_smoother returns a vector of the correct length", {  
  stl_full_smoother <- stlpro_internal("stl_full_smoother")  
  
  y <- make_additive_series(n = 120)  
  rw <- rep(1, length(y))  
  
  out <- stl_full_smoother(  
    y = y,  
    len = 13,  
    ideg = 1,  
    njump = 1,  
    userw = FALSE,  
    rw = rw  
  )  
  
  expect_length(out, length(y))  
  expect_true(all(is.finite(out)))  
})  

test_that("stl_full_smoother handles skipped evaluations", {  
  stl_full_smoother <- stlpro_internal("stl_full_smoother")  
  
  y <- make_additive_series(n = 120)  
  rw <- rep(1, length(y))  
  
  out <- stl_full_smoother(  
    y = y,  
    len = 13,  
    ideg = 1,  
    njump = 3,  
    userw = FALSE,  
    rw = rw  
  )  
  
  expect_length(out, length(y))  
  expect_true(all(is.finite(out)))  
})  

test_that("stl_full_smoother preserves a constant series", {  
  stl_full_smoother <- stlpro_internal("stl_full_smoother")  
  
  y <- rep(7, 100)  
  rw <- rep(1, length(y))  
  
  out <- stl_full_smoother(  
    y = y,  
    len = 13,  
    ideg = 1,  
    njump = 1,  
    userw = FALSE,  
    rw = rw  
  )  
  
  expect_equal(out, y, tolerance = 1e-10)  
})  