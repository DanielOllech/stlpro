test_that("single_stl_run returns seasonal and trend components", {  
  single_stl_run <- stlpro_internal("single_stl_run")  
  
  y <- make_additive_series(n = 120, period = 12)  
  n <- length(y)  
  
  out <- single_stl_run(  
    y = y,  
    trend = rep(0, n),  
    userw = FALSE,  
    rw = rep(1, n),  
    period = 12,  
    s_window = 13,  
    s_degree = 0,  
    s_jump = 1,  
    l_window = 13,  
    l_degree = 1,  
    l_jump = 1,  
    t_window = 19,  
    t_degree = 1,  
    t_jump = 1,  
    s_window_candidates = c(7, 9, 13),  
    error_metric = "RMSE",  
    first_round = FALSE,  
    multiplicative = FALSE  
  )  
  
  expect_named(out, c("season", "trend", "use_swindow", "cv_results"))  
  expect_length(out$season, n)  
  expect_length(out$trend, n)  
  expect_equal(out$use_swindow, 13)  
  expect_null(out$cv_results)  
  
  expect_true(all(is.finite(out$season)))  
  expect_true(all(is.finite(out$trend)))  
})  

test_that("single_stl_run works for multiplicative decomposition", {  
  single_stl_run <- stlpro_internal("single_stl_run")  
  
  y <- make_multiplicative_series(n = 120, period = 12)  
  n <- length(y)  
  
  out <- single_stl_run(  
    y = y,  
    trend = rep(1, n),  
    userw = FALSE,  
    rw = rep(1, n),  
    period = 12,  
    s_window = 13,  
    s_degree = 0,  
    s_jump = 1,  
    l_window = 13,  
    l_degree = 1,  
    l_jump = 1,  
    t_window = 19,  
    t_degree = 1,  
    t_jump = 1,  
    s_window_candidates = c(7, 9, 13),  
    error_metric = "RMSE",  
    first_round = FALSE,  
    multiplicative = TRUE  
  )  
  
  expect_length(out$season, n)  
  expect_length(out$trend, n)  
  
  expect_true(all(is.finite(out$season)))  
  expect_true(all(is.finite(out$trend)))  
  
  expect_true(all(out$season > 0))  
  expect_true(all(out$trend > 0))  
})  


test_that("single_stl_run rejects an invalid s_window", {  
  single_stl_run <- stlpro_internal("single_stl_run")  
  
  y <- make_additive_series(n = 120, period = 12)  
  n <- length(y)  
  
  expect_error(  
    single_stl_run(  
      y = y,  
      trend = rep(0, n),  
      userw = FALSE,  
      rw = rep(1, n),  
      period = 12,  
      s_window = c(7, 13),  
      s_degree = 0,  
      s_jump = 1,  
      l_window = 13,  
      l_degree = 1,  
      l_jump = 1,  
      t_window = 19,  
      t_degree = 1,  
      t_jump = 1,  
      s_window_candidates = c(7, 9, 13),  
      error_metric = "RMSE",  
      first_round = FALSE,  
      multiplicative = FALSE  
    ),  
    "s_window"  
  )  
})  
