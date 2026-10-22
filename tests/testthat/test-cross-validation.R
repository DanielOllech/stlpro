test_that("run_cross_validation returns a cv_results object", {  
  run_cross_validation <- stlpro_internal("run_cross_validation")  
  
  y <- make_additive_series(n = 120, period = 12)  
  rw <- rep(1, length(y))  
  
  result <- run_cross_validation(  
    work1 = y,  
    period = 12,  
    s_window_candidates = c(7, 9, 13, 19),  
    s_degree = 0,  
    s_jump = 1,  
    userw = FALSE,  
    rw = rw,  
    error_metric = "RMSE"  
  )  
  
  expect_s3_class(result, "cv_results")  
  expect_named(  
    result,  
    c("cv_choice", "error_metrics", "coverage")  
  )  
  
  expect_true(result$cv_choice %in% c(7, 9, 13, 19))  
  expect_length(result$error_metrics, 4)  
  expect_length(result$coverage, 4)  
})  

test_that("run_cross_validation supports fractional periods", {  
  run_cross_validation <- stlpro_internal("run_cross_validation")  
  
  y <- make_additive_series(n = 150, period = 3.5)  
  rw <- rep(1, length(y))  
  
  result <- run_cross_validation(  
    work1 = y,  
    period = 3.5,  
    s_window_candidates = c(7, 9, 13),  
    s_degree = 0,  
    s_jump = 1,  
    userw = FALSE,  
    rw = rw,  
    error_metric = "MAE"  
  )  
  
  expect_s3_class(result, "cv_results")  
  expect_true(result$cv_choice %in% c(7, 9, 13))  
})  

test_that("run_cross_validation records one metric for each candidate", {  
  run_cross_validation <- stlpro_internal("run_cross_validation")  
  
  y <- make_additive_series(n = 120, period = 12)  
  candidates <- c(7, 13, 19)  
  
  result <- run_cross_validation(  
    work1 = y,  
    period = 12,  
    s_window_candidates = candidates,  
    s_degree = 0,  
    s_jump = 1,  
    userw = FALSE,  
    rw = rep(1, length(y)),  
    error_metric = "RMSE"  
  )  
  
  expect_equal(names(result$error_metrics), as.character(candidates))  
  expect_equal(length(result$coverage), length(candidates))  
})  

test_that("print.cv_results prints the selected window", {  
  result <- structure(  
    list(  
      cv_choice = 13L,  
      error_metrics = c("7" = 2.1, "13" = 1.5, "19" = 1.8),  
      coverage = c("7" = 1, "13" = 1, "19" = 1)  
    ),  
    class = "cv_results"  
  )  
  
  output <- capture.output(  
    returned <- print(result)  
  )  
  
  expect_match(output[1], "Choice: 13")  
  expect_match(output[2], "Metrics")  
  expect_type(returned, "character")  
})  
