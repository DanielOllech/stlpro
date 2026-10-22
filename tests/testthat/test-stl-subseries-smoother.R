
test_that("off-grid positions are interpolated linearly (period = 7/3)", {
  y <- as.numeric(1:40)^2
  cs <- cycle_subseries_cpp(y, 7 / 3, 10L, FALSE, numeric(0))
  expect_equal(attr(cs, "target_index"), 4L)
  expect_equal(cs$position[1:7], 10 + (-3:3) * 7 / 3)
  # 10 + 7/3 = 12.33 -> 2/3 * y[12] + 1/3 * y[13]; 10 + 7 = 17 is an observation
  expect_equal(cs$y[5], 2 / 3 * y[12] + 1 / 3 * y[13])
  expect_equal(cs$y[7], y[17])
  
  # The smoother is linear in y, so smoothing unit vectors gives each
  # observation's weight in the seasonal value at t = 10.
  wt <- vapply(seq_along(y), function(j) {
    e <- numeric(length(y))
    e[j] <- 1
    stl_subseries_smoother_frac_cpp(e, 7 / 3, 7L, 1L, 1L, FALSE, numeric(0), 3L)[10 + 3]
  }, numeric(1))
  expect_equal(wt[12] / wt[13], 2)  # 0.67 : 0.33
  expect_equal(wt[8] / wt[7], 2)    # 10 - 7/3 = 7.67
  expect_equal(wt[c(9, 11, 16)], c(0, 0, 0))
  expect_equal(sum(wt), 1)
})

test_that("a missing neighbour drops out of the interpolation", {
  y <- as.numeric(1:40)^2
  y[13] <- NA
  cs <- cycle_subseries_cpp(y, 7 / 3, 10L, FALSE, numeric(0))
  expect_equal(cs$y[5], y[12])
  expect_equal(cs$rw[5], 2 / 3)
})

test_that("a linear series is reproduced exactly, including the extension", {
  period <- 365.25 / 7
  y <- 3 + 0.05 * seq_len(600)
  s <- stl_subseries_smoother_frac_cpp(y, period, 7L, 1L, 1L, FALSE, numeric(0), 53L)
  expect_length(s, 600 + 2 * 53)
  expect_equal(s, 3 + 0.05 * (seq_along(s) - 53), tolerance = 1e-10)
})

test_that("observations with robustness weight 0 have no influence", {
  set.seed(2)
  period <- 365.25 / 7
  n <- 600
  y <- sin(2 * pi * seq_len(n) / period) + rnorm(n, sd = 0.1)
  rw <- rep(1, n)
  rw[100] <- 0
  y_out <- y
  y_out[100] <- 1e6
  expect_equal(
    stl_subseries_smoother_frac_cpp(y_out, period, 7L, 1L, 1L, TRUE, rw, 53L),
    stl_subseries_smoother_frac_cpp(y, period, 7L, 1L, 1L, TRUE, rw, 53L)
  )
})


test_that("CV smoother leaves out the target observation (non-integer period)", {
  set.seed(4)
  period <- 365.25 / 7
  y <- sin(2 * pi * seq_len(600) / period) + rnorm(600, sd = 0.2)
  cv <- stl_subseries_smoother_cv(y, period, 7, 1, 1, FALSE, NULL)
  expect_length(cv, 600)
  expect_true(all(is.finite(cv)))
  for (t in c(1, 50, 300, 600)) {
    y2 <- y
    y2[t] <- y2[t] + 1000
    expect_identical(stl_subseries_smoother_cv(y2, period, 7, 1, 1, FALSE, NULL)[t], cv[t])
  }
})

test_that("fractional moving average equals the simple one for integer spans", {
  x <- rnorm(200)
  for (p in c(3, 12, 52)) {
    expect_identical(fractional_moving_average(x, p), simple_moving_average(x, p))
    expect_identical(fractional_moving_average(x, p, reverse = TRUE), simple_moving_average(x, p))
  }
  # p = 2.5: weights 1/2.5, 1/2.5, 0.5/2.5
  expect_equal(fractional_moving_average(c(1, 2, 3, 4), 2.5), c(1 + 2 + 0.5 * 3, 2 + 3 + 0.5 * 4) / 2.5)
  expect_equal(fractional_moving_average(c(1, 2, 3, 4), 2.5, reverse = TRUE), c(0.5 * 1 + 2 + 3, 0.5 * 2 + 3 + 4) / 2.5)
})

test_that("low-pass filter is centred and removes the seasonal for non-integer period", {
  for (period in c(365.25 / 7, 12.5, 7 / 3)) {
    n_ext <- ceiling(period)
    tt <- seq_len(300 + 2 * n_ext) - n_ext  # element m belongs to time m - n_ext
    expect_equal(stl_lowpassfilter(3 + 0.1 * tt, period), 3 + 0.1 * seq_len(300), tolerance = 1e-12)
  }
  period <- 365.25 / 7
  tt <- seq_len(300 + 2 * 53) - 53
  expect_lt(max(abs(stl_lowpassfilter(sin(2 * pi * tt / period), period))), 1e-6)
})

test_that("period check", {
  expect_identical(stl_period(12 + 1e-10), 12)
  expect_identical(stl_period(365.25 / 7), 365.25 / 7)
  expect_error(stl_period(1))
  expect_error(stl_period(c(12, 7)))
})

