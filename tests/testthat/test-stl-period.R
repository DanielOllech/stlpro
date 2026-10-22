test_that("stl_period accepts valid periods", {  
  stl_period <- stlpro_internal("stl_period")  
  
  expect_equal(stl_period(12), 12)  
  expect_equal(stl_period(12.5), 12.5)  
  expect_equal(stl_period(365.25 / 7), 365.25 / 7)  
})  

test_that("stl_period rounds values sufficiently close to integers", {  
  stl_period <- stlpro_internal("stl_period")  
  
  expect_equal(stl_period(12.000000001), 12)  
  expect_equal(stl_period(51.999999999), 52)  
})  

test_that("stl_period rejects invalid periods", {  
  stl_period <- stlpro_internal("stl_period")  
  
  expect_error(stl_period(NULL))  
  expect_error(stl_period(character()))  
  expect_error(stl_period(1))  
  expect_error(stl_period(0))  
  expect_error(stl_period(-12))  
  expect_error(stl_period(Inf))  
  expect_error(stl_period(NaN))  
  expect_error(stl_period(c(12, 13)))  
})  