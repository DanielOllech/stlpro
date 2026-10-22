# Helper to access unexported package functions in tests.  
stlpro_internal <- function(name) {  
  getFromNamespace(name, "stlpro")  
}  

# Additive test series with a smooth trend and seasonality.  
make_additive_series <- function(n = 120L, period = 12) {  
  t <- seq_len(n)  
  
  trend <- 0.05 * t  
  seasonal <- 2 * sin(2 * pi * t / period)  
  irregular <- rep(c(-0.10, 0.05, 0.00, 0.10, -0.05), length.out = n)  
  
  trend + seasonal + irregular  
}  

# Positive multiplicative test series.  
make_multiplicative_series <- function(n = 120L, period = 12) {  
  t <- seq_len(n)  
  
  trend <- 10 + 0.03 * t  
  seasonal <- exp(0.15 * sin(2 * pi * t / period))  
  irregular <- rep(c(0.99, 1.01, 1.00, 1.02, 0.98), length.out = n)  
  
  trend * seasonal * irregular  
}  
