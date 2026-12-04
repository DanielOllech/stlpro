

# stlpro <img src="man/figures/logo.jpeg" align="right" height="67" alt="stlpro logo" />

<!-- README.md is generated from README.qmd. Please edit README.qmd. -->

`stlpro` extends Seasonal-Trend decomposition using LOESS (STL). Like  
`stats::stl()`, it decomposes a time series into trend, seasonal, and  
remainder components. It also supports features that are useful when
the  
standard integer-period STL assumptions are too restrictive:

- additive and multiplicative decompositions;  
- non-integer seasonal periods, such as `52.18` for annual seasonality
  in  
  weekly data;  
- handling missing values;  
- robust fitting; and  
- cross-validation for selecting the seasonal smoothing window.

For an additive decomposition,

\[  
Y_t = T_t + S_t + R_t,  
\]

where (T_t), (S_t), and (R_t) are the trend, seasonal, and remainder  
components. For strictly positive data, `stlpro` can also fit a  
multiplicative decomposition:

\[  
Y_t = T_t S_t R_t.  
\]

## Installation

Install the development version from GitHub with `pak`:

``` r
pak::pak("OWNER/stlpro")  
```

Replace `OWNER` with the GitHub account or organization that hosts the  
repository. Alternatively, install the package from a local source
checkout:

``` r
# Run this from the package directory  
devtools::install()  
```

## Basic example

Here is a simulated monthly series with a trend, annual seasonality,
and  
random noise:

``` r
library(stlpro)  
```


    Attache Paket: 'stlpro'

    Das folgende Objekt ist maskiert 'package:stats':

        stl

``` r
set.seed(2106)  
  
n <- 15 * 12  
tt <- seq_len(n)  
  
trend <- 100 + 0.20 * tt  
season <- 12 * sin(2 * pi * tt / 12) +  
  4 * cos(2 * pi * tt / 12)  
noise <- rnorm(n, sd = 3)  
  
y <- trend + season + noise  
y_ts <- ts(y, start = c(2010, 1), frequency = 12)  
  
fit <- stlpro::stl(  
  y_ts,  
  period = 12,  
  s_window = 13  
)  
  
plot(fit)  
```

![](README_files/figure-commonmark/monthly-example-1.png)

The fitted components can also be accessed individually:

``` r
head(fit$trend)  
```

               Jan       Feb       Mar       Apr       May       Jun
    2010  99.87488 100.15369 100.43251 100.71132 101.01336 101.31539

``` r
head(fit$seasonal)  
```

               Jan       Feb       Mar       Apr       May       Jun
    2010  8.905377 12.864770 11.068121  8.059292  5.147047 -4.441502

``` r
head(fit$remainder)  
```

                Jan        Feb        Mar        Apr        May        Jun
    2010 -1.2754633 -1.5520801  4.2781431 -0.7908847  3.8848175  0.4738356

## Non-integer seasonal periods

A calendar year contains approximately 52.18 weeks, rather than exactly
52.  
For long weekly time series, using `period = 52.18` can help avoid
gradual  
drift between the estimated seasonal pattern and the calendar year.

``` r
set.seed(2106)  
  
period_weekly <- 52.18  
n <- round(20 * period_weekly)  
tt <- seq_len(n)  
  
y_weekly <- 200 + 0.12 * tt +  
  25 * sin(2 * pi * tt / period_weekly) +  
  8 * cos(2 * pi * tt / period_weekly) +  
  rnorm(n, sd = 3)  
  
fit_weekly <- stlpro::stl(  
  y_weekly,  
  period = period_weekly,  
  s_window = 7  
)  
  
plot(fit_weekly)  
```

![](README_files/figure-commonmark/weekly-example-1.png)

When a seasonal position falls between observed time points, `stlpro`  
interpolates between neighboring observations.

## Multiplicative decomposition

A multiplicative decomposition can be useful when the absolute size of
the  
seasonal fluctuations increases with the level of the series. The
input  
series must be strictly positive.

``` r
set.seed(2106)  
  
n <- 20 * 12  
tt <- seq_len(n)  
  
trend <- exp(4.5 + 0.005 * tt)  
season <- exp(  
  0.20 * sin(2 * pi * tt / 12) +  
    0.08 * cos(2 * pi * tt / 12)  
)  
remainder <- exp(rnorm(n, sd = 0.06))  
  
y_positive <- trend * season * remainder  
y_positive_ts <- ts(y_positive, start = c(2000, 1), frequency = 12)  
  
fit_multiplicative <- stlpro::stl(  
  y_positive_ts,  
  period = 12,  
  s_window = 13,  
  multiplicative = TRUE  
)  
  
plot(fit_multiplicative)  
```

![](README_files/figure-commonmark/multiplicative-example-1.png)

## Selecting the seasonal window

The seasonal window controls how quickly the seasonal pattern is
allowed  
to change over time. Smaller windows allow more change; larger windows  
produce smoother, more stable seasonal estimates.

You can provide candidate window sizes and let `stlpro` evaluate them
using  
cross-validation:

\#\| label: cross-validation-example

candidate_windows \<- seq(from = 7, to = 31, by = 2)

fit_cv \<- stlpro::stl(  
y_weekly,  
period = 52.18,  
s_window_candidates = candidate_windows
