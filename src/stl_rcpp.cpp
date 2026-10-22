// stl_smoothers.cpp
//
// Loess building blocks for STL, plus a cycle-subseries smoother for
// non-integer periods (e.g. weekly data with period = 365.25 / 7).
//
//   1. loess_fit()          the local regression itself, on explicitly passed
//                           points (x, y, robustness weights)
//   2. stl_window(),        STL's rules: which points enter a fit at index i,
//      stl_bandwidth()      and the half-width of the tricube kernel
//   3. classic smoothers    stless / stlss on top of 1 + 2 (same exported
//                           functions and results as before)
//   4. non-integer periods  for every time point t: build the cycle-subseries
//                           through t from the positions t + k * period
//                           (interpolated between observations), then fit
//                           with 1 + 2; optionally leave-one-out for the
//                           cross-validation of the seasonal window
//   5. moving averages      over a non-integer span, for the low-pass filter
//
// The internal code uses plain C++ types only, so fits run in loops without
// allocating R objects. Missing values are NA or NaN.

#include <Rcpp.h>
#include <algorithm>
#include <cmath>
#include <vector>

using namespace Rcpp;

namespace {

// -----------------------------------------------------------------------------
// 1. Local regression
// -----------------------------------------------------------------------------

struct LoessFit {
  bool ok;
  double value;
};

// Weighted local regression of degree 0 (local mean) or 1 (local line) at x0:
// the computation of STL's stlest, but on points passed in explicitly, so the
// caller decides which data enter and how they were built.
//
//   x, y, rw  the m points: positions, values, robustness weights
//             (rw = nullptr: no robustness weights)
//   x0        where the fit is evaluated
//   h         half-width of the tricube kernel
//   degree    1 = local linear, anything else = local mean
//   range     extent of the x-values of the whole (sub)series; only used for
//             STL's check whether the local line is degenerate
//   w         scratch buffer
//   skip      index (0-based) of a point to leave out, -1 = none; used for
//             leave-one-out cross-validation
//
// Points with missing y are skipped. ok = false if no point has weight > 0.
LoessFit loess_fit(const double* x, const double* y, const double* rw, int m,
                   double x0, double h, int degree, double range,
                   std::vector<double>& w, int skip = -1) {
  w.assign(m, 0.0);
  // left-out and missing points get weight 0 and are excluded from all sums
  auto excluded = [&](int i) { return i == skip || std::isnan(y[i]); };
  const double h9 = 0.999 * h;
  const double h1 = 0.001 * h;
  double a = 0.0;
  for (int i = 0; i < m; ++i) {
    if (excluded(i)) continue;
    const double r = std::fabs(x[i] - x0);
    if (r > h9) continue;
    double wi = 1.0;
    if (r > h1) {
      const double tmp = 1.0 - std::pow(r / h, 3.0);
      wi = tmp * tmp * tmp;
    }
    if (rw != nullptr) wi *= rw[i];
    w[i] = wi;
    a += wi;
  }
  if (!(a > 0.0)) return {false, NA_REAL};
  for (int i = 0; i < m; ++i) w[i] /= a;
  
  if (degree == 1) {
    double xbar = 0.0;
    for (int i = 0; i < m; ++i) {
      if (!excluded(i)) xbar += w[i] * x[i];
    }
    double c = 0.0;
    for (int i = 0; i < m; ++i) {
      if (excluded(i)) continue;
      const double d = x[i] - xbar;
      c += w[i] * d * d;
    }
    if (std::sqrt(c) > 0.001 * range) {
      const double b = (x0 - xbar) / c;
      double wsum = 0.0;
      for (int i = 0; i < m; ++i) {
        if (excluded(i)) continue;
        w[i] *= b * (x[i] - xbar) + 1.0;
        wsum += w[i];
      }
      if (wsum > 0.0) {
        for (int i = 0; i < m; ++i) w[i] /= wsum;
      }
    }
  }
  
  double ys = 0.0;
  for (int i = 0; i < m; ++i) {
    if (!excluded(i)) ys += w[i] * y[i];
  }
  return {true, ys};
}

// -----------------------------------------------------------------------------
// 2. STL's window and bandwidth rules
// -----------------------------------------------------------------------------

// Points nleft..nright (1-based) of a series of length n that enter the fit at
// index i, for a window of len points. Covers interior points (stless) and the
// extrapolation points i = 0 and i = n + 1 (stlss); any other i outside 1..n
// is extrapolated the same way.
inline void stl_window(int n, int len, int i, int& nleft, int& nright) {
  if (len >= n) {
    nleft = 1;
    nright = n;
    return;
  }
  const int nsh = (len + 1) / 2;
  nleft = std::min(std::max(i - nsh + 1, 1), n - len + 1);
  nright = nleft + len - 1;
}

// Half-width of the tricube kernel for a fit at xs from nleft..nright.
// Note: the Fortran original (and stats::stl) adds (len - n) / 2 with integer
// division, i.e. dble((len - n) / 2). .

inline double stl_bandwidth(int n, int len, int xs, int nleft, int nright) {  
  double h = std::max(xs - nleft, nright - xs);  
  if (len > n) {
    const int extra = (len - n) / 2;  // intentional integer division, as in Fortran  
    h += static_cast<double>(extra);
  } 
  return h;  
}  



struct Workspace {
  std::vector<double> x, y, rw, w;
};

// -----------------------------------------------------------------------------
// 3. Classic smoothers (integer index windows)
// -----------------------------------------------------------------------------

// Fit at index i of the series (y, rw) of length n, with STL's window rule.
LoessFit stl_fit_at(const double* y, const double* rw, int n, int len,
                    int ideg, int i, Workspace& ws) {
  int nleft, nright;
  stl_window(n, len, i, nleft, nright);
  const int m = nright - nleft + 1;
  ws.x.resize(m);
  for (int j = 0; j < m; ++j) ws.x[j] = nleft + j;
  return loess_fit(ws.x.data(), y + (nleft - 1),
                   rw == nullptr ? nullptr : rw + (nleft - 1), m, i,
                   stl_bandwidth(n, len, i, nleft, nright), ideg, n - 1.0,
                   ws.w);
}

// stless: smooth the whole series, fitting at every njump-th point and
// interpolating linearly in between. Failed fits fall back to the data value.
void stl_smooth(const double* y, const double* rw, int n, int len, int ideg,
                int njump, double* ys, Workspace& ws) {
  if (n < 2) {
    std::copy(y, y + n, ys);
    return;
  }
  const int nj = std::min(std::max(njump, 1), n - 1);
  auto fit_or_raw = [&](int i) {
    const LoessFit f = stl_fit_at(y, rw, n, len, ideg, i, ws);
    return f.ok ? f.value : y[i - 1];
  };
  for (int i = 1; i <= n; i += nj) ys[i - 1] = fit_or_raw(i);
  if (nj == 1) return;
  
  for (int i = 1; i <= n - nj; i += nj) {
    const double delta = (ys[i - 1 + nj] - ys[i - 1]) / nj;
    for (int j = i + 1; j < i + nj; ++j) ys[j - 1] = ys[i - 1] + delta * (j - i);
  }
  const int k = ((n - 1) / nj) * nj + 1;  // last point fitted above
  if (k != n) {
    ys[n - 1] = fit_or_raw(n);
    const double delta = (ys[n - 1] - ys[k - 1]) / (n - k);
    for (int j = k + 1; j < n; ++j) ys[j - 1] = ys[k - 1] + delta * (j - k);
  }
}

// -----------------------------------------------------------------------------
// 4. Non-integer periods: one cycle-subseries per time point
// -----------------------------------------------------------------------------

// Positions within 1e-8 of an integer count as integers, so that e.g.
// period = 7 / 3 hits every third observation exactly despite rounding.
inline double snap(double pos) {
  const double r = std::nearbyint(pos);
  return std::fabs(pos - r) < 1e-8 ? r : pos;
}

// The cycle-subseries through time t (1-based) for period period: the positions
// t + k * period (k integer) that lie in [1, n]. Index i = 1..len runs over these
// positions; t itself has index 1 - kmin, which is 0 or len + 1 (or beyond)
// if t lies outside the data, i.e. for the extrapolated values.
struct Subseries {
  const double* y;
  const double* rw;  // nullptr: no robustness weights
  int n;
  double period;
  int t;
  int kmin;
  int len;
  
  double position(int i) const {
    return snap(t + static_cast<double>(kmin + i - 1) * period);
  }
  
  // Value and robustness weight at index i. A position between two
  // observations, pos = lo + f, is interpolated linearly:
  //   (1 - f) * y[lo] + f * y[lo + 1]
  // With robustness weights (or a missing neighbour) the two observations
  // enter with weights (1 - f) * rw[lo] and f * rw[lo + 1] - the same as
  // putting both into the local regression at the interpolated position.
  void value(int i, double& yv, double& wv) const {
    const double pos = position(i);
    const int lo = static_cast<int>(std::floor(pos));
    const double f = pos - lo;
    const double y0 = y[lo - 1];
    const double w0 = rw == nullptr ? 1.0 : rw[lo - 1];
    if (f == 0.0) {  // exactly on an observation
      yv = y0;
      wv = w0;
      return;
    }
    const double y1 = y[lo];
    const double w1 = rw == nullptr ? 1.0 : rw[lo];
    const double a0 = std::isnan(y0) ? 0.0 : (1.0 - f) * w0;
    const double a1 = std::isnan(y1) ? 0.0 : f * w1;
    if (a0 > 0.0 && a1 > 0.0 && w0 == w1) {  // usual case
      yv = (1.0 - f) * y0 + f * y1;
      wv = w0;
    } else if (a0 + a1 > 0.0) {
      yv = ((a0 > 0.0 ? a0 * y0 : 0.0) + (a1 > 0.0 ? a1 * y1 : 0.0)) /
        (a0 + a1);
      wv = a0 + a1;
    } else {  // no weight left; the value only serves as fallback
      yv = std::isnan(y0) ? y1 : (std::isnan(y1) ? y0 : (1.0 - f) * y0 + f * y1);
      wv = 0.0;
    }
  }
};

Subseries subseries_through(const double* y, const double* rw, int n,
                            double period, int t) {
  // smallest k with t + k * period >= 1, largest k with t + k * period <= n
  auto pos = [&](int k) { return snap(t + static_cast<double>(k) * period); };
  int kmin = static_cast<int>(std::ceil((1.0 - t) / period));
  while (pos(kmin - 1) >= 1.0) --kmin;
  while (pos(kmin) < 1.0) ++kmin;
  int kmax = static_cast<int>(std::floor((static_cast<double>(n) - t) / period));
  while (pos(kmax + 1) <= n) ++kmax;
  while (pos(kmax) > n) --kmax;
  return {y, rw, n, period, t, kmin, std::max(0, kmax - kmin + 1)};
}

// Fit at subseries index i: collect the window's (interpolated) points, then
// run the local regression on them. loo = true leaves out the point at i
// itself (leave-one-out cross-validation).
LoessFit subseries_fit_at(const Subseries& s, int ns, int isdeg, int i,
                          Workspace& ws, bool loo = false) {
  int nleft, nright;
  stl_window(s.len, ns, i, nleft, nright);
  const int m = nright - nleft + 1;
  ws.x.resize(m);
  ws.y.resize(m);
  ws.rw.resize(m);
  for (int j = 0; j < m; ++j) {
    ws.x[j] = nleft + j;
    s.value(nleft + j, ws.y[j], ws.rw[j]);
  }
  const int skip = (loo && i >= nleft && i <= nright) ? i - nleft : -1;
  return loess_fit(ws.x.data(), ws.y.data(), ws.rw.data(), m, i,
                   stl_bandwidth(s.len, ns, i, nleft, nright), isdeg,
                   s.len - 1.0, ws.w, skip);
}

double subseries_raw(const Subseries& s, int i) {
  double yv, wv;
  s.value(i, yv, wv);
  return yv;
}

// Value that stless returns at index i (1..len), including its linear
// interpolation between fitted points when nsjump > 1. This keeps the result
// identical to the classic smoother for integer periods.
// loo = true: every fit leaves out its own target point, as in the
// cross-validation smoother (a failed fit falls back to the raw value, as
// there).
double subseries_smooth_at(const Subseries& s, int ns, int isdeg, int nsjump,
                           int i, Workspace& ws, bool loo = false) {
  const int n = s.len;
  if (n < 2) return subseries_raw(s, i);
  auto fit_or_raw = [&](int g) {
    const LoessFit f = subseries_fit_at(s, ns, isdeg, g, ws, loo);
    if (f.ok) return f.value;
    return loo ? NA_REAL : subseries_raw(s, g);  // no leave-one-out prediction possible
  };
  const int nj = std::min(std::max(nsjump, 1), n - 1);
  const int k = ((n - 1) / nj) * nj + 1;  // last point stless fits on its grid
  if (i <= k) {
    const int a = 1 + ((i - 1) / nj) * nj;
    if (a == i) return fit_or_raw(i);
    const double ya = fit_or_raw(a);
    const double delta = (fit_or_raw(a + nj) - ya) / nj;
    return ya + delta * (i - a);
  }
  if (i == n) return fit_or_raw(n);
  const double yk = fit_or_raw(k);
  const double delta = (fit_or_raw(n) - yk) / (n - k);
  return yk + delta * (i - k);
}

// Seasonal value at time t. Inside its subseries' range it is the smoothed
// value; outside (extension points) the fit extrapolates and, if that fails,
// falls back to the nearest smoothed value, as stlss does.
double subseries_smooth_time(const double* y, const double* rw, int n,
                             double period, int ns, int isdeg, int nsjump, int t,
                             Workspace& ws, bool loo = false) {
  const Subseries s = subseries_through(y, rw, n, period, t);
  if (s.len == 0) return 0.0;
  const int i = 1 - s.kmin;
  if (i >= 1 && i <= s.len) {
    return subseries_smooth_at(s, ns, isdeg, nsjump, i, ws, loo);
  }
  const LoessFit f = subseries_fit_at(s, ns, isdeg, i, ws);
  if (f.ok) return f.value;
  return subseries_smooth_at(s, ns, isdeg, nsjump, i < 1 ? 1 : s.len, ws);
}

void check_rw(bool userw, const NumericVector& rw, int n) {
  if (userw && rw.size() < n) stop("rw must have the same length as y");
}

}  // namespace

// =============================================================================
// Exported functions
// =============================================================================

// -----------------------------------------------------------------------------
// loess_fit_cpp
//   The local regression on arbitrary points, e.g. to try out transformed data
//   from R. rw = numeric(0): no robustness weights.
//   Returns list(ok, ys).
// -----------------------------------------------------------------------------

// [[Rcpp::export]]
List loess_fit_cpp(const NumericVector& x, const NumericVector& y,
                   const NumericVector& rw, double x0, double h, int degree,
                   double range) {
  const int m = y.size();
  if (x.size() != m) stop("x and y must have the same length");
  if (rw.size() != 0 && rw.size() != m) stop("rw must be empty or as long as y");
  std::vector<double> w;
  const LoessFit f = loess_fit(x.begin(), y.begin(),
                               rw.size() == 0 ? nullptr : rw.begin(), m, x0, h,
                               degree, range, w);
  return List::create(_["ok"] = f.ok, _["ys"] = f.value);
}

// -----------------------------------------------------------------------------
// cycle_subseries_cpp
//   The (interpolated) cycle-subseries through time t for period period, i.e. the
//   data the subseries smoother fits for t. Attribute "target_index" is t's
//   index in it (0 or n_sub + 1 for extension points).
// -----------------------------------------------------------------------------

// [[Rcpp::export]]
DataFrame cycle_subseries_cpp(const NumericVector& y, double period, int t,
                              bool userw, const NumericVector& rw) {
  const int n = y.size();
  if (!(period > 0.0)) stop("period must be positive");
  check_rw(userw, rw, n);
  const Subseries s = subseries_through(y.begin(), userw ? rw.begin() : nullptr,
                                        n, period, t);
  IntegerVector index(s.len);
  NumericVector position(s.len), value(s.len), weight(s.len);
  for (int i = 1; i <= s.len; ++i) {
    index[i - 1] = i;
    position[i - 1] = s.position(i);
    s.value(i, value[i - 1], weight[i - 1]);
  }
  DataFrame out = DataFrame::create(_["index"] = index, _["position"] = position,
                                    _["y"] = value, _["rw"] = weight);
  out.attr("target_index") = 1 - s.kmin;
  return out;
}

// -----------------------------------------------------------------------------
// local_regression_cpp (unchanged interface)
//   y: numeric vector, len: window length, ideg: degree (0 or 1),
//   xs: target index (1-based), nleft, nright: window bounds (1-based),
//   userw / rw: robustness weights. Returns list(ok, ys).
// -----------------------------------------------------------------------------

// [[Rcpp::export]]
List local_regression_cpp(const NumericVector& y, int len, int ideg, int xs,
                          int nleft, int nright, bool userw,
                          const NumericVector& rw) {
  const int n = y.size();
  check_rw(userw, rw, n);
  const int jl = std::max(1, nleft);
  const int jr = std::min(n, nright);
  const int m = jr - jl + 1;
  if (m <= 0) return List::create(_["ok"] = false, _["ys"] = NA_REAL);
  std::vector<double> x(m), w;
  for (int j = 0; j < m; ++j) x[j] = jl + j;
  const LoessFit f = loess_fit(x.data(), y.begin() + (jl - 1),
                               userw ? rw.begin() + (jl - 1) : nullptr, m, xs,
                               stl_bandwidth(n, len, xs, nleft, nright), ideg,
                               n - 1.0, w);
  return List::create(_["ok"] = f.ok, _["ys"] = f.value);
}

// -----------------------------------------------------------------------------
// simple_moving_average_cpp (unchanged)
// -----------------------------------------------------------------------------

// [[Rcpp::export]]
NumericVector simple_moving_average_cpp(const NumericVector& x, int len) {
  int n = x.size();
  int newn = n - len + 1;
  if (newn < 1) {
    stop("Moving average window too large");
  }
  
  NumericVector out(newn);
  NumericVector cs(n + 1);
  cs[0] = 0.0;
  for (int i = 0; i < n; ++i) {
    cs[i + 1] = cs[i] + x[i];
  }
  for (int i = 0; i < newn; ++i) {
    out[i] = (cs[i + len] - cs[i]) / len;
  }
  return out;
}

// -----------------------------------------------------------------------------
// stl_full_smoother_cpp (unchanged interface)
//   y: numeric vector, len: window length, ideg: degree, njump: jump,
//   userw / rw: robustness weights
// -----------------------------------------------------------------------------

// [[Rcpp::export]]
NumericVector stl_full_smoother_cpp(const NumericVector& y, int len, int ideg,
                                    int njump, bool userw,
                                    const NumericVector& rw) {
  const int n = y.size();
  check_rw(userw, rw, n);
  NumericVector ys(n);
  Workspace ws;
  stl_smooth(y.begin(), userw ? rw.begin() : nullptr, n, len, ideg, njump,
             ys.begin(), ws);
  return ys;
}


// -----------------------------------------------------------------------------
// stl_subseries_smoother_frac_cpp (any period > 0)
//   Like stl_subseries_smoother_cpp, but period may be non-integer: for each time
//   point t the cycle-subseries t + k * period is built and smoothed at t.
//   n_ext: extension points at each end.
//   loo: leave-one-out, i.e. each fit leaves out its own target observation
//        (cross-validation smoother; use with n_ext = 0).
//   Returns length(y) + 2 * n_ext values; element m belongs to time m - n_ext.
//   For integer period and n_ext = period the result equals the classic smoother.
// -----------------------------------------------------------------------------

// [[Rcpp::export]]
NumericVector stl_subseries_smoother_frac_cpp(const NumericVector& y, double period,
                                              int ns, int isdeg, int nsjump,
                                              bool userw,
                                              const NumericVector& rw,
                                              int n_ext, bool loo = false) {
  const int n = y.size();
  if (!(period > 0.0)) stop("period must be positive");
  if (n_ext < 0) stop("n_ext must be non-negative");
  check_rw(userw, rw, n);
  NumericVector season(n + 2 * n_ext);
  Workspace ws;
  const double* rwp = userw ? rw.begin() : nullptr;
  for (int m = 0; m < n + 2 * n_ext; ++m) {
    season[m] = subseries_smooth_time(y.begin(), rwp, n, period, ns, isdeg, nsjump,
                                      m + 1 - n_ext, ws, loo);
  }
  return season;
}

// -----------------------------------------------------------------------------
// fractional_moving_average_cpp
//   Moving average over a span of p observations, p possibly non-integer:
//   floor(p) observations with weight 1 / p, plus one more with weight
//   (p - floor(p)) / p, so the weights sum to 1. reverse = TRUE puts the
//   fractional weight first instead of last.
//   Result has length(x) - ceiling(p) + 1 values; element i averages
//   x[i], ..., x[i + ceiling(p) - 1].
//   For integer p this is simple_moving_average_cpp(x, p), bit for bit.
//
//   In the STL low-pass filter the second average is reversed, so the
//   composite of both is symmetric (centred on a time point) for any p.
// -----------------------------------------------------------------------------

// [[Rcpp::export]]
NumericVector fractional_moving_average_cpp(const NumericVector& x, double p,
                                            bool reverse = false) {
  if (!(p >= 1.0)) stop("p must be at least 1");
  p = snap(p);
  const int n = x.size();
  const int full = static_cast<int>(std::floor(p));
  const double frac = p - full;
  const int len = frac > 0.0 ? full + 1 : full;
  const int newn = n - len + 1;
  if (newn < 1) stop("Moving average window too large");
  
  std::vector<double> cs(n + 1, 0.0);
  for (int i = 0; i < n; ++i) cs[i + 1] = cs[i] + x[i];
  
  NumericVector out(newn);
  for (int i = 0; i < newn; ++i) {
    if (frac == 0.0) {
      out[i] = (cs[i + len] - cs[i]) / p;
    } else if (!reverse) {
      out[i] = ((cs[i + full] - cs[i]) + frac * x[i + full]) / p;
    } else {
      out[i] = (frac * x[i] + (cs[i + len] - cs[i + 1])) / p;
    }
  }
  return out;
}
