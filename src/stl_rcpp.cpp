#include <Rcpp.h>  
using namespace Rcpp;  
  
// -----------------------------------------------------------------------------  
// local_regression_cpp  
//   C++ version of local_regression()  
//   y: numeric vector  
//   len: window length  
//   ideg: degree (0 or 1)  
//   xs: target index (1-based)  
//   nleft, nright: window bounds (1-based)  
//   userw: whether to use robustness weights  
//   rw: robustness weights  
//  
// Returns a list: list(ok = TRUE/FALSE, ys = fitted value)  
// -----------------------------------------------------------------------------  
  
// [[Rcpp::export]]  
List local_regression_cpp(const NumericVector& y,  
                          int len,  
                          int ideg,  
                          int xs,  
                          int nleft,  
                          int nright,  
                          bool userw,  
                          const NumericVector& rw) {  
  int n = y.size();  
  int jl = std::max(1, nleft);  
  int jr = std::min(n, nright);  
  
  // Collect indices of non-missing values in [jl, jr]  
  std::vector<int> j_idx;  
  j_idx.reserve(jr - jl + 1);  
  for (int j = jl; j <= jr; ++j) {  
    if (!R_IsNA(y[j - 1])) {  
      j_idx.push_back(j);  
    }  
  }  
  
  int m = j_idx.size();  
  if (m == 0) {  
    return List::create(  
      _["ok"] = false,  
      _["ys"] = NumericVector::get_na()  
    );  
  }  
  
  NumericVector y_nonmiss(m);  
  NumericVector w(m);  
  double h = std::max(xs - nleft, nright - xs);  
  if (len > n) {  
    h += (len - n) / 2.0;  
  }  
  double h9 = 0.999 * h;  
  double h1 = 0.001 * h;  
  double a = 0.0;  
  
  for (int ii = 0; ii < m; ++ii) {  
    int j = j_idx[ii];  
    y_nonmiss[ii] = y[j - 1];  
    double r = std::abs(j - xs);  
    if (r <= h9) {  
      if (r <= h1) {  
        w[ii] = 1.0;  
      } else {  
        double tmp = 1.0 - std::pow(r / h, 3.0);  
        w[ii] = tmp * tmp * tmp;  
      }  
      if (userw) {  
        w[ii] *= rw[j - 1];  
      }  
      a += w[ii];  
    } else {  
      w[ii] = 0.0;  
    }  
  }  
  
  if (a <= 0.0) {  
    return List::create(  
      _["ok"] = false,  
      _["ys"] = NumericVector::get_na()  
    );  
  }  
  
  // Normalize weights  
  double wsum = 0.0;  
  for (int ii = 0; ii < m; ++ii) {  
    wsum += w[ii];  
  }  
  if (wsum <= 0.0) {  
    return List::create(  
      _["ok"] = false,  
      _["ys"] = NumericVector::get_na()  
    );  
  }  
  for (int ii = 0; ii < m; ++ii) {  
    w[ii] /= wsum;  
  }  
  
  // Degree 0: local mean  
  if (ideg == 0) {  
    double ys = 0.0;  
    for (int ii = 0; ii < m; ++ii) {  
      ys += w[ii] * y_nonmiss[ii];  
    }  
    return List::create(  
      _["ok"] = true,  
      _["ys"] = ys  
    );  
  }  
  
  // Degree 1: local linear  
  if (ideg == 1) {  
    // Weighted mean of indices  
    double a2 = 0.0;  
    for (int ii = 0; ii < m; ++ii) {  
      a2 += w[ii] * j_idx[ii];  
    }  
    double b = xs - a2;  
    double c2 = 0.0;  
    for (int ii = 0; ii < m; ++ii) {  
      double diff = j_idx[ii] - a2;  
      c2 += w[ii] * diff * diff;  
    }  
    double range = (n - 1);  
    if (std::sqrt(c2) > 0.001 * range) {  
      b /= c2;  
      // Adjust weights  
      double wsum2 = 0.0;  
      for (int ii = 0; ii < m; ++ii) {  
        double adj = b * (j_idx[ii] - a2) + 1.0;  
        w[ii] *= adj;  
        wsum2 += w[ii];  
      }  
      if (wsum2 > 0.0) {  
        for (int ii = 0; ii < m; ++ii) {  
          w[ii] /= wsum2;  
        }  
      }  
    }  
    double ys = 0.0;  
    for (int ii = 0; ii < m; ++ii) {  
      ys += w[ii] * y_nonmiss[ii];  
    }  
    return List::create(  
      _["ok"] = true,  
      _["ys"] = ys  
    );  
  }  
  
  // Fallback: treat as degree 0  
  double ys = 0.0;  
  for (int ii = 0; ii < m; ++ii) {  
    ys += w[ii] * y_nonmiss[ii];  
  }  
  return List::create(  
    _["ok"] = true,  
    _["ys"] = ys  
  );  
}  
  
// -----------------------------------------------------------------------------  
// simple_moving_average_cpp  
//   C++ version of simple_moving_average()  
//   x: numeric vector  
//   len: window length  
// -----------------------------------------------------------------------------  
  
// [[Rcpp::export]]  
NumericVector simple_moving_average_cpp(const NumericVector& x, int len) {  
  int n = x.size();  
  int newn = n - len + 1;  
  if (newn < 1) {  
    stop("Moving average window too large");  
  }  
  
  NumericVector out(newn);  
  // cumulative sum  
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
// stl_full_smoother_cpp  
//   C++ version of stl_full_smoother()  
//   y: numeric vector  
//   len: window length  
//   ideg: degree  
//   njump: jump  
//   userw: use robustness weights  
//   rw: robustness weights  
// -----------------------------------------------------------------------------  
  
// [[Rcpp::export]]  
NumericVector stl_full_smoother_cpp(const NumericVector& y,  
                                    int len,  
                                    int ideg,  
                                    int njump,  
                                    bool userw,  
                                    const NumericVector& rw) {  
  int n = y.size();  
  if (n < 2) {  
    return clone(y);  
  }  
  
  int newnj = njump;  
  if (newnj < 1) newnj = 1;  
  if (newnj > n - 1) newnj = n - 1;  
  
  NumericVector ys(n);  
  
  if (len >= n) {  
    // Window covers entire series  
    int nleft = 1;  
    int nright = n;  
    for (int i = 1; i <= n; i += newnj) {  
      List fit = local_regression_cpp(y, len, ideg, i, nleft, nright, userw, rw);  
      bool ok = as<bool>(fit["ok"]);  
      double val = as<double>(fit["ys"]);  
      ys[i - 1] = ok ? val : y[i - 1];  
    }  
  } else {  
    // Window smaller than series  
    if (newnj == 1) {  
      // No jump, smooth entire series  
      int nsh = (len + 1) / 2;  
      int nleft = 1;  
      int nright = len;  
      for (int i = 1; i <= n; ++i) {  
        if (i > nsh && nright != n) {  
          nleft++;  
          nright++;  
        }  
        List fit = local_regression_cpp(y, len, ideg, i, nleft, nright, userw, rw);  
        bool ok = as<bool>(fit["ok"]);  
        double val = as<double>(fit["ys"]);  
        ys[i - 1] = ok ? val : y[i - 1];  
      }  
    } else {  
      // With jump  
      int nsh = (len + 1) / 2;  
      for (int i = 1; i <= n; i += newnj) {  
        int nleft, nright;  
        if (i < nsh) {  
          nleft = 1;  
          nright = len;  
        } else if (i >= n - nsh + 1) {  
          nleft = n - len + 1;  
          nright = n;  
        } else {  
          nleft = i - nsh + 1;  
          nright = len + i - nsh;  
        }  
        List fit = local_regression_cpp(y, len, ideg, i, nleft, nright, userw, rw);  
        bool ok = as<bool>(fit["ok"]);  
        double val = as<double>(fit["ys"]);  
        ys[i - 1] = ok ? val : y[i - 1];  
      }  
    }  
  }  
  
  // Linear interpolation for skipped points  
  if (newnj != 1) {  
    int i = 1;  
    while (i <= (n - newnj)) {  
      double delta = (ys[i - 1 + newnj] - ys[i - 1]) / newnj;  
      if (newnj > 1) {  
        for (int j = i + 1; j <= i + newnj - 1; ++j) {  
          ys[j - 1] = ys[i - 1] + delta * (j - i);  
        }  
      }  
      i += newnj;  
    }  
  
    int k = ((n - 1) / newnj) * newnj + 1;  
    if (k != n) {  
      int nl, nr;  
      if (len >= n) {  
        nl = 1;  
        nr = n;  
      } else {  
        nl = n - len + 1;  
        nr = n;  
      }  
      if (nl < 1) nl = 1;  
      if (nr > n) nr = n;  
  
      List fitn = local_regression_cpp(y, len, ideg, n, nl, nr, userw, rw);  
      bool okn = as<bool>(fitn["ok"]);  
      double valn = as<double>(fitn["ys"]);  
      ys[n - 1] = okn ? valn : y[n - 1];  
  
      if (k != n - 1) {  
        double delta2 = (ys[n - 1] - ys[k - 1]) / (n - k);  
        for (int j = k + 1; j <= n - 1; ++j) {  
          ys[j - 1] = ys[k - 1] + delta2 * (j - k);  
        }  
      }  
    }  
  }  
  
  return ys;  
}  
  
// -----------------------------------------------------------------------------  
// stl_subseries_smoother_cpp  
//   C++ version of stl_subseries_smoother()  
//   y: numeric vector  
//   np: period  
//   ns: seasonal window  
//   isdeg: degree  
//   nsjump: jump  
//   userw: use robustness weights  
//   rw: robustness weights  
// -----------------------------------------------------------------------------  
  
// [[Rcpp::export]]  
NumericVector stl_subseries_smoother_cpp(const NumericVector& y,  
                                         int np,  
                                         int ns,  
                                         int isdeg,  
                                         int nsjump,  
                                         bool userw,  
                                         const NumericVector& rw) {  
  int n = y.size();  
  if (np < 1) {  
    NumericVector out(n + 2 * np);  
    std::fill(out.begin(), out.end(), 0.0);  
    return out;  
  }  
  
  NumericVector season(n + 2 * np);  
  std::fill(season.begin(), season.end(), 0.0);  
  
  for (int j = 1; j <= np; ++j) {  
    // indices j, j+np, j+2np, ...  
    std::vector<int> idx;  
    for (int k = j; k <= n; k += np) {  
      idx.push_back(k);  
    }  
    int klen = idx.size();  
    NumericVector work1(klen);  
    NumericVector work3(klen);  
  
    for (int ii = 0; ii < klen; ++ii) {  
      work1[ii] = y[idx[ii] - 1];  
      if (userw) {  
        work3[ii] = rw[idx[ii] - 1];  
      } else {  
        work3[ii] = 1.0;  
      }  
    }  
  
    NumericVector work2(klen + 2);  
    if (klen > 0) {  
      // middle points  
      NumericVector ys_mid = stl_full_smoother_cpp(work1, ns, isdeg, nsjump, userw, work3);  
      for (int ii = 0; ii < klen; ++ii) {  
        work2[ii + 1] = ys_mid[ii];  
      }  
  
      // left endpoint  
      int nright = std::min(ns, klen);  
      List fitL = local_regression_cpp(work1, ns, isdeg, 0, 1, nright, userw, work3);  
      bool okL = as<bool>(fitL["ok"]);  
      double ysL = as<double>(fitL["ys"]);  
      work2[0] = okL ? ysL : work2[1];  
  
      // right endpoint  
      int nleft = std::max(1, klen - ns + 1);  
      List fitR = local_regression_cpp(work1, ns, isdeg, klen + 1, nleft, klen, userw, work3);  
      bool okR = as<bool>(fitR["ok"]);  
      double ysR = as<double>(fitR["ys"]);  
      work2[klen + 1] = okR ? ysR : work2[klen];  
    }  
  
    // place into season  
    for (int ii = 0; ii <= klen + 1; ++ii) {  
      int pos = j + ii * np;  
      if (pos >= 1 && pos <= n + 2 * np) {  
        season[pos - 1] = work2[ii];  
      }  
    }  
  }  
  
  return season;  
}  