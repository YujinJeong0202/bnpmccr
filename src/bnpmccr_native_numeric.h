#ifndef BNPMCCR_NATIVE_NUMERIC_H
#define BNPMCCR_NATIVE_NUMERIC_H
#include <RcppArmadillo.h>
#include "bnpmccr_native_blas.h"
#include <R_ext/Random.h>
#include <cfloat>
#include <deque>
#include <map>
#include <memory>
#include <algorithm>
#include <cstring>
namespace bnpmccr_native {
using Vec = std::vector<double>;
using Idx = std::vector<int>;
using Mat = arma::mat;
inline void require(bool ok, const char *what) {
  if (!ok)
    Rcpp::stop("Native Gamma: %s", what);
}
inline void finite(const Vec &x) {
  for (double v : x)
    require(R_FINITE(v), "nonfinite vector; no approximation applied");
}
inline Vec vec(SEXP x) {
  Rcpp::NumericVector a = Rcpp::as<Rcpp::NumericVector>(x);
  return Vec(a.begin(), a.end());
}
inline Rcpp::NumericVector rv(const Vec &x) {
  return Rcpp::NumericVector(x.begin(), x.end());
}
inline arma::vec av(const Vec &x) {
  return arma::vec(x.data(), x.size());
}
inline Vec column(const Mat &x, int j) {
  return Vec(x.colptr(j), x.colptr(j) + x.n_rows);
}
inline double sum(const Vec &x) {
  long double a = 0;
  for (double v : x)
    a += v;
  return static_cast<double>(a);
}
inline double mean(const Vec &x) {
  require(!x.empty(), "empty mean");
  long double a = 0;
  for (double v : x)
    a += v;
  bool finite_sum = R_FINITE(static_cast<double>(a));
  if (finite_sum)
    a /= x.size();
  else {
    a = 0;
    for (double v : x)
      a += v / static_cast<double>(x.size());
  }
  if (R_FINITE(static_cast<double>(a))) {
    long double d = 0;
    if (finite_sum) {
      for (double v : x)
        d += v - a;
      d /= x.size();
    } else
      for (double v : x)
        d += (v - a) / x.size();
    a += d;
  }
  return static_cast<double>(a);
}
inline Vec add(const Vec &a, const Vec &b, double sign = 1) {
  require(a.size() == b.size(), "vector dimensions");
  Vec z(a.size());
  for (size_t i = 0; i < a.size(); ++i)
    z[i] = sign == 1 ? a[i] + b[i] : a[i] - b[i];
  return z;
}
inline double dot_sum(const Vec &a, const Vec &b) {
  Vec z(a.size());
  for (size_t i = 0; i < a.size(); ++i)
    z[i] = a[i] * b[i];
  return sum(z);
}
inline double mean_square(const Vec &a) {
  Vec z(a.size());
  for (size_t i = 0; i < a.size(); ++i)
    z[i] = a[i] * a[i];
  return mean(z);
}
inline double maxabs(const Vec &a) {
  double m = 0;
  for (double v : a)
    m = std::max(m, std::abs(v));
  return m;
}
inline bool exact(const Vec &a, const Vec &b) {
  return a.size() == b.size() &&
         (a.empty() || !std::memcmp(a.data(), b.data(), a.size() * sizeof(double)));
}
inline Idx selected(const Vec &indicator) {
  Idx out;
  for (size_t i = 0; i < indicator.size(); ++i)
    if (indicator[i] > 0)
      out.push_back(i);
  return out;
}
inline Vec subset(const Vec &a, const Idx &at) {
  Vec x(at.size());
  for (size_t j = 0; j < at.size(); ++j)
    x[j] = a[at[j]];
  return x;
}
inline Mat columns(const Mat &a, const Idx &at) {
  Mat z(a.n_rows, at.size());
  for (size_t j = 0; j < at.size(); ++j)
    std::copy(a.colptr(at[j]), a.colptr(at[j]) + a.n_rows, z.colptr(j));
  return z;
}
// Match R's finite/default BLAS paths: dgemv, dsyrk, and dtrsm.
inline Vec multiply(const Mat &a, const Vec &x, bool transpose = false) {
  int nr = a.n_rows, nc = a.n_cols;
  require(x.size() == size_t(transpose ? nr : nc), "matrix-vector dimensions");
  Vec out(transpose ? nc : nr, 0);
  if (nr && nc) {
    blas_gemv(transpose, nr, nc, a.memptr(), x.data(), out.data());
  }
  return out;
}
inline Mat gram(const Mat &a) {
  int n = a.n_rows, d = a.n_cols;
  Mat z(d, d, arma::fill::zeros);
  if (n && d) {
    blas_gram(n, d, a.memptr(), z.memptr());
    for (int j = 0; j < d; ++j)
      for (int i = j + 1; i < d; ++i)
        z(i, j) = z(j, i);
  }
  return z;
}
inline double cross_square(const Vec &x) {
  Mat a(x.data(), x.size(), 1);
  return gram(a)(0, 0);
}
inline Vec backsolve(const Mat &u, const Vec &rhs) {
  int n = u.n_cols, ld = u.n_rows;
  require(n == ld && rhs.size() == size_t(n), "triangular dimensions");
  Vec z = rhs;
  for (int j = 0; j < n; ++j)
    require(u(j, j) != 0, "singular triangular factor");
  if (n) {
    blas_backsolve(n, u.memptr(), z.data());
  }
  return z;
}
inline Mat symmetrize(const Mat &a) {
  Mat b(a.n_rows, a.n_cols);
  for (size_t j = 0; j < a.n_cols; ++j)
    for (size_t i = 0; i < a.n_rows; ++i)
      b(i, j) = (a(i, j) + a(j, i)) / 2;
  return b;
}
inline bool chol_upper(const Mat &a, Mat &out) {
  out = a;
  int n = a.n_rows, info;
  require(n == int(a.n_cols) && n > 0, "Cholesky dimensions");
  info = lapack_chol(n, out.memptr());
  if (info < 0)
    Rcpp::stop("Native Gamma invalid dpotrf argument");
  if (info > 0)
    return false;
  for (int j = 0; j < n; ++j)
    for (int i = j + 1; i < n; ++i)
      out(i, j) = 0;
  return true;
}
struct QR {
  Mat Q, U;
  Idx pivot;
  Vec scales;
  double log_volume;
};
inline QR qr_factor(const Mat &X, bool scale_columns = true) {
  int n = X.n_rows, d = X.n_cols, info, lwork = -1;
  require(d > 0 && n >= d && X.is_finite(), "QR input");
  QR z;
  z.scales = Vec(d, 1);
  Mat A = X;
  if (scale_columns)
    for (int j = 0; j < d; ++j) {
      Vec sq(n);
      for (int i = 0; i < n; ++i)
        sq[i] = X(i, j) * X(i, j);
      z.scales[j] = std::sqrt(sum(sq));
      require(z.scales[j] > 0 && R_FINITE(z.scales[j]), "zero/nonfinite QR column");
      for (int i = 0; i < n; ++i)
        A(i, j) = X(i, j) / z.scales[j];
    }
  z.pivot = Idx(d, 0);
  Vec tau(d);
  double query;
  info = lapack_qr(n, d, A.memptr(), z.pivot.data(), tau.data(), &query, lwork);
  require(info == 0, "QR query failed");
  lwork = int(query);
  Vec work(lwork);
  info = lapack_qr(n, d, A.memptr(), z.pivot.data(), tau.data(), work.data(), lwork);
  require(info == 0, "QR failed");
  z.U = Mat(d, d, arma::fill::zeros);
  Vec logs(d), slogs(d);
  for (int j = 0; j < d; ++j) {
    --z.pivot[j];
    for (int i = 0; i <= j; ++i)
      z.U(i, j) = A(i, j);
    require(A(j, j) != 0 && R_FINITE(A(j, j)), "singular QR factor");
    logs[j] = std::log(std::abs(A(j, j)));
    slogs[j] = std::log(z.scales[j]);
  }
  z.log_volume = sum(logs) + sum(slogs);
  // qr.Q uses qr.qy(qr, rectangular identity), i.e. DORMQR rather than DORGQR.
  z.Q = Mat(n, d, arma::fill::zeros);
  for (int j = 0; j < d; ++j)
    z.Q(j, j) = 1;
  lwork = -1;
  info = lapack_q(n, d, A.memptr(), tau.data(), z.Q.memptr(), &query, lwork);
  require(info == 0, "Q query failed");
  lwork = int(query);
  work.resize(lwork);
  info = lapack_q(n, d, A.memptr(), tau.data(), z.Q.memptr(), work.data(), lwork);
  require(info == 0, "Q construction failed");
  return z;
}
inline int sample_index(int size) {
  require(size > 0, "empty sample pool");
  return static_cast<int>(R_unif_index(double(size)));
}
inline void check_arithmetic() {
#ifdef __FAST_MATH__
  Rcpp::stop("Native Gamma requires a build without fast-math.");
#endif
  SEXP a = Rf_findVarInFrame(R_BaseEnv, Rf_install(".Machine"));
  Rcpp::List machine(a);
  require(machine.containsElementNamed("sizeof.longdouble") &&
              Rcpp::as<int>(machine["sizeof.longdouble"]) == int(sizeof(long double)),
          "R/C++ long-double configuration differs");
  SEXP x = Rf_GetOption1(Rf_install("matprod"));
  std::string mode = Rcpp::as<std::string>(x);
  require(mode == "default" || mode == "blas" || mode == "default.simd",
          "use R matprod=default or blas");
}
} // namespace bnpmccr_native
#endif
