#ifndef BNPMCCR_PSBP_LATENT_H
#define BNPMCCR_PSBP_LATENT_H
#include <RcppArmadillo.h>
#include "bnpmccr_tail_math.h"

// Fill a caller-owned result. The public wrapper still clones its input;
// the native loop supplies a fresh NA matrix and avoids the redundant clone.
inline void bnpmccr_fill_psbp_latent(const Rcpp::IntegerVector& labels,
    const double* eta, int n, int eta_cols, const double* alpha, int alpha_size,
    Rcpp::NumericMatrix& result, int H) {
  using namespace bnpmccr_c4;
  require(H >= 1 && labels.size() == n && alpha_size >= H - 1 &&
          eta_cols >= H - 1 && result.nrow() == n && result.ncol() == H - 1,
          "PSBP latent dimensions are inconsistent.");
  for (int j = 0; j < n; ++j) {
    require(labels[j] >= 1 && labels[j] <= H, "PSBP component label is out of range.");
    const int i = labels[j] - 1;
    for (int h = 0; h < i; ++h) {
      const double mean = eta[j + static_cast<size_t>(n) * h] + alpha[h];
      result(j, h) = truncated_normal(-infinity(), 0.0, mean, 1.0);
    }
    if (i != H - 1) {
      const double mean = eta[j + static_cast<size_t>(n) * i] + alpha[i];
      result(j, i) = truncated_normal(0.0, infinity(), mean, 1.0);
    }
    if ((j & 1023) == 0) Rcpp::checkUserInterrupt();
  }
}
#endif
