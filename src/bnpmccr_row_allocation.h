#ifndef BNPMCCR_ROW_ALLOCATION_OPT3C_H
#define BNPMCCR_ROW_ALLOCATION_OPT3C_H

#include <cstddef>
#include <cmath>
#include <vector>
#include <numeric>

// OPT3-C: column-major, read-only numerical kernels. No persistent cache,
// reordered RNG calls, probability floor, log-sum-exp change or threading.
// Rcpp adapters supply R's own revsort and uniform RNG; see opt3c_row_exports.cpp.
namespace bnpmccr_opt3c {

// Precondition: n > 0, H > 0. Keep the first equal finite maximum (signed zero
// included). As in R max(na.rm=FALSE), NA takes precedence over other NaNs.
// For non-NA NaNs preserve the encountered NaN payload, not a fabricated NaN.
template <typename IsNA, typename IsNaN>
inline void row_max(const double* x, std::size_t n, std::size_t H,
                    double* out, IsNA is_na, IsNaN is_nan) {
  for (std::size_t i=0; i<n; ++i) out[i]=x[i];
  for (std::size_t h=1; h<H; ++h) {
    const double* column=x+h*n;
    for (std::size_t i=0; i<n; ++i) {
      const double v=column[i];
      if (is_nan(v)) {
        if (!is_na(out[i])) out[i]=v;
      } else if (v>out[i]) {
        out[i]=v;
      }
    }
  }
}

// Validate ALL rows before entering R's RNG scope. Invalid inputs will be
// handled by the unchanged R apply/sample.int path, preserving its error and
// RNG side effects. Sum positive probabilities left-to-right in DOUBLE as in
// R FixupProb, not arma::accu / long double / rowSums. Even sum overflow is
// deliberately left to the original normalization semantics.
inline bool row_normalizers(const double* x, std::size_t n, std::size_t H,
                            std::vector<double>& sums) {
  sums.resize(n);
  for (std::size_t i=0; i<n; ++i) {
    double total=0.0;
    bool positive=false;
    for (std::size_t h=0; h<H; ++h) {
      const double v=x[i+h*n];
      if (!std::isfinite(v) || v<0.0) return false;
      if (v>0.0) { positive=true; total+=v; }
    }
    if (!positive) return false;
    sums[i]=total;
  }
  return true;
}

// Exactly one weighted WITHOUT-replacement draw per row (size=1), not R's
// with-replacement alias path. H==1 and single-positive rows still draw once.
// sort_desc MUST use the running R library's revsort to preserve tie ordering.
// normalized p and permutation are reinitialized for EVERY row.
template <typename Sort, typename Uniform, typename Interrupt>
inline void sample_rows(const double* x, std::size_t n, int H,
                        const std::vector<double>& sums, int* labels,
                        Sort sort_desc, Uniform uniform, Interrupt interrupt) {
  std::vector<double> p(static_cast<std::size_t>(H));
  std::vector<int> order(static_cast<std::size_t>(H));
  for (std::size_t i=0; i<n; ++i) {
    if ((i & 1023U)==0U) interrupt();
    for (int h=0; h<H; ++h)
      p[static_cast<std::size_t>(h)]=x[i+static_cast<std::size_t>(h)*n]/sums[i];
    std::iota(order.begin(),order.end(),1);
    sort_desc(p.data(),order.data(),H);
    const double threshold=uniform();
    double cumulative=0.0;
    int selected=0;
    while (selected<H-1) {
      cumulative+=p[static_cast<std::size_t>(selected)];
      if (threshold<=cumulative) break;
      ++selected;
    }
    labels[i]=order[static_cast<std::size_t>(selected)];
  }
}
} // namespace bnpmccr_opt3c
#endif
