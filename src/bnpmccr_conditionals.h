#ifndef BNPMCCR_CONDITIONALS_H
#define BNPMCCR_CONDITIONALS_H
#include <RcppArmadillo.h>
#include "bnpmccr_tail_math.h"
#include <vector>
#include "bnpmccr_correlation_cache.h"

namespace bnpmccr_c4 {
struct Conditional {
  arma::rowvec coefficient;
  double sd;
};

// The precision form avoids cancellation in 1 - R[k,-k]R[-k,-k]^{-1}R[-k,k].
// Compute once per component, not once per observation. No covariance ridge.
inline std::vector<Conditional> make_conditionals_reference(const Rcpp::List& Rlist,
                                                 int m, int k) {
  require(m >= 1 && k >= 0 && k < m && Rlist.size() >= 1,
          "invalid margin index or empty correlation list.");
  std::vector<Conditional> ans(Rlist.size());
  for (R_xlen_t h = 0; h < Rlist.size(); ++h) {
    arma::mat R = Rcpp::as<arma::mat>(Rlist[h]);
    require(R.n_rows == static_cast<arma::uword>(m) && R.n_cols == R.n_rows && R.is_finite(),
            "correlation matrix dimension/nonfinite error.");
    require(arma::abs(R - R.t()).max() <= 1e-10 &&
            arma::abs(R.diag() - 1).max() <= 1e-10,
            "matrix must be symmetric with unit diagonal.");
    R = 0.5 * (R + R.t()); // round-off symmetrization, not a positive-definite repair
    arma::mat precision;
    require(arma::inv_sympd(precision, R), "correlation matrix is not positive definite.");
    const double diagonal = precision(k, k);
    require(std::isfinite(diagonal) && diagonal > 0,
            "conditional precision is not positive and finite.");
    ans[h].coefficient = -precision.row(k) / diagonal;
    ans[h].coefficient(k) = 0;
    ans[h].sd = 1.0 / std::sqrt(diagonal);
    require(std::isfinite(ans[h].sd) && ans[h].sd > 0,
            "conditional standard deviation is not positive and finite.");
  }
  return ans;
}
// OPT3-D caches only matrix-derived coefficients/sd. conditional_mean below
// remains byte-for-byte unchanged and uses the CURRENT latent at every call.
inline std::vector<Conditional> make_conditionals(const Rcpp::List& Rlist,
                                                 int m,int k,
                                                 SEXP opt3d_cache=R_NilValue) {
  const bnpmccr_opt3d::Mode mode=bnpmccr_opt3d::mode_from_R();
  if (mode==bnpmccr_opt3d::OFF)
    return make_conditionals_reference(Rlist,m,k);
  require(m>=1 && k>=0 && k<m && Rlist.size()>=1,
          "invalid margin index or empty correlation list.");
  bnpmccr_opt3d::Workspace* cache=bnpmccr_opt3d::workspace(opt3d_cache);
  if (!cache) return make_conditionals_reference(Rlist,m,k);
  std::vector<Conditional> ans(Rlist.size());
  for (R_xlen_t h=0;h<Rlist.size();++h) {
    arma::mat R=Rcpp::as<arma::mat>(Rlist[h]);
    require(R.n_rows==static_cast<arma::uword>(m) && R.n_cols==R.n_rows && R.is_finite(),
            "correlation matrix dimension/nonfinite error.");
    auto entry=cache->covariance_at(h,R,k);
    ans[h].coefficient=entry->coefficients.row(k);
    ans[h].sd=entry->sds[k];
  }
  if (mode==bnpmccr_opt3d::VERIFY) {
    const std::vector<Conditional> reference=make_conditionals_reference(Rlist,m,k);
    for (std::size_t h=0;h<ans.size();++h) {
      if (!bnpmccr_opt3d::bits_equal(ans[h].coefficient.memptr(),
                                    reference[h].coefficient.memptr(),m) ||
          !bnpmccr_opt3d::bits_equal(&ans[h].sd,&reference[h].sd,1))
        Rcpp::stop("OPT3-D VERIFY conditional preparation mismatch; leave D off.");
    }
    ++cache->counters.verification_calls;
  }
  return ans;
}
inline double conditional_mean(const arma::mat& Z, arma::uword i,
                               const Conditional& c) {
  long double total = 0;
  for (arma::uword j = 0; j < Z.n_cols; ++j) {
    if (c.coefficient(j) != 0) {
      require(std::isfinite(Z(i, j)), "conditioning latent is not finite.");
      total += static_cast<long double>(c.coefficient(j)) * Z(i, j);
    }
  }
  return finite_double(total, "conditional normal mean");
}
inline int component_index(int label, std::size_t H) {
  require(label >= 1 && static_cast<std::size_t>(label) <= H,
          "component label is out of range.");
  return label - 1;
}
} // namespace bnpmccr_c4
#endif
