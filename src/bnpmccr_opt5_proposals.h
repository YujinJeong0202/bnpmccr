#ifndef BNPMCCR_OPT5_PROPOSALS_H
#define BNPMCCR_OPT5_PROPOSALS_H

// OPT5 private coefficient-proposal helpers. They retain the public wrappers'
// exact scalar expressions, row order, bounds, checks, and RNG calls. Only the
// discarded copies of the OTHER latent columns are omitted. Exported R APIs
// and the public updateZCurr_binom/updateZCurrGamma2 implementations are unchanged.
#include <RcppArmadillo.h>
#include "bnpmccr_conditionals.h"
#include "bnpmccr_opt4_moments.h"
#include "bnpmccr_opt2_cache.h"

namespace bnpmccr_opt5 {
using Rcpp::checkUserInterrupt;
using Rcpp::stop;
inline arma::mat gamma_proposal_column(
    const arma::mat& Y,
    const arma::mat& WB,
    const arma::mat&  ZCurr,
    const arma::vec& gammaAlpha,
    int              countgamma,
    int              k,
    SEXP             opt2_cache
) {
  int n = Y.n_rows;
  int col = k - 1;                // 1-based → 0-based
  int gamma_idx = countgamma - 1; // 1-based → 0-based
  bnpmccr_c4::require(k >= 1 && k <= static_cast<int>(Y.n_cols) &&
                      countgamma >= 1 && countgamma <= static_cast<int>(gammaAlpha.n_elem) &&
                      WB.n_rows == Y.n_rows && WB.n_cols == 1 &&
                      ZCurr.n_rows == Y.n_rows && ZCurr.n_cols == Y.n_cols,
                      "updateZCurrGamma2 dimensions/index are inconsistent.");
  double shape = gammaAlpha(gamma_idx);

  // OPT5: only this column is consumed by the reverse coefficient mean.
  // Keep it as an n x 1 matrix so .col(0) has the original subview type.
  // No element of the current latent matrix is ever modified.
  arma::mat result(n, 1);

  bnpmccr_opt2::Workspace* cache=bnpmccr_opt2::workspace(opt2_cache);
  if (cache) {
    const arma::vec values=bnpmccr_opt2::gamma(cache,Y.colptr(col),WB.colptr(0),n,shape);
    result.col(0)=values;
    return result;
  }

  const bnpmccr_opt3b::Mode mode=bnpmccr_opt3b::mode_from_R();
  bnpmccr_opt3b::GammaBatch prepared(shape);

  for (int i = 0; i < n; ++i) {
    try {
      result(i, 0) = prepared.value(Y(i,col),WB(i,0),i,false,mode);
    } catch (const std::exception& e) {
      stop("updateZCurrGamma2 row %d, margin %d: %s", i + 1, k, e.what());
    }
  }

  return result;
}

inline arma::mat count_proposal_column(const Rcpp::List& RCurr,
                           const arma::ivec& Z_ind,
                           const arma::mat& ZCurr,
                           const int k,
                           const arma::mat& TL,
                           const arma::mat& TU,
                     SEXP opt3d_cache,
                     SEXP opt4_margin) {
  using namespace bnpmccr_c4;
  const arma::uword n = ZCurr.n_rows;
  require(Z_ind.n_elem == n && TL.n_rows == n && TU.n_rows == n &&
          TL.n_cols == 1 && TU.n_cols == 1,
          "updateZCurr_binom requires n x 1 bound matrices.");
  const bnpmccr_opt4::MarginMoments* moments=bnpmccr_opt4::checked_moments(
    opt4_margin,RCurr,Z_ind,ZCurr,k,opt3d_cache);
  const std::vector<Conditional> cond = moments ? std::vector<Conditional>() :
    make_conditionals(RCurr, ZCurr.n_cols, k, opt3d_cache);
  arma::mat result(n, 1);
  for (arma::uword i = 0; i < n; ++i) {
    const int h = moments ? 0 : component_index(Z_ind[i], cond.size());
    const double mean = moments ? moments->means[i] : conditional_mean(ZCurr, i, cond[h]);
    const double sd = moments ? moments->sds[i] : cond[h].sd;
    try {
      result(i, 0) = truncated_normal(TL(i, 0), TU(i, 0), mean, sd);
    } catch (const std::exception& e) {
      stop("updateZCurr_binom row %d, margin %d: %s", int(i + 1), k + 1, e.what());
    }
    if ((i & 1023U) == 0) checkUserInterrupt();
  }
  return result;
}

} // namespace bnpmccr_opt5
#endif
