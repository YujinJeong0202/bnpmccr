// [[Rcpp::depends(RcppArmadillo)]]
#include <RcppArmadillo.h>
#include "updateZCurrGamma2.h"
#include "bnpmccr_tail_math.h"
#include "bnpmccr_opt2_cache.h"

using namespace Rcpp;
using namespace arma;

arma::mat updateZCurrGamma2(
    const arma::mat& Y,
    const arma::mat& WB,
    const arma::mat&  ZCurr,
    const arma::vec& gammaAlpha,
    int              countgamma,
    int              k,
    SEXP             opt2_cache = R_NilValue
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

  // C2: the ordinary Armadillo copy constructor owns separate storage.
  // C4: keep independent storage and use the shared log-tail transform.
  arma::mat result(ZCurr);

  bnpmccr_opt2::Workspace* cache=bnpmccr_opt2::workspace(opt2_cache);
  if (cache) {
    const arma::vec values=bnpmccr_opt2::gamma(cache,Y.colptr(col),WB.colptr(0),n,shape);
    result.col(col)=values;
    return result;
  }

  const bnpmccr_opt3b::Mode mode=bnpmccr_opt3b::mode_from_R();
  bnpmccr_opt3b::GammaBatch prepared(shape);

  for (int i = 0; i < n; ++i) {
    try {
      result(i, col) = prepared.value(Y(i,col),WB(i,0),i,false,mode);
    } catch (const std::exception& e) {
      stop("updateZCurrGamma2 row %d, margin %d: %s", i + 1, k, e.what());
    }
  }

  return result;
}
