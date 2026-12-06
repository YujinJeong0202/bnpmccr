// [[Rcpp::depends(RcppArmadillo)]]
// [[Rcpp::plugins(cpp11)]]
#include "updateZCurr.h"
#include "bnpmccr_conditionals.h"
#include "bnpmccr_opt4_moments.h"
using namespace Rcpp;

// C4: proposal latent update. Same conditional moments/sampler as updateZCurr.
arma::mat updateZCurr_binom(const Rcpp::List& RCurr,
                           const arma::ivec& Z_ind,
                           arma::mat ZCurr,
                           const int k,
                           const arma::mat& TL,
                           const arma::mat& TU,
                     SEXP opt3d_cache = R_NilValue,
                     SEXP opt4_margin = R_NilValue) {
  using namespace bnpmccr_c4;
  const arma::uword n = ZCurr.n_rows;
  require(Z_ind.n_elem == n && TL.n_rows == n && TU.n_rows == n &&
          TL.n_cols == 1 && TU.n_cols == 1,
          "updateZCurr_binom requires n x 1 bound matrices.");
  const bnpmccr_opt4::MarginMoments* moments=bnpmccr_opt4::checked_moments(
    opt4_margin,RCurr,Z_ind,ZCurr,k,opt3d_cache);
  const std::vector<Conditional> cond = moments ? std::vector<Conditional>() :
    make_conditionals(RCurr, ZCurr.n_cols, k, opt3d_cache);
  for (arma::uword i = 0; i < n; ++i) {
    const int h = moments ? 0 : component_index(Z_ind[i], cond.size());
    const double mean = moments ? moments->means[i] : conditional_mean(ZCurr, i, cond[h]);
    const double sd = moments ? moments->sds[i] : cond[h].sd;
    try {
      ZCurr(i, k) = truncated_normal(TL(i, 0), TU(i, 0), mean, sd);
    } catch (const std::exception& e) {
      stop("updateZCurr_binom row %d, margin %d: %s", int(i + 1), k + 1, e.what());
    }
    if ((i & 1023U) == 0) checkUserInterrupt();
  }
  return ZCurr;
}
