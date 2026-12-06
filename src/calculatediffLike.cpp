// [[Rcpp::depends(RcppArmadillo)]]
// [[Rcpp::plugins(cpp11)]]
#include <RcppArmadillo.h>
#include "bnpmccr_conditionals.h"
#include "bnpmccr_opt4_moments.h"
#include "bnpmccr_opt2_cache.h"
using namespace Rcpp;

// C4: return log probabilities, NOT ordinary probabilities. Do not log again.
List updateLogDiffLike(const Rcpp::List& RCurr,
                       const IntegerVector& Z_ind,
                       const arma::mat& ZCurr,
                       const int k,
                       const arma::vec& TUProp,
                       const arma::vec& TLProp,
                       const arma::mat& TU,
                       const arma::mat& TL,
                       SEXP opt2_cache = R_NilValue,
                       SEXP opt3d_cache = R_NilValue,
                     SEXP opt4_margin = R_NilValue) {
  using namespace bnpmccr_c4;
  const arma::uword n = ZCurr.n_rows;
  require(Z_ind.size() == static_cast<R_xlen_t>(n) &&
          TUProp.n_elem == n && TLProp.n_elem == n &&
          TU.n_rows == n && TL.n_rows == n &&
          TU.n_cols == ZCurr.n_cols && TL.n_cols == ZCurr.n_cols,
          "updateLogDiffLike input dimensions differ.");
  const bnpmccr_opt4::MarginMoments* moments=bnpmccr_opt4::checked_moments(
    opt4_margin,RCurr,Z_ind,ZCurr,k,opt3d_cache);
  const std::vector<Conditional> cond = moments ? std::vector<Conditional>() :
    make_conditionals(RCurr, ZCurr.n_cols, k, opt3d_cache);
  NumericVector proposed(static_cast<R_xlen_t>(n)), current(static_cast<R_xlen_t>(n));
  bnpmccr_opt2::Workspace* cache=bnpmccr_opt2::workspace(opt2_cache);
  if (cache) {
    arma::vec local_means,local_sds;
    if (!moments) {
      local_means.set_size(n);local_sds.set_size(n);
      for (arma::uword i=0;i<n;++i) {
        const int h=component_index(Z_ind[i],cond.size());
        local_means[i]=conditional_mean(ZCurr,i,cond[h]);local_sds[i]=cond[h].sd;
        if ((i & 1023U)==0) checkUserInterrupt();
      }
    }
    const arma::vec& means=moments ? moments->means : local_means;
    const arma::vec& sds=moments ? moments->sds : local_sds;
    const arma::vec lc=TL.col(k), uc=TU.col(k);
    auto value=[&](const arma::vec& lo,const arma::vec& hi) {
      return bnpmccr_opt2::interval_values(cache,lo,hi,means,sds);
    };
    const arma::vec vc=value(lc,uc);
    const arma::vec vp=bnpmccr_opt2::proposed_interval_values(cache,lc,uc,TLProp,TUProp,means,sds,vc);
    for (arma::uword i=0;i<n;++i) {current[i]=vc(i,0);proposed[i]=vp(i,0);}
    return List::create(Named("log_prob_proposed")=proposed,Named("log_prob_current")=current);
  }
  bnpmccr_opt8::IntervalBatch interval_batch;
  for (arma::uword i = 0; i < n; ++i) {
    const int h = moments ? 0 : component_index(Z_ind[i], cond.size());
    const double mean = moments ? moments->means[i] : conditional_mean(ZCurr, i, cond[h]);
    const double sd = moments ? moments->sds[i] : cond[h].sd;
    try {
      current[i] = interval_batch.value(TL(i, k), TU(i, k), mean, sd);
    } catch (const std::exception& e) {
      stop("updateLogDiffLike current row %d, margin %d: %s", int(i + 1), k + 1, e.what());
    }
    try {
      proposed[i] = interval_batch.value(TLProp[i], TUProp[i], mean, sd);
    } catch (const std::exception& e) {
      stop("updateLogDiffLike proposed row %d, margin %d: %s", int(i + 1), k + 1, e.what());
    }
    if ((i & 1023U) == 0) checkUserInterrupt();
  }
  return List::create(Named("log_prob_proposed") = proposed,
                      Named("log_prob_current") = current);
}

// Compatibility only: retains the former names and ordinary-probability scale.
// The new driver NEVER uses this wrapper. exp() can underflow in extreme tails;
// callers needing likelihoods must use updateLogDiffLike instead.

