// [[Rcpp::depends(RcppArmadillo)]]
#include <RcppArmadillo.h>
#include "bnpmccr_correlation_cache.h"
using namespace Rcpp;

// Original arithmetic path, also used by off and VERIFY.
NumericVector compute_Rh_reference(List invRCurr, IntegerVector Z_ind, int k) {
  int n = Z_ind.size();
  NumericVector Rh(n);
  //
  int kk = k - 1;

  for (int j = 0; j < n; j++) {
    //
    int listIndex = Z_ind[j] - 1;
    NumericMatrix mat = invRCurr[listIndex];
    Rh[j] = mat(kk, kk);
  }

  return Rh;
}

// OPT3-D: preserve loop order/products; prepare USED precision rows once.
NumericVector compute_Rh(List invRCurr, IntegerVector Z_ind, int k, SEXP opt3d_cache=R_NilValue) {
  const bnpmccr_opt3d::Mode mode=bnpmccr_opt3d::mode_from_R();
  if (mode==bnpmccr_opt3d::OFF) return compute_Rh_reference(invRCurr, Z_ind, k);
  bnpmccr_opt3d::Workspace* cache=bnpmccr_opt3d::workspace(opt3d_cache);
  const int n=Z_ind.size();
  NumericVector out(n);
  if (n==0) return out;
  auto rows=bnpmccr_opt3d::supplied_rows(invRCurr,Z_ind,k-1,k,cache);
  for (int j=0;j<n;++j) out[j]=rows[Z_ind[j]-1][k-1];
  if (mode==bnpmccr_opt3d::VERIFY) {
    const NumericVector ref=compute_Rh_reference(invRCurr, Z_ind, k);
    bnpmccr_opt3d::compare_vectors(out,ref,"compute_Rh");
    if (cache) ++cache->counters.verification_calls;
  }
  return out;
}
