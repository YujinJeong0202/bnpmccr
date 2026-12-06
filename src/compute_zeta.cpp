// [[Rcpp::depends(RcppArmadillo)]]
#include <RcppArmadillo.h>
#include "bnpmccr_correlation_cache.h"
using namespace Rcpp;

// Original arithmetic path, also used by off and VERIFY.
NumericVector compute_zeta_reference(NumericMatrix ZCurr, List invRCurr, IntegerVector Z_ind, int k) {
  int n = ZCurr.nrow();
  int m = ZCurr.ncol();
  NumericVector zeta(n, 0.0);

  //
  for (int kk = 0; kk < m; kk++) {
    if (kk == k - 1) continue;
    for (int j = 0; j < n; j++) {
      //
      int listIndex = Z_ind[j] - 1;
      NumericMatrix invR = invRCurr[listIndex];
      zeta[j] += ZCurr(j, kk) * invR(k - 1, kk);
    }
  }
  return zeta;
}

// OPT3-D: preserve loop order/products; prepare USED precision rows once.
NumericVector compute_zeta(NumericMatrix ZCurr, List invRCurr, IntegerVector Z_ind, int k, SEXP opt3d_cache=R_NilValue) {
  const bnpmccr_opt3d::Mode mode=bnpmccr_opt3d::mode_from_R();
  if (mode==bnpmccr_opt3d::OFF) return compute_zeta_reference(ZCurr, invRCurr, Z_ind, k);
  bnpmccr_opt3d::Workspace* cache=bnpmccr_opt3d::workspace(opt3d_cache);
  const int n=ZCurr.nrow(), m=ZCurr.ncol();
  NumericVector out(n,0.0);
  if (n==0 || (m==1 && k==1)) return out;
  if (Z_ind.size()!=n) stop("OPT3-D zeta membership length differs.");
  auto rows=bnpmccr_opt3d::supplied_rows(invRCurr,Z_ind,k-1,m,cache);
  for (int kk=0;kk<m;++kk) {
    if (kk==k-1) continue;
    for (int j=0;j<n;++j)
      out[j] += ZCurr(j,kk) * rows[Z_ind[j]-1][kk];
  }
  if (mode==bnpmccr_opt3d::VERIFY) {
    const NumericVector ref=compute_zeta_reference(ZCurr, invRCurr, Z_ind, k);
    bnpmccr_opt3d::compare_vectors(out,ref,"compute_zeta");
    if (cache) ++cache->counters.verification_calls;
  }
  return out;
}
