// [[Rcpp::depends(RcppArmadillo)]]
// [[Rcpp::plugins(cpp11)]]
#include "bnpmccr_opt4_moments.h"

// Internal fit helper. No RNG is used; target k is zero-based.
SEXP prepareMarginMoments(const Rcpp::List& RCurr,
                          const Rcpp::IntegerVector& Z_ind,
                          const arma::mat& ZCurr,int k,
                          SEXP opt3d_cache = R_NilValue) {
  Rcpp::XPtr<bnpmccr_opt4::MarginMoments> ptr(
    new bnpmccr_opt4::MarginMoments(RCurr,Z_ind,ZCurr,k,opt3d_cache),true,
    Rf_install("bnpmccr_opt4_margin_v1"));
  return ptr;
}

// Free native snapshots at the margin boundary instead of waiting for R GC.
// [[Rcpp::export(rng = false)]]
void releaseMarginMoments(SEXP token) {
  if (Rf_isNull(token)) return;
  if (TYPEOF(token)!=EXTPTRSXP ||
      R_ExternalPtrTag(token)!=Rf_install("bnpmccr_opt4_margin_v1"))
    Rcpp::stop("Invalid OPT4 margin workspace.");
  auto ptr=static_cast<bnpmccr_opt4::MarginMoments*>(R_ExternalPtrAddr(token));
  if (ptr) {delete ptr; R_ClearExternalPtr(token);}
}
