// [[Rcpp::depends(RcppArmadillo)]]
#include <RcppArmadillo.h>
#include <R_ext/Utils.h>
#include <R_ext/Random.h>
#include "bnpmccr_row_allocation.h"

// No Rcpp-generated RNGScope on any of these wrappers. Only valid, nonempty
// sampling uses one explicit scope; deterministic maxima/version checks never
// create or modify .Random.seed. No worker threads call the R API.



namespace {
void copy_row_names(SEXP x, SEXP ans) {
  SEXP dn=Rf_getAttrib(x,R_DimNamesSymbol);
  if (dn!=R_NilValue && TYPEOF(dn)==VECSXP && Rf_length(dn)==2) {
    SEXP rn=VECTOR_ELT(dn,0);
    if (rn!=R_NilValue) Rf_setAttrib(ans,R_NamesSymbol,rn);
  }
}
}

// Only plain double matrices with positive dimensions use the fast path.
// NULL is a fallback signal, never an answer for a valid nonempty matrix.


SEXP sampleComponentLabelsOpt3C(SEXP weights) {
  if (TYPEOF(weights)!=REALSXP || !Rf_isMatrix(weights) || OBJECT(weights))
    return R_NilValue;
  SEXP dim=Rf_getAttrib(weights,R_DimSymbol);
  const int n=INTEGER(dim)[0], H=INTEGER(dim)[1];
  if (n<=0 || H<=0) return R_NilValue;
  const double* w=REAL(weights);
  std::vector<double> sums;
  if (!bnpmccr_opt3c::row_normalizers(w,static_cast<std::size_t>(n),
                                     static_cast<std::size_t>(H),sums))
    return R_NilValue;
  Rcpp::IntegerVector labels(n);
  {
    Rcpp::RNGScope rng_scope;
    bnpmccr_opt3c::sample_rows(w,static_cast<std::size_t>(n),H,sums,labels.begin(),
      [](double* p,int* order,int size){ revsort(p,order,size); },
      [](){ return ::unif_rand(); },
      [](){ Rcpp::checkUserInterrupt(); });
  }
  copy_row_names(weights,labels);
  return labels;
}
