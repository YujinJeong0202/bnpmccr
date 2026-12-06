#ifndef BNPMCCR_OPT11_SPLINE_HANDLE_H
#define BNPMCCR_OPT11_SPLINE_HANDLE_H
#include <RcppArmadillo.h>
#include "bnpmccr_opt11_spline.h"
#include "bnpmccr_opt11_mode.h"
namespace bnpmccr_opt11 {
inline SplineDesign* spline_handle(SEXP token) {
  if(Rf_isNull(token))return nullptr;
#ifndef BNPMCCR_OPT2_STANDALONE
  if(TYPEOF(token)!=EXTPTRSXP || R_ExternalPtrTag(token)!=Rf_install("bnpmccr_opt11_spline_design_v1") || !R_ExternalPtrAddr(token))
    Rcpp::stop("Invalid/expired OPT11 spline representation handle.");
#endif
  Rcpp::XPtr<SplineDesign> ptr(token);return ptr.get();
}
}
#endif
