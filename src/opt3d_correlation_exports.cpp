// [[Rcpp::depends(RcppArmadillo)]]
// [[Rcpp::plugins(cpp11)]]
#include <RcppArmadillo.h>
#include "bnpmccr_conditionals.h"
using namespace Rcpp;

// [[Rcpp::export(rng=false)]]
SEXP createCorrelationPreparationCache() {
  XPtr<bnpmccr_opt3d::Workspace> p(new bnpmccr_opt3d::Workspace(),true);
  R_SetExternalPtrTag(p,Rf_install("bnpmccr_correlation_workspace_opt3d_v1"));
  return p;
}
// Diagnostic only; the fit does NOT serialize or return this external pointer.

// Deterministic probe; zero-based margin, same preparation used in all C4 callers.

